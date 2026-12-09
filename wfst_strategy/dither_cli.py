"""Offline dither evaluation, optimization, and commanded-coordinate audit."""
import argparse
import csv
import hashlib
import json
from dataclasses import asdict
from pathlib import Path
import numpy as np
from .dither_model import Camera, coverage, metrics, pattern_array, focal_offsets_arcsec
from .dither_optimize import optimize


def plot(counts, destination):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4),layout='constrained')
    im=axes[0].imshow(counts,origin='lower',extent=(-.5,.5,-.5,.5),interpolation='nearest')
    axes[0].set(xlabel='Tile x fraction',ylabel='Tile y fraction',title='Periodic interior coverage')
    fig.colorbar(im,ax=axes[0],label='Detector visits')
    levels,n=np.unique(counts,return_counts=True)
    axes[1].bar(levels,n/counts.size)
    axes[1].set(xlabel='Detector visits',ylabel='Fraction of raster cells',title='Coverage depth distribution')
    fig.savefig(destination,dpi=160);plt.close(fig)


def audit_night(schedule, profile):
    """Measure actual WF offsets against the active catalog, excluding temp periods."""
    import re
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    root=profile.resolve().parent;p=json.loads(profile.read_text())
    g=p['grids'][p['programs']['WF']['grid']]
    fields={r['field_id']:r for r in csv.DictReader((root/g['catalog']).open())}
    index=schedule.parent/'index.csv'
    if not index.is_file():raise ValueError('Audit requires the native night index.csv to distinguish WF from temp')
    periods=list(csv.DictReader(index.open()))
    commands = list(csv.DictReader(schedule.open()))
    def signature(row):
        return tuple(row[key] for key in ('0', '1', '2', '3', '4', '5', '6'))
    if sum(int(p['exposures']) for p in periods) != len(commands):
        raise ValueError('Merged schedule length differs from the period index')
    rows=[]
    for period in periods:
        if period['kind'] != 'WF':
            continue
        first = int(period['merged_first_data_row']) - 1
        last = int(period['merged_last_data_row'])
        records = commands[first:last]
        archived = list(csv.DictReader((schedule.parent/period['filename']).open()))
        if len(records) != int(period['exposures']) or [signature(r) for r in archived] != [signature(r) for r in records]:
            raise ValueError('Merged WF commands differ from indexed WF period')
        for r in records:
            match=re.fullmatch(r'WF(\d+)sci-(\d+)',r['0'])
            if not match:raise ValueError('Unrecognized WF command name: '+r['0'])
            field,phase=match.groups();f=fields[field]
            base=SkyCoord(float(f['ra_deg'])*u.deg,float(f['dec_deg'])*u.deg)
            commanded=SkyCoord(r['2'],r['3'],unit=(u.hourangle,u.deg))
            east,north=base.spherical_offsets_to(commanded)
            rows.append(dict(target_id=r['0'],field_id=field,band=r['4'],phase=phase,
                             period=period['period'],east_arcsec=float(east.arcsec),
                             north_arcsec=float(north.arcsec),separation_arcsec=float(base.separation(commanded).arcsec)))
    return rows


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='command',required=True)
    for name in ('evaluate','optimize'):
        p=sub.add_parser(name)
        p.add_argument('--pattern',required=True,type=Path,help='JSON: offsets_tile_fraction including the zero exposure')
        p.add_argument('--camera',type=Path,help='Camera JSON; default WFST geometric model')
        p.add_argument('--mask',type=Path,help='Optional numeric 2-D nonnegative tile-count NPY, no pickle')
        p.add_argument('--resolution',type=int,default=256)
        p.add_argument('--target-depth',type=int,default=1)
        p.add_argument('--position-angle-deg',type=float,default=0)
        p.add_argument('--output',type=Path,required=True,help='New output directory')
        if name=='optimize':
            p.add_argument('--iterations',type=int,default=200)
            p.add_argument('--seed',type=int,default=0)
            p.add_argument('--max-offset',type=float,default=.5)
    p=sub.add_parser('audit-night');p.add_argument('--schedule',required=True,type=Path)
    p.add_argument('--profile',required=True,type=Path);p.add_argument('--output',required=True,type=Path)
    args=parser.parse_args(argv)
    if args.output.exists():parser.error('Output directory already exists')
    try:
        if args.command=='audit-night':
            rows=audit_night(args.schedule,args.profile)
            if not rows:raise ValueError('No WF exposures in indexed night')
            args.output.mkdir(parents=True)
            with (args.output/'commanded-offsets.csv').open('w',newline='') as f:
                writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
            totals={}
            for r in rows:
                key=r['band']+':'+r['phase'];totals[key]=totals.get(key,0)+1
            report=dict(command=args.command,exposures=len(rows),band_phase_counts=totals,
                        profile=str(args.profile.resolve()),schedule=str(args.schedule.resolve()),
                        note='Offset audit only; not a detector footprint or sky-area measurement.')
        else:
            source=json.loads(args.pattern.read_text());base=pattern_array(source['offsets_tile_fraction'])
            camera=Camera(**json.loads(args.camera.read_text())) if args.camera else Camera.wfst()
            mask=np.load(args.mask,allow_pickle=False) if args.mask else camera.raster((args.resolution,args.resolution))
            counts=coverage(mask,base);report=dict(baseline=metrics(counts,args.target_depth))
            candidate=base
            if args.command=='optimize':
                candidate,report=optimize(mask,base,target_depth=args.target_depth,iterations=args.iterations,seed=args.seed,max_offset=args.max_offset)
            sky=focal_offsets_arcsec(candidate,camera,args.position_angle_deg)
            args.output.mkdir(parents=True)
            np.save(args.output/'baseline-depth.npy',counts,allow_pickle=False)
            plot(counts,args.output/'baseline.png')
            final=coverage(mask,candidate)
            np.save(args.output/'candidate-depth.npy',final,allow_pickle=False)
            plot(final,args.output/'candidate.png')
            (args.output/'pattern.json').write_text(json.dumps(dict(offsets_tile_fraction=candidate.tolist()),indent=2)+'\n')
            with (args.output/'offsets.csv').open('w',newline='') as f:
                w=csv.writer(f);w.writerow(['phase','dither_east_arcsec','dither_north_arcsec'])
                w.writerows((i,float(e),float(n)) for i,(e,n) in enumerate(sky))
            report.update(command=args.command,camera=asdict(camera),position_angle_deg=args.position_angle_deg,
                          mask_shape=list(mask.shape),mask_sha256=hashlib.sha256(np.ascontiguousarray(mask).tobytes()).hexdigest(),
                          model='Periodic interior focal-plane tile; nearest-cell shifts; fixed target-depth objective.',
                          baseline_offsets=base.tolist(),candidate_offsets=candidate.tolist(),
                          mask_source=str(args.mask.resolve()) if args.mask else 'WFST nine-CCD geometric reconstruction',
                          operational_policy_changed=False)
        (args.output/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
        print(args.output)
    except (ValueError,KeyError,OSError) as exc:parser.error(str(exc))


if __name__=='__main__':main()
