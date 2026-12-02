"""Prepare a numeric nightly plotting reference from the archived WFST inputs.

Run this script with NumPy and Healpy. The daily plotting command only needs
NumPy to read the resulting numeric arrays with allow_pickle=False.

WFST's WfstUtils.plot_groups_radec uses the archived equatorial SFD98 HEALPix
map, marks E(B-V) >= 0.15, and clears three circular regions. Their (RA, Dec,
radius) in degrees are (355, 0, 40), (180, 30, 60), and (120, 15, 13). The
FITS uses NESTED ordering. Healpy reads the first field into RING order, matching the
legacy read_map, query_disc, and projection. Each output mask cell samples the
HEALPix pixel containing its center. Rows run south to north, columns run east from RA 0.
Cell centers have RA = (column + 0.5) * 0.25 degrees and
Dec = -90 + (row + 0.5) * 0.25 degrees.

WfstUtils.find_ra_width omits grid row 0 and looks up width by the one-based
position in the remaining rows. Its nearest-grid distance is abs(delta RA) +
abs(delta Dec) in the original coordinate range. Width and height are angular
coordinate spans in degrees. In the east-left Mollweide projection the
notebook anchors its envelope at the listed (RA, Dec), then extends it to
(RA + width, Dec + 2.6 degrees). The map is centered on RA 270 degrees. Its
ecliptic overlay is the J2000 geocentric true ecliptic in ICRS coordinates.
The rectangles approximate the notebook field of view.
"""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory


def build(data_dir, output):
    """Read the original map and grid from a WFST data directory and write an NPZ."""
    import healpy as hp
    import numpy as np

    data_dir = Path(data_dir)
    reference = data_dir / "reference" / "sky"
    extinction = hp.read_map(str(reference / "EBV_SFD98_1_512.fits"), field=0, nest=False)
    nside = hp.get_nside(extinction)
    excluded = extinction >= 0.15
    for ra, dec, radius in [(355, 0, 40), (180, 30, 60), (120, 15, 13)]:
        center = hp.ang2vec(ra, dec, lonlat=True)
        excluded[hp.query_disc(nside, center, np.deg2rad(radius))] = False

    ra = (np.arange(1440) + 0.5) * 0.25
    dec = (np.arange(720) + 0.5) * 0.25 - 90
    pixels = hp.ang2pix(nside, ra[None, :], dec[:, None], lonlat=True)
    grid_dir = data_dir / "raw" / "grid"
    grid = np.load(grid_dir / "grid_dict.npy", allow_pickle=False)
    selected = grid[grid["field_ID"][1:]]
    # The original local width archive is a pickled dictionary in radians.
    widths = np.load(grid_dir / "w_fov_changed.npy", allow_pickle=True).item()
    field_widths = [widths[i] for i in range(1, len(selected) + 1)]

    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp_dir:
        temp = Path(temp_dir) / "plan_map.npz"
        np.savez_compressed(temp, mask=excluded[pixels],
                            grid_ra_deg=np.rad2deg(selected["ra"].astype(float)),
                            grid_dec_deg=np.rad2deg(selected["dec"].astype(float)),
                            width_deg=np.rad2deg(field_widths), height_deg=2.6)
        temp.replace(output)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Rebuild the WFST nightly plotting reference from its data archive.")
    parser.add_argument("--data-dir", type=Path, required=True,
                        help="WFST data directory containing raw/grid and reference/sky")
    parser.add_argument("--output", type=Path, required=True, help="Destination NPZ file")
    args = parser.parse_args(argv)
    try:
        build(args.data_dir, args.output)
    except (ImportError, OSError, ValueError, KeyError) as exc:
        parser.exit(2, f"build-plan-map: {exc}\n")
    print(args.output)


if __name__ == "__main__":
    main()
