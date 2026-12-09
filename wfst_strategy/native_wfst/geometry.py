"""WFST geometry, telescope-command coordinates, dithers and period maps."""

from ..dither import legacy_ra_position
from ..dither_policy import normalize_wf_dither, shifted_radians

import os
import re
import numpy as np
import matplotlib.pyplot as plt
import healpy as hp
from matplotlib.colors import ListedColormap
from healpy.newvisufunc import projview
from astropy import units as u
from astropy.coordinates import AltAz, Angle, GeocentricTrueEcliptic, SkyCoord, get_sun, get_body
from astropy.time import Time, TimeDelta


class Geometry:
    def __init__(self, runtime):
        self.runtime = runtime
        self.wf_dither = normalize_wf_dither()

    def wide_command_mask(self, commands, groups, limits, period):
        """Check emitted wide-field coordinates in ICRS after dithering and snake ordering."""
        keep = np.ones(len(commands), dtype=bool)
        omitted = []
        groups = np.asarray(groups, dtype=int)
        # Special EX targets can share a WF tile name. They carry a negative group ID.
        positions = np.flatnonzero((groups >= 0) & (groups < self.runtime.wf_count))
        if not len(positions):
            return keep, omitted
        rows = commands.iloc[positions]
        sky = SkyCoord(
            rows["2"].tolist(), rows["3"].tolist(), unit=(u.hourangle, u.deg), frame="icrs"
        )
        opening = Time(rows["1"].to_numpy(dtype=float), format="jd", scale="utc")
        offsets = rows["5"].to_numpy(dtype=float)[:, None] * np.array([0, 0.5, 1])
        stamps = opening[:, None] + TimeDelta(offsets, format="sec")
        horizontal = sky[:, None].transform_to(
            AltAz(obstime=stamps, location=self.runtime.location, pressure=0 * u.hPa)
        )
        low, high = limits
        alt = horizontal.alt.deg
        distance = np.maximum(low - alt, alt - high)
        for i in np.flatnonzero(np.max(distance, axis=1) > 0):
            column = np.argmax(distance[i])
            index = positions[i]
            keep[index] = False
            row = commands.iloc[index]
            omitted.append(
                dict(
                    period=int(period),
                    group=int(groups[index]),
                    band=str(row["4"]),
                    target=str(row["0"]),
                    command_ra=str(row["2"]),
                    command_dec=str(row["3"]),
                    shutter_open_utc=opening[i].iso,
                    exposure_seconds=float(row["5"]),
                    reason="altitude",
                    limits_deg=[low, high],
                    shutter_phase=("start", "midpoint", "end")[column],
                    altitude_deg=float(alt[i, column]),
                    utc=stamps[i, column].iso,
                )
            )
        return keep, omitted

    def get_moon_phase(self, time):
        sun = get_sun(time)
        moon = get_body("moon", time)
        elongation = sun.separation(moon)
        phase = np.arctan2(
            sun.distance * np.sin(elongation), moon.distance - sun.distance * np.cos(elongation)
        )
        return phase.to_value(u.deg), float((1 + np.cos(phase).value) / 2)

    def shift_ra(self, ra):
        if ra > np.pi / 2:
            return ra - np.pi * 3 / 2
        else:
            return ra + np.pi / 2

    def sci_dither_new(self, new_ref, dither_suffix=True):
        for i in range(len(new_ref)):
            sci = new_ref[i : i + 1]
            flag = str(sci["7"].values[0])
            if flag == "d":
                ra_sci = Angle(f"{sci['2'].values[0]}h").radian
                dec_sci = Angle(f"{sci['3'].values[0]}d").radian
                w_fov = self.find_ra_width(ra_sci, dec_sci)[0]
                name = str(sci["0"].values[0])
                if re.fullmatch(r"WF\d+sci", name):
                    ra_shifted, dec_shifted = shifted_radians(ra_sci, dec_sci, w_fov, self.wf_dither)
                    p_ref = SkyCoord(ra=ra_shifted * u.rad, dec=dec_shifted * u.rad)
                else:
                    p_ref = legacy_ra_position(ra_sci, dec_sci, w_fov, flag)
                index = new_ref.index[new_ref["1"] == sci["1"].values[0]].tolist()[0]
                new_ref.at[index, "2"] = p_ref.to_string("hmsdms").split()[0]
                new_ref.at[index, "3"] = p_ref.to_string("hmsdms").split()[1]
                t = Time(new_ref.at[index, "1"], format="jd", scale="utc")
                altaz = AltAz(obstime=t, location=self.runtime.location)
                new_ref.at[index, "6"] = float(p_ref.transform_to(altaz).to_string().split()[1])
            else:
                ra_sci = Angle(f"{sci['2'].values[0]}h").radian
                dec_sci = Angle(f"{sci['3'].values[0]}d").radian
                p_ref = SkyCoord(ra=ra_sci * u.rad, dec=dec_sci * u.rad)
                index = new_ref.index[new_ref["1"] == sci["1"].values[0]].tolist()[0]
                new_ref.at[index, "2"] = p_ref.to_string("hmsdms").split()[0]
                new_ref.at[index, "3"] = p_ref.to_string("hmsdms").split()[1]
                t = Time(new_ref.at[index, "1"], format="jd", scale="utc")
            name = str(new_ref.at[index, "0"])
            if dither_suffix and name.startswith("WF") and name.endswith("sci"):
                new_ref.at[index, "0"] = name + ("-2" if flag == "d" else "-1")
        return new_ref

    def add_ecliptic(self, fig, ax, **kwargs):
        if (fig is None) & (ax is None):
            fig, ax = plt.subplots()
        elif ax is None:
            ax = fig.add_subplot()
        elif fig is None:
            fig = plt.figure()
            fig.axes.append(ax)
        else:
            pass
        lon = np.linspace(0, 360, 100)
        lat = np.zeros(100)
        ecl = SkyCoord(
            lon=lon * u.deg, lat=lat * u.deg, frame=GeocentricTrueEcliptic(equinox="J2000")
        )
        icrs_l = ecl.icrs
        ra_l = icrs_l.ra.wrap_at(180 * u.deg).rad
        dec_l = icrs_l.dec.rad
        ra_l = np.array(list(map(self.shift_ra, ra_l)))
        ecliptic_dict = {"s": 5, "linestyle": "--", "color": "yellow", "label": "Ecliptic"}
        ecliptic_dict.update(kwargs)
        ax.scatter(-ra_l, dec_l, **ecliptic_dict)
        return (fig, ax)

    def plot_groups_radec(
        self, ra_select1, dec_select1, title="Obs groups", fig=None, ax=None, **patchkwargs
    ):
        viridis = plt.get_cmap("viridis_r", 256)
        viridis2 = viridis(np.linspace(0, 1, 256))
        newcolors = viridis(np.linspace(0, 1, 256))
        for i in range(1, 16):
            newcolors[i * 16 : (i + 1) * 16, :] = viridis2[(i - 1) * 16 : (i - 1) * 16 + 1, :]
        newcolors[0:32, :] = [220 / 256, 220 / 256, 220 / 256, 1]
        newcolors[0:1, :] = [256 / 256, 256 / 256, 256 / 256, 1]
        newcmp = ListedColormap(newcolors)
        if (fig is None) & (ax is None):
            fig, ax = plt.subplots()
        elif ax is None:
            ax = fig.add_subplot()
        elif fig is None:
            fig = plt.figure()
            fig.axes.append(ax)
        else:
            pass
        wmap_path = os.path.join(self.runtime.data, "EBV_SFD98_1_512.fits")
        wmap_map_I = hp.read_map(wmap_path)
        wmap_map_I = -wmap_map_I
        wmap_map_I[np.where(wmap_map_I > -0.15)] = 0
        wmap_map_I[np.where(wmap_map_I <= -0.15)] = 10
        wmap_map_I[
            hp.query_disc(
                hp.get_nside(wmap_map_I),
                hp.ang2vec(np.pi / 2, np.radians(-5)),
                radius=np.radians(40),
            )
        ] = 0
        wmap_map_I[
            hp.query_disc(
                hp.get_nside(wmap_map_I),
                hp.ang2vec(np.radians(60), np.radians(180)),
                radius=np.radians(60),
            )
        ] = 0
        wmap_map_I[
            hp.query_disc(
                hp.get_nside(wmap_map_I),
                hp.ang2vec(np.radians(75), np.radians(120)),
                radius=np.radians(13),
            )
        ] = 0
        m = wmap_map_I
        skykwargs = {
            "graticule": True,
            "graticule_labels": True,
            "rot": [270, 0],
            "hold": True,
            "cmap": newcmp,
            "min": 0,
            "max": 100,
            "cbar": False,
            "projection_type": "mollweide",
            "longitude_grid_spacing": 30,
            "custom_xtick_labels": [
                "4h",
                "2h",
                "0h",
                "22h",
                "20h",
                "18h",
                "16h",
                "14h",
                "12h",
                "10h",
                "8h",
            ],
        }
        ax.cla()
        projview(m, **skykwargs)
        ax = plt.gca()
        w_fov1 = self.find_ra_width(ra_select1, dec_select1)
        h_fov1 = np.array([np.deg2rad(2.6) for i in range(len(w_fov1))])
        plotkwargs = {"linewidth": 1, "edgecolor": "r", "facecolor": "w", "alpha": 0.2}
        for i in range(len(ra_select1)):
            ra_i = (
                ra_select1[i] - np.pi * 3 / 2
                if ra_select1[i] > np.pi / 2
                else ra_select1[i] + np.pi / 2
            )
            ax.add_patch(
                plt.Rectangle((-ra_i, dec_select1[i]), -w_fov1[i], h_fov1[i], **plotkwargs)
            )
        plt.text(-2.1, -0.25, "Dither Counts", c="r")
        for i in range(5):
            plotkwargs.update({"alpha": 0.2 * (i + 1)})
            ax.add_patch(plt.Rectangle((-2.0 + 0.2 * i, -0.5), -0.2, 0.2, **patchkwargs))
            plt.text(-2.1 + 0.2 * i, -0.62, f"{i + 1}", c="r")
        plt.title(f"{title}")
        return (fig, ax)

    def find_ra_width(self, ra, dec):
        grid = self.runtime.grid_dict
        ids = grid["field_ID"][1:]
        points = grid[ids]
        widths = self.runtime.widths
        values = []
        for x, y in zip(np.atleast_1d(ra), np.atleast_1d(dec)):
            index = int(np.argmin(abs(points["ra"] - x) + abs(points["dec"] - y))) + 1
            values.append(widths[min(index, len(widths))])
        return np.array(values)

    def radec_to_id(self, targets, k=1):
        return self.runtime.tile_tree.query(targets, k=k)[1]

    def id_to_radec(self, id):
        ra = self.runtime.grid_dict[id]["ra"]
        dec = self.runtime.grid_dict[id]["dec"]
        return (ra, dec)

    def group_to_radec(self, group):
        coord = self.runtime.grid_dict[self.runtime.group_starts[group]]
        return coord["ra"], coord["dec"]

    def local_to_utc(self, time0, timezoom=8):
        deltatime = TimeDelta(timezoom * 60 * 60, format="sec")
        return time0 - deltatime

    def radec_to_alt(
        self,
        start_time,
        end_time,
        ra,
        dec,
        delta=30,
        local2utc=None,
        iso=False,
        location=None,
        unit="rad",
    ):
        if local2utc is None:
            local2utc = 8.0
        if location is None:
            location = self.runtime.location
        if str(unit).lower() not in ("rad", "deg"):
            raise ValueError(
                "Coordinates require units of rad or deg and a declination within the poles"
            )
        unit = str(unit).lower()
        _dec_deg = float(np.degrees(dec)) if unit == "rad" else float(dec)
        if not -90.0 <= _dec_deg <= 90.0:
            raise ValueError(
                "Coordinates require units of rad or deg and a declination within the poles"
            )
        startl = Time(start_time, format="iso", scale="utc")
        start = self.local_to_utc(startl, local2utc)
        endl = Time(end_time, format="iso", scale="utc")
        end = self.local_to_utc(endl, local2utc)
        delta = TimeDelta(delta * 60, format="sec")
        n = int(((end - start) / delta).value) + 1
        timesl = startl + np.arange(n) * delta
        times = start + np.arange(n) * delta
        time_label = []
        alt_ls = []
        for t in range(len(times)):
            if iso:
                time_label.append(timesl[t].value)
            else:
                time_label.append(timesl[t].value[11:19])
            altaz_frame = AltAz(obstime=times[t], location=location)
            alt_ls.append(
                SkyCoord(ra, dec, frame="cirs", unit=u.rad if unit == "rad" else u.deg)
                .transform_to(altaz_frame)
                .alt.deg
            )
        alt_ls = np.array(alt_ls)
        time_label = np.array(time_label)
        return (alt_ls, time_label)

    def load_dh_names(self, names_file=None):
        table = np.load(
            names_file or self.runtime.data / "dh_names_DW_4.npy", allow_pickle=True
        ).item()
        return table["by_id"], table["by_group"]

    def rename_dh_names_csv(
        self, csv_path, names_file=None, out_path=None, name_col=None, dry_run=False, max_report=5
    ):
        by_id, _ = self.load_dh_names(names_file)
        with open(csv_path, "r", encoding="utf-8", newline="") as f:
            lines = f.read().splitlines()
        if not lines:
            return {"rows": 0, "dh": 0, "renamed": 0, "missed": 0, "col": None, "out": None}
        if name_col is None:
            ncol = max((len(l.split(",")) for l in lines))
            score = [0] * ncol
            for line in lines[1:]:
                parts = line.split(",")
                for j, p in enumerate(parts):
                    if re.match("^DHugr\\d+\\w*$", p.strip()):
                        score[j] += 1
            if not any(score):
                return {
                    "rows": len(lines) - 1,
                    "dh": 0,
                    "renamed": 0,
                    "missed": 0,
                    "col": None,
                    "out": csv_path,
                }
            name_col = int(np.argmax(score))
        out_lines = [lines[0]]
        stat = {"rows": len(lines) - 1, "dh": 0, "renamed": 0, "missed": 0, "col": name_col}
        samples = []
        for line in lines[1:]:
            parts = line.split(",")
            if len(parts) <= name_col:
                out_lines.append(line)
                continue
            m = re.match("^DHugr(\\d+)(\\w*)$", parts[name_col].strip())
            if not m:
                out_lines.append(line)
                continue
            stat["dh"] += 1
            hit = by_id.get(int(m.group(1))) if by_id else None
            if hit:
                suffix = m.group(2)
                suffix = "" if suffix == "sci" else suffix
                new = f"DHugr_{hit[0]}{suffix}"
                if len(samples) < max_report:
                    samples.append(f"{parts[name_col]} -> {new}")
                parts[name_col] = new
                stat["renamed"] += 1
                out_lines.append(",".join(parts))
            else:
                stat["missed"] += 1
                out_lines.append(line)
        text = "\n".join(out_lines) + "\n"
        if out_path is None:
            out_path = csv_path
        if not dry_run:
            with open(out_path, "w", encoding="utf-8", newline="") as f:
                f.write(text)
        stat["out"] = out_path
        return stat

    def load_dh_pointings(self, pointing_file=None):
        path = pointing_file or self.runtime.data / "DHugr_pointing_new.txt"
        out = {}
        if not path or not os.path.exists(path):
            raise FileNotFoundError(path)
        try:
            with open(path, "r", encoding="utf-8") as f:
                lines = f.read().splitlines()
        except OSError:
            raise
        for line in lines:
            t = line.replace("\r", "").strip()
            if not t or t.startswith("#"):
                continue
            parts = [x.strip() for x in t.split(",")]
            if len(parts) < 3 or not parts[0].lower().startswith("dhugr"):
                continue
            try:
                c = SkyCoord(parts[1], parts[2])
            except Exception:
                continue
            out[parts[0]] = (parts[1], parts[2], float(c.ra.rad), float(c.dec.rad))
        return out

    def _dh_sexa_parts(self, s, scale):
        t = str(s).strip().replace(" ", "")
        neg = t.startswith("-")
        t = t.lstrip("+-")
        if "h" in t or "d" in t or ":" in t:
            if "h" in t:
                a, rest = t.split("h", 1)
                b, sec = rest.split("m", 1)
                sec = sec.rstrip("s")
            elif "d" in t:
                a, rest = t.split("d", 1)
                b, sec = rest.split("m", 1)
                sec = sec.rstrip("s")
            else:
                a, b, sec = t.split(":")
            return ((-1.0 if neg else 1.0) * float(a), float(b), float(sec))
        val = float(t) * (-1.0 if neg else 1.0)
        a = int(val)
        b = int((val - a) * 60)
        sec = (val - a - b / 60.0) * 3600.0
        return (a, b, sec)

    def _fmt_dh_coord(self, ra_src, dec_src, style):
        if style == "deg":
            ha, hm, hs = self._dh_sexa_parts(ra_src, "ra")
            da, dm, ds = self._dh_sexa_parts(dec_src, "dec")
            ra_h = ha + hm / 60.0 + hs / 3600.0
            dec_d = np.sign(da if da else 1.0) * (abs(da) + dm / 60.0 + ds / 3600.0)
            return (f"{ra_h * 15.0 % 360.0:.11f}", f"{dec_d:.11f}")
        ha, hm, hs = self._dh_sexa_parts(ra_src, "ra")
        da, dm, ds = self._dh_sexa_parts(dec_src, "dec")
        neg = str(dec_src).strip().startswith("-")
        sign = "-" if neg else "+" if style == "hmsdms" else ""
        ra_a, dec_a = (int(ha) % 24, int(abs(da)))
        if style == "hmsdms":
            return (
                f"{ra_a:02d}h{int(hm):02d}m{hs:011.8f}s",
                f"{sign}{dec_a:02d}d{int(dm):02d}m{ds:011.8f}s",
            )
        return (
            f"{ra_a:02d}:{int(hm):02d}:{hs:017.14f}",
            f"{sign}{dec_a}:{int(dm):02d}:{ds:017.14f}",
        )

    def _parse_dh_coord_fallback(self, ra_s, dec_s):

        def _to_deg(s, scale):
            sign = -1.0 if s.strip().startswith("-") else 1.0
            p = s.strip().lstrip("+-").split(":")
            if len(p) != 3:
                raise ValueError(s)
            h, m, sec = (float(p[0]), float(p[1]), float(p[2]))
            return sign * (h + m / 60.0 + sec / 3600.0) * scale

        return SkyCoord(_to_deg(ra_s, 15.0) * u.deg, _to_deg(dec_s, 1.0) * u.deg)

    def retarget_dh_csv(
        self,
        csv_path,
        names_file=None,
        pointing_file=None,
        out_path=None,
        name_col=None,
        dry_run=False,
        max_report=5,
    ):
        pts = self.load_dh_pointings(pointing_file)
        with open(csv_path, "r", encoding="utf-8", newline="") as f:
            lines = f.read().splitlines()
        if not lines:
            return {
                "rows": 0,
                "dh": 0,
                "retargeted": 0,
                "missed": 0,
                "max_shift_arcmin": 0.0,
                "col": None,
                "out": None,
            }
        if not pts:
            return {
                "rows": len(lines) - 1,
                "dh": 0,
                "retargeted": 0,
                "missed": 0,
                "max_shift_arcmin": 0.0,
                "col": None,
                "out": csv_path,
            }
        if name_col is None:
            ncol = max((len(l.split(",")) for l in lines))
            score = [0] * ncol
            for line in lines[1:]:
                for j, p in enumerate(line.split(",")):
                    if re.match("^DHugr", p.strip()):
                        score[j] += 1
            if not any(score):
                return {
                    "rows": len(lines) - 1,
                    "dh": 0,
                    "retargeted": 0,
                    "missed": 0,
                    "max_shift_arcmin": 0.0,
                    "col": None,
                    "out": csv_path,
                }
            name_col = int(np.argmax(score))
        ra_col, dec_col = (name_col + 2, name_col + 3)
        by_id, _ = self.load_dh_names(names_file)
        style = "hmsdms"
        for line in lines[1:60]:
            parts = line.split(",")
            if len(parts) > dec_col and re.search("\\d", parts[dec_col]):
                style = (
                    "hmsdms"
                    if "d" in parts[dec_col]
                    else "colon" if ":" in parts[dec_col] else "deg"
                )
                break
        stat = {
            "rows": len(lines) - 1,
            "dh": 0,
            "retargeted": 0,
            "missed": 0,
            "max_shift_arcmin": 0.0,
            "col": name_col,
        }
        out_lines = [lines[0]]
        samples = []
        for line in lines[1:]:
            parts = line.split(",")
            if len(parts) <= max(name_col, ra_col, dec_col):
                out_lines.append(line)
                continue
            raw = parts[name_col].strip()
            if not raw.lower().startswith("dhugr"):
                out_lines.append(line)
                continue
            stat["dh"] += 1
            if raw.startswith("DHugr_"):
                key = raw
            else:
                m = re.match("^DHugr(\\d+)(\\w*)$", raw)
                hit = by_id.get(int(m.group(1))) if m and by_id else None
                key = f"DHugr_{hit[0]}" if hit else None
            rec = pts.get(key) if key else None
            if not rec:
                stat["missed"] += 1
                out_lines.append(line)
                continue
            try:
                old = SkyCoord(parts[ra_col].strip(), parts[dec_col].strip())
            except Exception:
                old = self._parse_dh_coord_fallback(parts[ra_col].strip(), parts[dec_col].strip())
            c = SkyCoord(rec[2] * u.rad, rec[3] * u.rad)
            parts[ra_col], parts[dec_col] = self._fmt_dh_coord(rec[0], rec[1], style)
            if old is not None:
                sep = float(old.separation(c).arcmin)
                stat["max_shift_arcmin"] = max(stat["max_shift_arcmin"], sep)
                if len(samples) < max_report and sep > 0.001:
                    samples.append(f"{key} {sep:.1f}'")
            stat["retargeted"] += 1
            out_lines.append(",".join(parts))
        if out_path is None:
            out_path = csv_path
        if not dry_run:
            with open(out_path, "w", encoding="utf-8", newline="") as f:
                f.write("\n".join(out_lines) + "\n")
        stat["out"] = out_path
        return stat
