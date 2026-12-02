"""Export scheduled exposures in the WFST full-night observing-list format."""

import csv
from pathlib import Path
from urllib.parse import quote

import astropy.units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

from .config import instant


def _object_name(target, instrument_id):
    if target.get("log_name"):
        return target["log_name"]
    program, target_id = target["program"], str(target["target_id"])
    if instrument_id == "WFST" and program == "WF" and target_id.isascii() and target_id.isdigit():
        dithered = target.get("dither_east_arcsec") or target.get("dither_north_arcsec")
        return f"WF{target_id}sci-{'2' if dithered else '1'}"
    # IDs are scoped to a program. Escape each part so a slash inside an ID
    # cannot make two different targets produce the same name.
    return f"{quote(program, safe='')}/{quote(target_id, safe='')}"


def write_daily_csv(path: Path, draft: dict, profile: dict, targets: list) -> None:
    """Write one row per exposure, in the same order as the draft.

    The two leading indices and numbered headers match the merged WFST CSV.
    The seven data columns hold the object name, start JD (UTC), commanded
    ICRS RA and Dec, filter, integration in seconds, and geometric altitude
    (degrees) at the start of the exposure.
    """
    with Path(path).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("", "Unnamed: 0", "0", "1", "2", "3", "4", "5", "6"))
        rows = draft["exposures"]
        if not rows:
            return
        names = {(t["program"], str(t["target_id"])): _object_name(t, profile["instrument_id"])
                 for t in targets}
        positions = SkyCoord([row["commanded_ra_deg"] for row in rows],
                             [row["commanded_dec_deg"] for row in rows], unit=u.deg, frame="icrs")
        site = profile["site"]
        location = EarthLocation.from_geodetic(site["longitude_deg"] * u.deg,
                                               site["latitude_deg"] * u.deg,
                                               site["elevation_m"] * u.m)
        with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None):
            times = Time([instant(row["start_utc"]) for row in rows], scale="utc")
            frame = AltAz(obstime=times, location=location, pressure=0 * u.hPa)
            altitudes = positions.transform_to(frame).alt.deg

        ras = positions.ra.to_string(unit=u.hourangle, sep="hms", precision=8, pad=True)
        decs = positions.dec.to_string(unit=u.deg, sep="dms", precision=8, pad=True, alwayssign=True)
        for index, (row, jd, ra, dec, altitude) in enumerate(zip(rows, times.jd, ras, decs, altitudes)):
            name = names[(row["program"], str(row["target_id"]))]
            seconds = float(row["seconds"])
            writer.writerow((index, index, name, f"{jd:.10f}", ra, dec, row["band"],
                             int(seconds) if seconds.is_integer() else seconds, f"{altitude:.10f}"))
