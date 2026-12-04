"""Render the sky map from a merged native WFST observing list."""

import csv
import re
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time, TimeDelta
from astropy.utils import iers

from .plot_daily_plan import render_daily_plan


def native_pointing(ra, dec):
    """Read native RA in decimal degrees or sexagesimal hours, and Dec in degrees."""
    ra_unit = u.hourangle if ":" in ra or "h" in ra.lower() else u.deg
    return SkyCoord(ra, dec, unit=(ra_unit, u.deg), frame="icrs")


def native_program_names(profile, targets):
    """Map native object names to the project programs that supply them."""
    programs = profile.get("programs", {})
    # A recurring program may use its sky area as a shared command name, e.g. M31.
    names = {p[3:]: p for p in programs if p.startswith("EX.")}
    temporary = set()
    for target in targets:
        program = target["program"]
        if program == "temp" or programs.get(program, {}).get("kind", "").lower() == "temp":
            temporary.update(filter(None, (target.get("target_id"), target.get("log_name"))))
        elif target.get("log_name"):
            names[target["log_name"]] = program
    # Registering a target does not reassign a science command with the same name.
    for name in temporary:
        names.setdefault(name, "temp")
    return names


def native_program(name, names, *, grid_provenance=False):
    """Classify an identified command; the first WF pointing can also be a grid temp."""
    catalog_program = names.get(name)
    if catalog_program not in {None, "temp", "WF"}:
        return catalog_program
    if name.startswith("DHugr"):
        return "DH"
    grid = re.fullmatch(r"WF\d+sci(?:-(\d+))?", name)
    if grid:
        return "WF" if grid_provenance or grid[1] == "2" else None
    return catalog_program


def render_native_night(csv_path, png_path, night, profile, *, targets=()):
    """Plot every commanded exposure from the final list for the given observing night."""
    with Path(csv_path).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not set("0123456").issubset(reader.fieldnames or []):
            raise ValueError("Expected native WFST observing-list columns 0 through 6")
        rows = list(reader)
    if not rows:
        raise ValueError("An empty observing list has no shutter interval to plot")

    jd = np.asarray([row["1"] for row in rows], dtype=float)
    seconds = np.asarray([row["5"] for row in rows], dtype=float)
    if not np.isfinite(jd).all():
        raise ValueError("Exposure start JDs must be finite")
    if not np.isfinite(seconds).all() or np.any(seconds <= 0):
        raise ValueError("Exposure durations must be positive and finite")
    exposures = []
    names = native_program_names(profile, targets)
    for row in rows:
        position = native_pointing(row["2"], row["3"])
        ra, dec = position.ra.deg, position.dec.deg
        band = (row["4"] or "").strip()
        if not band or not np.isfinite([ra, dec]).all():
            raise ValueError("Every exposure needs a filter and finite pointing coordinates")
        exposures.append(dict(commanded_ra_deg=ra, commanded_dec_deg=dec, band=band,
                              program=native_program(row["0"], names)))

    # The native JD is shutter open. Round the UTC labels to the map's one-second precision.
    starts = Time(jd, format="jd", scale="utc", precision=0)
    with iers.conf.set_temp("auto_download", False):
        start = starts.min()
        end = (starts + TimeDelta(seconds, format="sec")).max()
    render_daily_plan(png_path, dict(project=profile["project"], status="Plan", night=str(night),
                                     start_utc=start.utc.isot + "Z", end_utc=end.utc.isot + "Z",
                                     exposures=exposures), profile)
