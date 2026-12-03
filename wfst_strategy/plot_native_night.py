"""Render the sky map from a merged native WFST observing list."""

import csv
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


def render_native_night(csv_path, png_path, night, profile):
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
    for row in rows:
        position = native_pointing(row["2"], row["3"])
        ra, dec = position.ra.deg, position.dec.deg
        band = (row["4"] or "").strip()
        if not band or not np.isfinite([ra, dec]).all():
            raise ValueError("Every exposure needs a filter and finite pointing coordinates")
        exposures.append(dict(commanded_ra_deg=ra, commanded_dec_deg=dec, band=band))

    # The native JD is shutter open. Round the UTC labels to the map's one-second precision.
    starts = Time(jd, format="jd", scale="utc", precision=0)
    with iers.conf.set_temp("auto_download", False):
        start = starts.min()
        end = (starts + TimeDelta(seconds, format="sec")).max()
    render_daily_plan(png_path, dict(project=profile["project"], status="Plan", night=str(night),
                                     start_utc=start.utc.isot + "Z", end_utc=end.utc.isot + "Z",
                                     exposures=exposures), profile)
