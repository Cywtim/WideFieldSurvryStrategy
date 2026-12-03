"""Solar night boundaries and sampled target visibility for draft planning, in UTC."""

from datetime import timedelta

import astropy.units as u
import numpy as np
from astropy.coordinates import AltAz, EarthLocation, get_sun
from astropy.time import Time
from astropy.utils import iers

from .moon import horizontal_moon


def earth_location(site):
    return EarthLocation.from_geodetic(site["longitude_deg"] * u.deg,
                                       site["latitude_deg"] * u.deg,
                                       site["elevation_m"] * u.m)


def solar_window(site, start, end, altitude_deg):
    """Find the longest interval below the solar altitude within the given UTC bounds."""
    place = earth_location(site)
    origin = Time(start)
    duration = (end - start).total_seconds()
    offsets = np.linspace(0, duration, int(np.ceil(duration / 600)) + 1)

    def below(seconds):
        times = origin + seconds * u.s
        frame = AltAz(obstime=times, location=place, pressure=0 * u.hPa)
        return get_sun(times).transform_to(frame).alt.deg < altitude_deg

    # As in the full-night notebook, bracket at ten minutes and refine every
    # crossing to one second. Local observing nights can span a DST change.
    with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None):
        dark = below(offsets)
        if not dark.any():
            raise ValueError(f"No solar window: the Sun does not fall below {altitude_deg:g} degrees "
                             "during the selected observing night")
        changes = np.flatnonzero(dark[1:] != dark[:-1])
        lo, hi = offsets[changes], offsets[changes + 1]
        while np.any(hi - lo > 1):
            mid = (lo + hi) / 2
            same_side = below(mid) == dark[changes]
            lo, hi = np.where(same_side, mid, lo), np.where(same_side, hi, mid)

    edges = np.r_[0, (lo + hi) / 2, duration]
    first_dark = 0 if dark[0] else 1
    left, right = max(zip(edges[first_dark::2], edges[first_dark + 1::2]),
                      key=lambda span: span[1] - span[0])
    # The notebook passes whole-second timestamps to its scheduler.
    return start + timedelta(seconds=int(left)), start + timedelta(seconds=int(right))


class NightSky:
    """Accept only intervals bounded by adjacent passing samples, at most 60 s apart."""

    def __init__(self, site, limits, start, end):
        self.limits = limits
        self.samples = [start]
        while self.samples[-1] < end:
            self.samples.append(min(end, self.samples[-1] + timedelta(seconds=60)))
        times = Time(self.samples)
        place = earth_location(site)
        self.frame = AltAz(obstime=times, location=place, pressure=0 * u.hPa)
        self.dark = get_sun(times).transform_to(self.frame).alt.deg <= limits["max_sun_altitude_deg"]
        self.moon = horizontal_moon(times, self.frame) if limits["min_moon_separation_deg"] else None

    def intervals(self, position):
        horizontal = position.transform_to(self.frame)
        good = self.dark & (horizontal.alt.deg >= self.limits["min_altitude_deg"])
        if self.moon is not None:
            good &= horizontal.separation(self.moon).deg >= self.limits["min_moon_separation_deg"]
        edges = np.diff(np.r_[False, good, False].astype(int))
        openings = np.flatnonzero(edges == 1)
        endings = np.flatnonzero(edges == -1) - 1
        return [(self.samples[a], self.samples[b]) for a, b in zip(openings, endings) if a < b]


def feasible_windows(site, limits, start, end, positions):
    # Use packaged Earth-orientation tables in an offline deployment. The result
    # is a sampled draft; approximate/predicted Earth orientation is sufficient.
    with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None):
        sky = NightSky(site, limits, start, end)
        return {key: sky.intervals(position) for key, position in positions.items()}
