"""Conservative sampled windows for draft planning, in UTC."""

from datetime import timedelta

import astropy.units as u
import numpy as np
from astropy.coordinates import AltAz, EarthLocation, get_sun
from astropy.time import Time
from astropy.utils import iers

from .moon import horizontal_moon


class NightSky:
    """Accept only intervals bounded by adjacent passing samples, at most 60 s apart."""

    def __init__(self, site, limits, start, end):
        self.limits = limits
        self.samples = [start]
        while self.samples[-1] < end:
            self.samples.append(min(end, self.samples[-1] + timedelta(seconds=60)))
        times = Time(self.samples)
        place = EarthLocation.from_geodetic(site["longitude_deg"] * u.deg,
                                            site["latitude_deg"] * u.deg,
                                            site["elevation_m"] * u.m)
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
