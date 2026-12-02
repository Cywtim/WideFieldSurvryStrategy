"""Topocentric Moon positions from Astropy's bundled solar-system ephemeris."""

from astropy.coordinates import get_body


def horizontal_moon(times, frame):
    moon = get_body("moon", times, location=frame.location, ephemeris="builtin")
    return moon.transform_to(frame)
