"""Apply east/north offsets in the pointing's local sky frame."""

import astropy.units as u
from astropy.coordinates import SkyCoord


def commanded_position(target):
    center = SkyCoord(float(target["ra_deg"]) * u.deg, float(target["dec_deg"]) * u.deg,
                      frame="icrs")
    east = float(target.get("dither_east_arcsec") or 0)
    north = float(target.get("dither_north_arcsec") or 0)
    if east or north:
        return center.spherical_offsets_by(east * u.arcsec, north * u.arcsec)
    return center
