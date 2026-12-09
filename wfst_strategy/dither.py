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


def legacy_phase(history_total):
    """Native WFST group/filter rule, including its historical integer truncation."""
    import math
    value = float(history_total)
    if not math.isfinite(value) or value < 0:
        raise ValueError("Dither history total must be finite and nonnegative")
    return "d" if int(value) % 2 == 0 else "no_d"


def legacy_ra_position(ra_rad, dec_rad, width_rad, flag):
    """Preserve WFST's RA-width shift; this is not a local east/north offset."""
    import math
    if flag not in ("d", "no_d"):
        raise ValueError("Expected legacy dither flag d or no_d")
    if not all(math.isfinite(x) for x in (ra_rad, dec_rad, width_rad)) or width_rad < 0:
        raise ValueError("Invalid dither coordinate or field width")
    ra = ra_rad + width_rad * 1 / 3 * (1 + 0.02) if flag == "d" else ra_rad
    return SkyCoord(ra=ra * u.rad, dec=dec_rad * u.rad)
