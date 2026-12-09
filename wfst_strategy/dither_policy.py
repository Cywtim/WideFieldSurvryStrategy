"""Portable WF two-position policy, shared by commands and log association.

Fractions multiply coordinate widths, not local tangent-plane east/north.
This module intentionally has no astronomy, plotting, filesystem or numpy imports.
"""
import math

DEFAULT_WF_DITHER = {"ra_fraction": 0.34, "dec_fraction": 0.0, "dec_height_deg": 2.6}


def normalize_wf_dither(value=None):
    if value is None:
        value = {}
    if not isinstance(value, dict) or set(value) - set(DEFAULT_WF_DITHER):
        raise ValueError("wf_dither accepts ra_fraction, dec_fraction and dec_height_deg")
    result = dict(DEFAULT_WF_DITHER, **value)
    for key, raw in result.items():
        if isinstance(raw, bool) or not isinstance(raw, (int, float)) or not math.isfinite(raw):
            raise ValueError(f"wf_dither.{key} must be finite numeric")
        result[key] = float(raw)
    if not 0 < result["dec_height_deg"] <= 180:
        raise ValueError("wf_dither.dec_height_deg must be in (0, 180]")
    return result


def wf_dither_policies(profile):
    """Legacy is always recognized; retain previous custom policies explicitly."""
    history = profile.get("wf_dither_history", [])
    if not isinstance(history, list):
        raise ValueError("wf_dither_history must be a list of previous policy objects")
    policies = [normalize_wf_dither(), normalize_wf_dither(profile.get("wf_dither"))]
    policies.extend(normalize_wf_dither(item) for item in history)
    unique = []
    for item in policies:
        if item not in unique:
            unique.append(item)
    return unique


def shifted_radians(ra, dec, width, policy=None):
    cfg = normalize_wf_dither(policy)
    if not all(math.isfinite(v) for v in (ra, dec, width)) or width < 0:
        raise ValueError("Invalid base coordinate or RA field width")
    # Preserve the exact historical operation order for the default coefficient.
    dra = width * 1 / 3 * (1 + .02) if cfg["ra_fraction"] == .34 else width * cfg["ra_fraction"]
    shifted_dec = dec + math.radians(cfg["dec_height_deg"] * cfg["dec_fraction"])
    if not -math.pi/2 <= shifted_dec <= math.pi/2:
        raise ValueError("Configured WF dither moves declination outside [-90, 90]")
    return ra + dra, shifted_dec
