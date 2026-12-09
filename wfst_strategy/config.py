"""Read a project profile and resolve versioned pointing catalogs using ICRS degrees."""
import csv
import json
import math
import re
from importlib import resources
from datetime import date, datetime
from pathlib import Path
from zoneinfo import ZoneInfo


BUILTIN_WFST_REFERENCE = "builtin:wfst"
LENGHU_SITE = {"longitude_deg": 93.8972, "latitude_deg": 38.60638, "elevation_m": 4163.0}


def daily_plot_reference(profile):
    """Resolve a packaged or project-specific map, or None for a center plot."""
    value = profile.get("daily_plot_reference")
    if value is None:
        return None
    if value == BUILTIN_WFST_REFERENCE:
        return resources.files(__package__).joinpath("assets").joinpath("wfst_plan_map.npz")
    if not isinstance(value, str) or not value.strip():
        raise ValueError("daily_plot_reference must name a reference file or builtin:wfst")
    return Path(profile["_root"]) / value


def instant(value):
    result = datetime.fromisoformat(value.replace("Z", "+00:00"))
    if result.utcoffset() is None:
        raise ValueError(f"An offset or Z is required in {value}")
    return result


def nightly_filename_rule(profile):
    """Return the telescope's optional full-filename matcher and its calendar format."""
    pattern = profile.get("nightly_log_filename_pattern")
    fmt = profile.get("nightly_log_date_format", "%y%m%d")
    if pattern is None and "nightly_log_date_format" not in profile:
        return None
    if not isinstance(pattern, str) or not pattern:
        raise ValueError("Set nightly_log_filename_pattern with a named 'night' group")
    try:
        matcher = re.compile(pattern, re.IGNORECASE)
    except re.error as exc:
        raise ValueError(f"Invalid nightly_log_filename_pattern: {exc}") from exc
    if "night" not in matcher.groupindex:
        raise ValueError("nightly_log_filename_pattern needs a named 'night' group")
    sample = date(2024, 2, 29)
    try:
        if datetime.strptime(sample.strftime(fmt), fmt).date() == sample:
            return matcher, fmt
    except (TypeError, ValueError):
        pass
    raise ValueError("nightly_log_date_format must describe a full calendar date")


def table(path, required):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not set(required).issubset(reader.fieldnames or []):
            raise ValueError(f"{path} needs columns {', '.join(required)}")
        return list(reader)


def numeric(value, label, low, high, *, integer=False):
    if isinstance(value, bool):
        raise ValueError(f"{label} must be numeric")
    n = float(value)
    if not math.isfinite(n) or not low <= n <= high or (integer and not n.is_integer()):
        raise ValueError(f"Invalid {label}: {value}")
    return int(n) if integer else n


def telescope_site(profile):
    """Use the telescope's complete site, falling back to Lenghu when none is supplied."""
    site = profile.get("site")
    if site is None or site == {}:
        return LENGHU_SITE.copy()
    if not isinstance(site, dict) or any(site.get(key) is None for key in LENGHU_SITE):
        raise ValueError("site requires latitude_deg, longitude_deg and elevation_m together")
    return {name: numeric(site[name], f"site.{name}", low, high)
            for name, low, high in (("latitude_deg", -90, 90), ("longitude_deg", -360, 360),
                                    ("elevation_m", -1000, 10000))}


def coords(ra, dec):
    ra = numeric(ra, "RA in degrees", 0, 360)
    if ra == 360:
        raise ValueError("Use RA in [0, 360) degrees")
    return ra, numeric(dec, "Dec in degrees", -90, 90)


def check_recipe(recipe):
    bands = recipe["bands"]
    if not isinstance(bands, list) or not bands or any(not isinstance(b, str) or not b.strip() for b in bands) or len(set(bands)) != len(bands):
        raise ValueError("A recipe needs distinct, nonempty band names")
    recipe["exposure_seconds"] = numeric(recipe["exposure_seconds"], "exposure seconds", 0.001, 86400)
    recipe["exposures_per_band"] = numeric(recipe["exposures_per_band"], "exposures per band", 1, 10000, integer=True)


def load(path):
    path = Path(path).resolve()
    profile = json.loads(path.read_text(encoding="utf-8"))
    if profile["schema_version"] != 1:
        raise ValueError("Only schema_version 1 is supported")
    for key in ("project", "revision", "facility", "instrument_id", "targets", "exposures"):
        if not isinstance(profile[key], str) or not profile[key].strip():
            raise ValueError(f"Missing {key}")
    ZoneInfo(profile["timezone"])
    from .dither_policy import normalize_wf_dither, wf_dither_policies
    normalize_wf_dither(profile.get("wf_dither"))
    wf_dither_policies(profile)
    nightly_filename_rule(profile)
    profile["night_boundary_hour"] = numeric(profile.get("night_boundary_hour", 12), "night boundary hour", 0, 23, integer=True)
    if "night_sun_altitude_deg" in profile:
        profile["night_sun_altitude_deg"] = numeric(profile["night_sun_altitude_deg"], "night_sun_altitude_deg", -90, 90)
    for night in profile.get("complete_nights", []):
        date.fromisoformat(night)
    if not profile["programs"]:
        raise ValueError("Define at least one program")
    for name, rule in profile["programs"].items():
        check_recipe(rule)
        if not isinstance(rule["kind"], str) or not rule["kind"].strip():
            raise ValueError(f"{name}: invalid program kind")
        if rule["visit_rule"] not in ("any", "sequence"):
            raise ValueError(f"{name}: invalid visit_rule")
        cad = rule["cadence_nights"]
        if cad is not None:
            lower, upper = cad
            lower = numeric(lower, "min revisit nights", 1, 36525, integer=True)
            rule["cadence_nights"] = [lower, numeric(upper, "max revisit nights", lower, 36525, integer=True)]
        if rule.get("freshness_nights") is not None:
            rule["freshness_nights"] = numeric(rule["freshness_nights"], "freshness nights", 1, 36525, integer=True)
        rule["priority"] = numeric(rule["priority"], "priority", -1000000, 1000000, integer=True)
    grids = {}
    revisions = {}
    for name, ref in profile.get("grids", {}).items():
        if not ref["version"]:
            raise ValueError(f"{name}: grid needs a version")
        entries = {}
        for field in table(path.parent / ref["catalog"], ("field_id", "ra_deg", "dec_deg")):
            field_id = field["field_id"]
            if not field_id or field_id in entries:
                raise ValueError(f"{name}: missing or duplicate field {field_id}")
            entries[field_id] = dict(zip(("ra_deg", "dec_deg"), coords(field["ra_deg"], field["dec_deg"])))
        if ref.get("groups"):
            if not ref.get("group_version"):
                raise ValueError(f"{name}: group map needs a version")
            for member in table(path.parent / ref["groups"], ("field_id", "group")):
                field_id = member["field_id"]
                if field_id not in entries or "group" in entries[field_id] or not member["group"]:
                    raise ValueError(f"Invalid group membership for {field_id} in {name}")
                entries[field_id]["group"] = member["group"]
            if any("group" not in f for f in entries.values()):
                raise ValueError(f"Incomplete group map for {name}")
        grids[name] = entries
        revisions[name] = {"grid": ref["version"], "groups": ref.get("group_version")}
    for name, rule in profile["programs"].items():
        if rule.get("grid") and rule["grid"] not in grids:
            raise ValueError(f"{name}: unknown default grid {rule['grid']}")
    targets = []
    seen = set()
    for target in table(path.parent / profile["targets"], ("program", "target_id")):
        program = target["program"]
        key = (program, target["target_id"])
        if program not in profile["programs"] or not target["target_id"] or key in seen:
            raise ValueError(f"Unknown program or duplicate/empty target: {key}")
        seen.add(key)
        active = (target.get("active") or "true").strip().lower()
        if active not in ("true", "false"):
            raise ValueError(f"{key}: active must be true or false")
        target["active"] = active == "true"
        grid = target.get("grid") or profile["programs"][program].get("grid")
        field_id = target.get("field_id")
        if field_id:
            if field_id not in grids.get(grid, {}):
                raise ValueError(f"{key}: unresolved {grid}/{field_id}")
            if target.get("ra_deg") or target.get("dec_deg"):
                raise ValueError(f"{key}: supply field_id or independent coordinates")
            target.update(grids[grid][field_id], grid=grid, grid_version=revisions[grid]["grid"])
        else:
            if target.get("grid"):
                raise ValueError(f"{key}: supply a field ID for grid {grid}")
            target["ra_deg"], target["dec_deg"] = coords(target.get("ra_deg"), target.get("dec_deg"))
        for side in ("east", "north"):
            col = f"dither_{side}_arcsec"
            target[col] = numeric(target.get(col) or 0, col, -36000, 36000)
        check_window(target)
        targets.append(target)
    profile["_root"] = path.parent
    profile["_profile_path"] = path
    reference = daily_plot_reference(profile)
    if reference is not None and not reference.is_file():
        raise ValueError(f"Missing daily_plot_reference: {reference}")
    profile["_grid_revisions"] = revisions
    return profile, targets


def check_window(target):
    limits = [instant(target[k]) if target.get(k) else None for k in ("window_start", "window_end")]
    if all(limits) and limits[0] >= limits[1]:
        raise ValueError("Target window must end after its start")
