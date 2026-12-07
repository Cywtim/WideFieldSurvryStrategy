"""Resolve the WFST period recipe and recurring targets for one local evening."""

import json
import math
from datetime import date
from pathlib import Path

from ..config import coords, numeric, table
from .wf_balance import rolling_balance


def _bands(requested, program, profile):
    allowed = profile["programs"][program]["bands"]
    if not isinstance(requested, (list, tuple)) or not requested:
        raise ValueError(f"Supply a nonempty list of {program} bands")
    if len(set(requested)) != len(requested) or any(b not in allowed for b in requested):
        raise ValueError(f"{program} bands must be distinct members of {allowed}")
    return list(requested)


def _validate_options(options):
    for key in ("extra_first_segment", "lookahead_gate"):
        if not isinstance(options[key], bool):
            raise ValueError(f"{key} must be true or false")
    # A zero-length period never advances the scheduler's clock.
    limits = {
        "period_hours": (1 / 3600, 24),
        "dh_per_period": (1, 2),
        "dh_alt_min": (-90, 90),
        "alt_lower_sci": (-90, 90),
        "alt_upper_sci": (-90, 90),
        "lookahead_max_delay": (0, 1440),
        "group_overhead": (0, 86400),
    }
    for name, (low, high) in limits.items():
        options[name] = numeric(options[name], name, low, high, integer=(name == "dh_per_period"))
    if options["alt_lower_sci"] >= options["alt_upper_sci"]:
        raise ValueError("alt_lower_sci must be strictly below alt_upper_sci")
    if options["single_band_per_night"] is not None:
        key = "single_band_per_night"
        options[key] = numeric(options[key], key, 0, 1000000, integer=True)


def altitude_limits(profile, program, spec=None):
    """Resolve the shutter altitude limits used by the period planner."""
    defaults = profile.get("period_planning", {})
    spec = spec or {}
    limits = {"max_altitude_deg": 90, **profile["instrument"], **defaults.get("instrument", {}),
              **spec.get("instrument", {}), **defaults.get("period_limits", {}).get(program, {}),
              **spec.get("period_limits", {}).get(program, {})}
    low, high = (numeric(limits[k], f"{program} {k}", -90, 90) for k in ("min_altitude_deg", "max_altitude_deg"))
    if low > high:
        raise ValueError(f"{program} minimum altitude exceeds the maximum")
    return low, high


def _extra_entry(row, pointing, path):
    name = row["source_name"]
    if row["placement"] not in {"before", "after"} or row["mandatory"].lower() not in {"true", "false"}:
        raise ValueError(f"{path}: invalid placement or mandatory flag on {name!r}")
    distance = row["legacy_max_separation_rad"]
    cadence = row["cadence"]
    return dict(extra_id=pointing, extra_name=name,
                extra_exp=numeric(row["exposure_seconds"], "exposure seconds", 0.001, 86400),
                extra_group=int(row["legacy_group"]) if row["legacy_group"] else None,
                extra_dist=numeric(distance, "maximum separation", 0, math.pi) if distance else None,
                extra_when=row["placement"], extra_must=row["mandatory"].lower() == "true",
                extra_cadence=numeric(cadence, "cadence minutes", 0.001, 1440) if cadence else None)


def _append_extra(options, entry):
    for key, value in entry.items():
        options[key].append(value)


def _optional_targets(options, root, catalog, night, explicit_ids):
    path = root / catalog
    columns = ("source_name", "enabled", "field_id", "ra_deg", "dec_deg", "window_start", "window_end",
               "exposure_seconds", "legacy_group", "legacy_max_separation_rad", "placement", "mandatory", "cadence")
    entries = []
    group_sides = {}
    names = set(options["extra_name"])
    for row in table(path, columns):
        name = row["source_name"]
        enabled = row["enabled"].strip().lower()
        if not name or name in names or enabled not in {"true", "false"}:
            raise ValueError(f"{path}: missing or duplicate source name, or invalid enabled flag on {name!r}")
        names.add(name)
        if enabled == "false" or name in explicit_ids:
            continue
        start, end = [date.fromisoformat(row[k]) if row[k] else None for k in ("window_start", "window_end")]
        if start and end and start > end:
            raise ValueError(f"{path}: reversed observing nights on {name!r}")
        if (start and night < start) or (end and night > end):
            continue
        if row["mandatory"].lower() != "false":
            raise ValueError(f"{path}: project optional target {name!r} must have mandatory=false")
        if row["field_id"]:
            pointing = int(row["field_id"])
            if pointing < 0 or row["ra_deg"] or row["dec_deg"]:
                raise ValueError(f"{path}: {name!r} requires either a grid field ID or coordinates")
        else:
            pointing = list(map(math.radians, coords(row["ra_deg"], row["dec_deg"])))
        entry = _extra_entry(row, pointing, path)
        entries.append((entry, pointing if row["field_id"] else None))
        if entry["extra_group"] is not None and entry["extra_cadence"] is None:
            group_sides.setdefault(entry["extra_group"], set()).add(entry["extra_when"])

    targets = []
    for entry, field_id in entries:
        group = entry["extra_group"]
        target = dict(target_id=entry["extra_name"], field_id=field_id,
                      exposure_seconds=entry["extra_exp"], legacy_group=group)
        if entry["extra_cadence"] is not None:
            target["cadence_minutes"] = entry["extra_cadence"]
        if entry["extra_cadence"] is None and len(group_sides.get(group, ())) > 1:
            # The native writer has separate before/after queues. Let the boundary
            # planner choose a single side for this group in each requested band.
            target["native_deferral"] = "mixed_group_placement"
        else:
            _append_extra(options, entry)
        targets.append(target)
    return targets


def _recurring_options(profile, recipe, night, wf_bands, explicit_ids):
    programs = recipe["recurring_programs"]
    if not isinstance(programs, list) or len(set(programs)) != len(programs):
        raise ValueError("recurring_programs must be a list of distinct recurring program names")
    for program in programs:
        rule = profile["programs"].get(program, {})
        if rule.get("kind") != "recurring":
            raise ValueError(f"{program}: expected a recurring survey program")
        if not set(wf_bands).issubset(rule["bands"]):
            raise ValueError(f"{program} shares the WF pass and must support all selected WF bands")

    columns = ("program", "target_id", "ra_deg", "dec_deg", "source_name", "odd_day_ra_delta_deg",
               "odd_day_dec_delta_deg", "exposure_seconds", "legacy_group", "legacy_max_separation_rad",
               "placement", "mandatory", "cadence")
    path = Path(profile["_root"]) / recipe["recurring_catalog"]
    result = {key: [] for key in ("extra_id", "extra_name", "extra_exp", "extra_group", "extra_dist",
                                  "extra_when", "extra_must", "extra_cadence")}
    seen = set()
    for row in table(path, columns):
        program = row["program"]
        if program not in programs:
            continue
        key = (program, row["target_id"])
        if key in seen or not key[1] or not row["source_name"]:
            raise ValueError(f"{path}: duplicate or missing target identity in {key}")
        seen.add(key)
        ra, dec = coords(row["ra_deg"], row["dec_deg"])
        if night.day % 2:
            ra = (ra + float(row["odd_day_ra_delta_deg"] or 0)) % 360
            dec += float(row["odd_day_dec_delta_deg"] or 0)
            ra, dec = coords(ra, dec)
        _append_extra(result, _extra_entry(row, [math.radians(ra), math.radians(dec)], path))
    missing = set(programs) - {program for program, target in seen}
    if missing:
        raise ValueError(f"{path}: no targets for {sorted(missing)}")
    if recipe.get("optional_temp_catalog"):
        result["optional_temp"] = _optional_targets(result, Path(profile["_root"]),
                                                   recipe["optional_temp_catalog"], night, explicit_ids)
    return result


def build_options(profile, night, *, wf_bands=None, dh_bands=None, overrides=None, explicit_temp_ids=(),
                  targets=None, history_events=None, eligible_fields=None):
    """Build native science settings. Explicit band lists take precedence over the nightly recipe.

    Overrides may supply wf_bands, dh_bands, wf_balance, recurring_programs, excluded_dh_groups or
    individual settings from the recipe's options dictionary (inside an options object).
    Night is the civil date of the evening at the telescope, including for dawn exposures.
    """
    if isinstance(night, str):
        night = date.fromisoformat(night)
    project = Path(profile["_root"])
    recipe = json.loads((project / profile["native"]["recipe"]).read_text(encoding="utf-8"))
    overrides = {} if overrides is None else overrides
    if not isinstance(overrides, dict):
        raise ValueError("Nightly recipe overrides must be a JSON object")
    unknown = set(overrides) - {"wf_bands", "dh_bands", "wf_balance", "recurring_programs", "excluded_dh_groups", "options"}
    if unknown:
        raise ValueError(f"Unknown nightly recipe keys: {sorted(unknown)}")
    options = recipe["options"].copy()
    edits = overrides.get("options", {})
    if not isinstance(edits, dict) or set(edits) - set(options):
        raise ValueError(f"Nightly options must be drawn from {sorted(options)}")
    options.update(edits)
    _validate_options(options)
    recipe.update(overrides)
    if recipe.get("wf_balance") is None:
        wide = _bands(wf_bands if wf_bands is not None else recipe["wf_bands"], "WF", profile)
    else:
        requested, source = None, "monthly_history"
        if wf_bands is not None:
            requested, source = _bands(wf_bands, "WF", profile), "explicit_wf_bands"
        elif "wf_bands" in overrides:
            requested, source = _bands(overrides["wf_bands"], "WF", profile), "nightly_recipe"
        options["wf_balance"] = rolling_balance(profile, night, recipe["wf_balance"], requested, source,
                                                targets=targets, history_events=history_events, eligible_fields=eligible_fields)
        wide = options["wf_balance"]["selected_bands"]
    deep = _bands(dh_bands if dh_bands is not None else recipe["dh_bands"], "DH", profile)

    deep_program = profile["programs"]["DH"]
    group_file = project / profile["grids"][deep_program["grid"]]["groups"]
    groups = {int(row["group"]) for row in table(group_file, ("group",))}
    excluded = recipe["excluded_dh_groups"]
    if (not isinstance(excluded, list) or any(type(group) is not int for group in excluded)
            or not set(excluded).issubset(groups)):
        raise ValueError(f"excluded_dh_groups must identify DH groups from {group_file}")

    # On a two-filter WF pass, a single additional DH filter goes between
    # the two WF filters. The full requested list also covers independent DH sets.
    extra_band = [band for band in deep if band not in wide]
    options.update(
        band_order=dict(enumerate(wide)),
        DH_band_order={0: extra_band[0]} if len(extra_band) == 1 else {},
        dh_filters=deep,
        DH_group_num=len(groups),
        exgroups=excluded,
        ex_alt_limits=altitude_limits(profile, "EX"),
        wf_alt_limits=altitude_limits(profile, "WF"),
        temp_alt_limits=altitude_limits(profile, "temp"),
        wf_exp_time=profile["programs"]["WF"]["exposure_seconds"],
        dh_exp_time=deep_program["exposure_seconds"],
        dh_filter_change=numeric(profile["period_planning"]["instrument"]["filter_change_seconds"],
                                 "filter change seconds", 0, 86400),
    )
    options.update(_recurring_options(profile, recipe, night, wide, set(explicit_temp_ids)))
    return options
