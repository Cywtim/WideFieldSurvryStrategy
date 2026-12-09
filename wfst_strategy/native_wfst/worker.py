"""Run one isolated science simulation for the native nightly planner."""

import json
import random
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

import numpy as np

from .. import config, history
from ..dither_policy import normalize_wf_dither
from . import create_survey
from .native_inputs import check_layout
from .night_config import build_options, altitude_limits
from .wf_cadence import load_cadence
from .wf_selection import observable_fields


def main():
    work = Path.cwd()
    data = work / "data"
    settings = json.loads((work / "settings.json").read_text(encoding="utf-8"))
    profile, targets = config.load(settings["profile"])
    night = date.fromisoformat(settings["night"])
    seed = int(night.strftime("%y%m%d"))
    random.seed(seed)
    np.random.seed(seed)
    events = None
    if profile["programs"]["WF"].get("cadence_nights"):
        events, _ = history._load(profile, targets, Path(profile["_root"]) / profile["exposures"],
                                  night - timedelta(days=1))
    eligible = observable_fields(profile, targets, datetime.fromisoformat(settings["start"]),
                                 datetime.fromisoformat(settings["end"]), settings["constraints"]) if (
        profile["programs"]["WF"].get("cadence_nights")) else None
    options = build_options(profile, night, wf_bands=settings["wf_bands"], dh_bands=settings["dh_bands"],
                            overrides=settings["overrides"], explicit_temp_ids=settings.get("explicit_temp_ids", []),
                            targets=targets, history_events=events, eligible_fields=eligible)
    cadence = load_cadence(profile, targets, night, balance=options.get("wf_balance"), history_events=events)
    if cadence is not None and settings.get("monthly_visit_guard") and options.get("wf_balance"):
        cadence.enable_monthly_guard(options["wf_balance"])
    for program in ("EX", "WF", "temp"):
        options[f"{program.lower()}_alt_limits"] = altitude_limits(profile, program, settings["constraints"])
    # The native clock receives local CST strings. The CLI accepts offset-aware ISO times.
    cst = timezone(timedelta(hours=8))
    opening, closing = [datetime.fromisoformat(settings[key]).astimezone(cst).replace(tzinfo=None)
                        for key in ("start", "end")]
    meta = dict(wf_bands=list(options["band_order"].values()), dh_bands=options["dh_filters"],
                seed=seed, recipe=profile["native"]["recipe"], overrides=settings["overrides"])
    survey = create_survey(data, night=night.isoformat(), site=config.telescope_site(profile),
                           start_time=opening.isoformat(sep=" "), end_time=closing.isoformat(sep=" "), wf_cadence=cadence,
                           reserved_gaps={int(k): v for k, v in settings["reserved_gaps"].items()}, **options)
    survey.geometry.wf_dither = normalize_wf_dither(profile.get("wf_dither"))
    meta["wf_dither"] = survey.geometry.wf_dither.copy()
    survey.sequence.pair_retry_margin = settings.get("pair_retry_margin", 0)
    meta["pair_retry_margin"] = survey.sequence.pair_retry_margin
    if cadence is not None:
        meta["wf_cadence"] = cadence.report(survey.wf_filters)
    if "wf_balance" in options:
        meta["wf_balance"] = dict(options["wf_balance"], group_priority=survey.wf_monthly_priority)
    check_layout(profile, survey.runtime.groups, survey.runtime.wf_count)
    survey.step_over_DW()
    merged = survey.finalize_night(names_file=data / "dh_names_DW_4.npy",
                                   pointing_file=data / "DHugr_pointing_new.txt")
    if merged is None:
        raise ValueError(f"No observable native science period in the allocation on {night}")
    meta["optional_temp"] = survey.optional_results()
    meta["ex_omissions"] = [
        issue for issue in survey.ex_omissions if any(name not in survey.optional_temp for name in issue["targets"])
    ]
    meta["wf_omissions"] = survey.wf_omissions
    manifest = dict(merged=str(Path(merged).relative_to(work)),
                    periods=[str(Path(csv_path).relative_to(work)) for csv_path, _ in survey.period_files],
                    settings=meta)
    (work / "periods.json").write_text(json.dumps(manifest), encoding="utf-8")


if __name__ == "__main__":
    main()
