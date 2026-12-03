# Independent temporary visits at period boundaries

For a fresh WFST night, `plan-night --night YYYY-MM-DD --spec requests.json --output-dir TRIAL` generates the science periods and evaluates the independent requests in one command. Use `plan-periods` to try a time-limited target around an existing sequence of science periods. The science scaffold supplies the pointings, filters, order and integration times. Generate it with the requested WF and DH filters first. A period trial can retime science exposures and preserves their observing commands and relative order.

## Run a trial

From the strategy environment, point the command at the telescope profile. Supply the observing night, one or more requests, and a separate output directory.

```sh
python -m wfst_strategy --profile "$profile" plan-periods --night 2026-12-03 \
  --spec ep.json --output-dir "$trial_dir"
```

The default source is the telescope’s `obs/YYMMDD/`. Use `--period-dir DIR` for a different indexed schedule. To plan straight from an unpublished notebook run, pass `--native-csv FULL.csv --native-period-csv PERIOD_0.csv PERIOD_1.csv` with exactly that run’s numbered CSVs. The full-night CSV must already have its final DH names and commanded coordinates. Generate the science scaffold with independent temp targets omitted when possible. When replaying a night, the command extracts existing exposures for the selected native target IDs before placing their new visits.

This example specifies a one-night request in `ep.json`. The source for this particular night has a legacy index without program labels, so the mapping gives its six source periods. New trial indexes include these labels. The band lists under `science_bands` check the supplied science scaffold. The request has its own band list.

```json
{
  "requests": [{
    "target_id": "EP251020a",
    "ra_deg": 74.27660016117,
    "dec_deg": -11.72779976994,
    "bands": ["u", "r"],
    "exposure_seconds": 90,
    "exposures_per_band": 1,
    "ordered": false
  }],
  "period_kinds": {"0": "EX", "1": "DH", "2": "DH", "3": "WF", "4": "WF", "5": "WF"},
  "science_bands": {"WF": ["u", "r"], "DH": ["u", "g", "r"]}
}
```

For a saved request, use `--temp TARGET_ID`; a spec can still supply the period labels and telescope settings. `temp add` and `temp edit` accept `--ordered-bands` or `--any-band-order`, `--keep-together` or `--allow-split`, `--max-gap-seconds`, `--min-altitude-deg` and `--max-altitude-deg`. Use `--clear-max-gap` to remove an earlier limit. One-night JSON requests accept `window_start` and `window_end` with UTC offsets, `min_altitude_deg`, `max_altitude_deg`, `ordered`, `allow_split` and `max_gap_seconds`. By default, the boundary planner can split bands and choose their order. To keep a multicolor sequence together use `"allow_split": false`, and specify an order or maximum gap if the science needs one. The gap runs from shutter close to the next shutter open. Requests are considered in priority order, then by deadline.

## Timing, visibility and results

The command uses the telescope site and the normal solar allocation for the observing night. `--start` and `--end` override the corresponding solar boundary. The opening, the closing, and each junction between consecutive periods are candidates. A junction is counted once, including WF→DH and DH→WF. Each insertion accounts for the filter and commanded pointing on **both** sides, and checks the request's altitude and time window. A revised science timeline must also pass visibility and allocation checks. When several requests compete, the planner considers them in priority and deadline order. Within a feasible route it tries retaining the input timing first. If that fails, it can reclaim the time of a removed temp visit inside its original period. Unselected independent temp periods keep their existing shutter times. Among feasible routes it compares added setup and waiting time, then angular travel, then minimum altitude. The search preserves native science-period order.

The telescope profile can define `period_planning.instrument` and `period_planning.period_limits`. A trial may override these using top-level `instrument` and `period_limits` in the spec. For the native WFST workflow, a filter change costs 300 seconds and the post-temp allowance is 60 seconds. Native WF and DH have different pointing-altitude limits. If a measured `slew_rate_deg_per_second` is available, the model includes angular travel time in addition to the fixed slew cost. Otherwise it uses the configured time allowance and compares angular distances separately.

The trial directory contains the merged list and sky map, a CSV and PNG for each numbered period, and `index.csv` with its kind and original science-period number. Contiguous exposures for the same temporary target at the same junction share a `temp` period. `trial-input.json` records the effective requests and settings. `comparison.json` records the source hashes, accepted boundaries and unplaced requests, commanded coordinates' cumulative angular travel, filter changes, exposure counts, and science time shifts. Check `status` and `unplaced` before using the trial. The output is a proposed schedule; the observing history is updated separately from the telescope's delivered log.
