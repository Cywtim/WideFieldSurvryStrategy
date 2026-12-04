# Independent temporary visits at period boundaries

For a fresh WFST night, `plan-night --night YYYY-MM-DD --spec requests.json --output-dir TRIAL` generates the science periods and evaluates the independent requests in one command. The native recipe also evaluates its enabled project candidates. The project's WF pass uses its catalog placement rules. Missing one-off optional visits can also compete for time before and after WF and DH periods. For one-off project temps sharing a nonempty `legacy_group`, select one boundary per band for the entire active group. The scheduler tests complete exposures and transitions in catalog order. A partial fit defers the whole group. If the planner must reserve time, it prefers a feasible boundary after a WF or DH period to extending a window before science. Different bands can use different boundaries. The project’s legacy angular threshold measures separation from a WF group center in the native pass. Boundary placement compares the actual commanded neighbors. An independently requested target uses automatic boundary placement. Use `plan-periods` to try a time-limited target around an existing sequence of science periods. The science scaffold supplies the pointings, filters, order and integration times. Generate it with the requested WF and DH filters first. A period trial can retime science exposures and preserves their observing commands and relative order.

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
    "placement": "auto",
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

## Automatic placement and agent review

Use `"placement": "auto"` or omit the field. The same default applies to existing temp requests. Use `temp add --placement auto` or `temp edit --placement auto` to state it explicitly. Each interior boundary is both after the previous period and before the next. At the start or end of the night, only one neighbor contributes a slew.

1. Run a trial with the intended source night, science filters and all requested targets. In `comparison.json`, inspect each target's `diagnostics[].candidates`. The planner retains up to three distinct per-band boundary choices and checks a bounded set of alternatives. The first is the script's default. The candidate marked `geometry_preferred` has the smallest extra slew among the reported choices. Candidates for a lower-priority target include the higher-priority reservations already selected.
2. For each band, compare the incoming and outgoing arcs with the direct arc between the two neighbors. The extra angular distance is their sum minus the direct arc. Use the target's altitude over the exposure, how it is rising or setting, and the filter and waiting costs to interpret a close decision. With a request to favor relative position, choose the lowest feasible detour consistent with the requested time window and scientific priorities. Compare the whole route when bands may split.
3. Use the chosen candidate's `boundary_by_band` in the **one-night request** and rerun with the same profile, date, filters, other requests and source schedule. For a registered request supplied via `--temp EP251020a`, a spec such as `{"requests":[{"target_id":"EP251020a","boundary_by_band":{"u":2,"r":3}}]}` applies those choices for that run. The numbers in this example belong to one science schedule. Number 0 is the opening, and number N follows the last of N source periods. Match the adjacent source period IDs, kinds and pointings when checking the result. Inserting temp periods changes the numbering in the final index.
4. A full science night may need time reserved at a boundary. `plan-night` includes possible reservations under `reservation_proposals.diagnostics` when it replans. A proposal estimates where to make room. Rerun it to generate and validate the actual night before choosing it. Check the final `placements`, `status`, science changes and any `visibility_violations`. If several visits compete, check every requested target again. Report a chosen side relative to both neighbors and include the reason for the choice.

## Timing, visibility and results

The command uses the telescope site and the normal solar allocation for the observing night. `--start` and `--end` override the corresponding solar boundary. The opening, the closing, and each junction between consecutive periods are candidates. A junction is counted once, including WF→DH and DH→WF. Each insertion accounts for the filter and commanded pointing on **both** sides, and checks the request's altitude and time window. A revised science timeline must also pass visibility and allocation checks. When several requests compete, the planner considers them in priority and deadline order. Within a feasible route it tries retaining the input timing first. If that fails, it can reclaim the time of a removed temp visit inside its original period. Unselected independent temp periods keep their existing shutter times. Among feasible routes it compares added setup and waiting time, then angular travel, then minimum altitude. The search preserves native science-period order.

The telescope profile can define `period_planning.instrument` and `period_planning.period_limits`. A trial may override these using top-level `instrument` and `period_limits` in the spec. For the native WFST workflow, a filter change costs 300 seconds and the post-temp allowance is 60 seconds. Native WF and DH have different pointing-altitude limits. If a measured `slew_rate_deg_per_second` is available, the model includes angular travel time in addition to the fixed slew cost. Otherwise it uses the configured time allowance and compares angular distances separately.

The trial directory contains the merged list and sky map, a CSV for each numbered period, and `index.csv` with its kind and original science-period number. The WF and DH period maps include nearby independent temp visits. Each map title identifies the periods plotted together. [Period map layout](plotting.md#wfst-period-maps)

Contiguous exposures for the same temporary target at the same junction share a `temp` period. `trial-input.json` records the effective requests and settings. `comparison.json` records the source hashes, accepted boundaries and unplaced requests, commanded coordinates' cumulative angular travel, filter changes, exposure counts, and science time shifts. Check `status` and `unplaced` before using the trial. The output is a proposed schedule; the observing history is updated separately from the telescope's delivered log.
