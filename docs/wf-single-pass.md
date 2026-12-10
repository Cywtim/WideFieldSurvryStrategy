# Single-band WF recovery near the altitude ceiling

A wide-field pointing can go several nights without an accepted exposure in any survey filter while its group continues to appear in plans. The WFST high-altitude lookahead already considers groups whose centers start above the altitude ceiling and return to the observing window. The recovery review measures which members of a nominated group would benefit from one pass in one available filter.

## Run a review

The command reads the active WF grid, the normalized exposure ledger and the supplied observing window. The optional baseline is an indexed schedule for the same night. This example uses the g block after midnight on the December 10 observing night.

```sh
python -m wfst_strategy --profile "$data/wfst/project.json" review-single-pass \
  --night 2026-12-10 --group 31 --bands g \
  --start 2026-12-11T05:15:00+08:00 --end 2026-12-11T05:30:00+08:00 \
  --baseline "$data/wfst/obs/261210"
```

Each proposed pass uses one filter. Supply several available filters to compare alternatives. Use `--max-fields` to compare passes under an externally determined field-count budget. The JSON goes to standard output.

- Membership follows the active project group map. The existing nominal-center visibility calculation checks altitude, Sun and Moon during the window. Different fields can be visible at different times within it.
- The gap is the difference in local observing-night dates since the latest accepted exposure in **any** configured WF survey filter. Candidates must exceed the WF maximum revisit interval. A field exactly on its deadline stays with ordinary cadence scheduling. Fields with no accepted history are reported separately.
- For alternatives of limited size, the oldest measured gaps take priority. For equal sky gaps, the filter with the oldest or missing accepted history for the field takes priority. Equal alternatives follow the supplied filter order. A baseline WF visit in any filter suppresses a duplicate proposal for that field on this night. Only a later accepted log changes its measured gap.
- `window_occupancy` counts all baseline exposures whose shutter intervals intersect the window, including exposures that opened before it. It helps identify existing science at stake. The review supplies candidates. A feasible command sequence requires an actual time budget, current instrument state, dithered coordinates and per-shutter checks.

For the December 10 replay in the example, all 32 group members pass the center visibility screen. Twenty-five have a measured gap above seven nights. The baseline already schedules ten of those, leaving fifteen candidates. Eleven of the fifteen lie at RA 6h30m–7h30m and Dec +30° to +40°. All fifteen have an eleven-night measured gap. Twenty scheduled g shutters intersect the example window.

## Integration with the period scheduler

The existing lookahead calls `deferred_pass_fits` for the original single-band time estimate. It uses the group's sampled available minutes and opening delay. The independent `rank_passes` function consumes a frozen `PointingCadence`, eligible field IDs by filter and any provisional visits. It assigns no observing time. The new ranking is available through `review-single-pass`.

For a trial that integrates the ranking into `plan-night`:

1. At `_lookahead_candidates_impl`, nominate groups that cross back under the group altitude ceiling. Evaluate each group's visible members with the same history cutoff and filter set as the normal candidate. Compare a partial pass using a contiguous window and the time left after slew, setup, filter change, exposure and readout. The current total-visible-minutes estimate can combine separated intervals.
2. At sequence generation, pass the selected field IDs and one filter through the existing native ordering and command checks. Scope this exception to the chosen recovery group, including on paired u/g nights. Reuse the configured nightly group quota. If a provisional command is dropped, release its field for reconsideration. Ordinary u/g pairing and all other groups keep their existing rules.
3. Evaluate baseline and recovery as complete alternatives in the monthly candidate comparison. Account for displaced fields and filters as well as recovered ones. Compare served deadline and recent-overdue visits, the number of distinct fields beyond the all-band gap limit, the longest remaining measured gaps, filter changes, paired coverage and optional targets. Apply the configured hard or soft monthly policy to both candidates. Rotation snapshots can break ties between comparable groups. Exposure credit still comes from the subsequent accepted log.

The review and the operational planner share the group time check and the interpretation of ordinary WF commands. Automatic recovery, its priority relative to existing deadlines, and any change to an official schedule need a separate full-night trial.
