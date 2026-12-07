# Survey utilities

Use these entry points when a request involves dates, positions, visibility, or data conversion. The Python names below are modules in `wfst_strategy`. The installed command `survey-strategy` and `python -m wfst_strategy` both run the operator CLI.

## Trace a pointing from catalog to observing list

| Question | Entry point and contract |
|---|---|
| Which coordinates belong to this target? | `config.load(path)` returns `(profile, targets)`. It resolves catalog and group paths relative to the profile, joins a grid field to its target, and supplies nominal ICRS `ra_deg,dec_deg`. Identify a target by `(program, target_id)`. [Profile loader](../../../wfst_strategy/config.py) |
| Which night contains this timestamp? | `config.instant(value)` parses an ISO timestamp with a UTC offset or `Z`. `history.observing_night(stamp, zone, boundary)` converts it to the site's IANA time zone and returns the preceding date if the local hour is before the boundary. With a noon boundary, 02:15 on December 3 belongs to December 2. This date drives both cadence and the nightly filenames. [Night assignment](../../../wfst_strategy/history.py) |
| What are tonight's start and end times? | Call `planner.allocation_window(profile, night=evening_date)` with a Python `date`, or omit `night` for tonight. It returns the observing-night date and two UTC datetimes without writing a draft. Use `astimezone(ZoneInfo(profile["timezone"]))` to report each boundary at the site. [Allocation window](../../../wfst_strategy/planner.py) |
| Where will the telescope point? | `dither.commanded_position(target)` takes the nominal ICRS position in degrees and spherical east/north offsets in arcseconds. It returns an Astropy `SkyCoord`. Use its commanded RA/Dec for the nightly plot, exposure CSV, and visibility checks. [Dither](../../../wfst_strategy/dither.py) |
| When is that position observable? | `location.feasible_windows(site, limits, start, end, positions)` takes UTC datetimes and a dictionary of commanded positions keyed by target. It returns a list of UTC intervals per key. Both endpoints of a sampled interval must pass the target-altitude, Sun-altitude, and enabled Moon-separation limits. Samples are at most 60 seconds apart. Site longitude and latitude are in degrees, elevation in meters, and angular limits in degrees. [Visibility](../../../wfst_strategy/location.py) |
| How is Moon separation calculated? | `moon.horizontal_moon(times, frame)` returns the topocentric Moon in the same Astropy `AltAz` frame as the target. The visibility code uses geometric altitude and the built-in ephemeris. A minimum separation of zero disables the lunar check. [Moon](../../../wfst_strategy/moon.py) |
| Where do the CSV columns and filenames come from? | `daily_csv.write_daily_csv(path, draft, profile, targets)` writes the legacy column order, including the UTC Julian date and geometric altitude at each exposure start. `daily_update.daily_paths(root, night)` builds both paths in the profile’s `obs/YYMMDD/` directory. Use `plan` to publish the matched CSV and PNG together. [CSV writer](../../../wfst_strategy/daily_csv.py) · [Pair writer](../../../wfst_strategy/daily_update.py) · [Column definitions](../../../docs/operations.md#draft-a-nightly-schedule) |

For a quick coordinate and night check, run this from the strategy repository root.

```python
from zoneinfo import ZoneInfo
from wfst_strategy import config, dither, history

profile, targets = config.load("examples/wfst/project.json")
target = next(t for t in targets if (t["program"], t["target_id"]) == ("WF", "1850"))
pointing = dither.commanded_position(target)
stamp = config.instant("2026-12-03T02:15:00+08:00")
night = history.observing_night(stamp, ZoneInfo(profile["timezone"]), profile.get("night_boundary_hour", 12))
print(night, pointing.ra.deg, pointing.dec.deg)
```

## WFST science periods

Install the Strategy package with `python -m pip install '.[full]'` and select the operational Data profile. The native WFST engine reads the profile's grid, group histories, recurring-target catalog and science recipe. Both repositories can be installed in arbitrary directories. The selected profile resolves its own input paths.

```sh
profile=/path/to/wfst/project.json
survey-strategy --profile "$profile" plan-night --night 2026-12-03 \
  --wf-bands u r --dh-bands u g r --output-dir /path/to/new/trial
```

Use the local evening date. The telescope's site and solar threshold supply dusk and dawn. Add `--start` or `--end` with an explicit offset for a shorter allocation. Each science period starts from the time and filter left by the preceding period. The engine uses WF coverage by group and band, the DH group and dither history, and the configured recurring EX pointings. M31's odd-day offsets use the selected evening date.

Use `--recipe night.json` for one-night overrides. For example, `{"recurring_programs":["EX.NEP"],"excluded_dh_groups":[48,49]}` enables the NEP recipe and selects which DH groups to skip. Edit the profile's native recipe to change the defaults for subsequent nights. A new group version requires the corresponding native geometry and historical group coverage. Native group IDs run consecutively from zero, with the DH block following the WF groups. For instance, 96 WF groups require matching 96-group memberships, centers, start fields and band histories. Generic surveys use the versioned field catalog, group table and configured revisit window with `plan`.

### Select WF bands and groups from rolling coverage

The operational WFST recipe sets `wf_balance` to `{"window_nights":30,"bands":["u","g","r"],"bands_per_night":2}`. Leave out `--wf-bands` to select filters using both observable revisit demand and accepted WF field-nights (see Revisit-aware automatic WF filters below). Without a configured cadence, selection uses the fewest accepted field-nights. Each distinct (active-grid field, filter, local observing night) contributes one if the normalized ledger contains a qualifying WF exposure. Repeated exposures or dither positions on the same field and night contribute one visit to that filter. For a December 5 plan, the 30-night window runs from November 6 through December 5. Only November 6 through December 4 supplies history at selection time. Equal totals use the configured filter order.

For each observable group, the scheduler estimates how one full visit in the selected filters would change the gap between its most-covered and least-covered filters. Reducing that gap by one full visit gives triple the weight of a visit that leaves the gap unchanged. Groups with fewer accumulated visits also receive more weight. The actual sequence can cover only part of a group or use a single filter. The four-night group repeat score can reduce the monthly group score by up to 20%. The WF cadence also applies to individual field IDs and filters. For the WFST 4–7-night interval, a qualifying WF observation on night D makes that field and filter eligible again on D+4. D+4 through D+7 form the revisit window. The scheduler gives these visits priority within available groups and filters, with added weight on D+7. Later visits are overdue. The scheduler uses the normalized exposure ledger and the telescope’s local observing-night boundary. A rejected or pending exposure leaves the last accepted night intact. Fields with no accepted history can enter the schedule. Within a revisit priority class, a feasible field takes precedence when the current filter would complete its configured band set in the same rolling window. For WFST this is u, g and r, including the filter outside tonight’s requested pair. To break the remaining ties, the spatial preference uses actual WF attempts on the preceding local observing night, including rejected and pending measurements. Previously planned commands alone do not establish that a pointing was visited. Eligible retries of a failed filter retain their priority. A different filter on a previously visited pointing can still be scheduled when it falls due or comparable fresh alternatives run out. Read `night-plan.json` → `wf_cadence` for the cadence bounds, ledger cutoff and grid counts. The delivered interval also depends on visibility, weather, the selected filters and the time available. A requested WF filter list from the CLI, a spec, or a one-night recipe fixes the filters and retains group scoring for the selected filters in the balance pool. With `wf_balance` omitted from the project recipe or explicitly set to `null`, the native scheduler uses the fixed WF filters and its four-night repeat score. The DH recipe is independent.

Read `night-plan.json` → `wf_balance` for the selection, per-group and per-band coverage, dates present in each history, and confirmed complete nights. Its `previous_window` covers the full 30 nights ending yesterday, including the oldest night that expires as the planned night enters. Missing or unconfirmed logs can understate coverage. Use `accepted_field_nights_by_band` for the band-selection totals. The group matrices used to score observable groups can include repeated pointings and failed exposures. For a fixed-filter trial comparison, give both runs the same retained ledger and input settings. Compare distinct complete fields after crediting only ordinary WF commands, and label the completion gain as conditional on those commands passing quality checks. Inspect `wf_balance.projection.all_band_completion` for the starting count, projected total, and IDs of newly completed fields, and `if_all_accepted_field_nights_by_band` in the same projection for the resulting visit counts. The `retained_history` and `if_executed` entries report the separate group-matrix measure, including cumulative field-equivalents by filter and the within-group gaps. The projection counts scheduled WF science commands only. Unique sky area requires individual footprints.

The optional `optional_temp_catalog` key in the native recipe points to a CSV relative to the telescope project. Each row with `enabled=true` enters the candidate pool on local observing nights from `window_start` through `window_end` (inclusive YYYY-MM-DD dates, blank for an open end). Use a grid `field_id` or a coordinate pair in degrees. These candidates use the current WF bands and their catalog exposure times. The native WF pass uses the catalog group, separation and placement rules. For one-off visits missed by that pass, the boundary planner evaluates the actual commanded pointings, filter transitions and observing limits on the revised timeline. For one-off temps with a shared `legacy_group`, each band requires a consecutive visit to every active member. Mixed native before/after hints defer the group to automatic boundary placement. Check the group’s rows in the merged CSV and inspect `boundary_reason` for an omitted group. Cadence sequences with a minute interval keep their native repeat recipe. Inspect `night-plan.json` → `optional_temp` for the actual selection checks and the outcome in each band. For an individual temp, a `covered_by_science` outcome credits a regular WF command at the requested position, exposure time and filter. An omitted optional band can coexist with a complete night. The final `comparison.json` → `trial.temp` lists commanded visits with their origin and final period.

A named temporary request is additional. When it uses the same `target_id` as a catalog `source_name`, its explicit recipe takes precedence for that night. Use `--temp ID` for an active registered request, or `--spec requests.json` for requests with explicit coordinates, filters and exposures. The temp planner evaluates the boundaries before and after WF and DH periods. If an observable request cannot fit, the engine estimates the time needed at the best boundaries, regenerates the science periods with those gaps, and checks the resulting schedule. It adopts the regenerated schedule when it satisfies additional requests while preserving the previously placed requests. Compare its science counts with `science_without_temp_reserve` in the report. The trial's `comparison.json` records placements, unplaced requests and science timing changes.

Omit `--output-dir` to publish a new `obs/YYMMDD/`. Existing nights can be regenerated into a new trial directory. Each bundle contains an ordered `index.csv`, a CSV per observing period, science period maps with temp visits plotted alongside WF or DH, the merged commands and sky map, the effective recipe metadata, and a rotation snapshot. The merged CSV uses corrected DH names and positions. Inspect `night-plan.json` for recurring visits and dithered WF pointings omitted by the shutter altitude limits. Members of an EX group share a band visit. `comparison.json` lists exposures outside the visibility limits. Resolve any flagged exposures in a trial before official publication. Subsequent nights read rotation snapshots from earlier official directories with the matching grid version. Actual observing history comes from the delivered night logs.

### Import an existing period list

The standalone publisher can import a previously completed run. Supply the merged CSV and the exact numbered CSVs used in that run. For example, this command archives two periods and renders a sky map from the merged positions.

```sh
run_dir=/path/to/completed-run
python -m wfst_strategy.publish_periods --profile /path/to/wfst/project.json \
  --night 2026-12-03 --csv "$run_dir/261203_daily_update.csv" \
  --period-csv "$run_dir/obs_seq2layer_261203_update_0.csv" \
               "$run_dir/obs_seq2layer_261203_update_1.csv"
```

With no `--night`, the publisher derives the local observing night from the exposure times and the active profile. If you already have the full-night map rendered from the final CSV, supply it with `--png`. To include native period maps, pass one PNG for each period with `--period-png`. The destination is `obs/261203/` beside the selected profile. The full-night files are `261203_daily_update.csv` and `261203_daily_update.png`, with the numbered period files and their ordered `index.csv` in the same directory. An existing publication with different files requires an explicit `--replace` to publish the revision. Older nights may have only the full-night pair. Keep trial runs under their own run directories until the intended schedule is selected.

## Choose an input tool

| Input or task | Command and result |
|---|---|
| A new telescope, survey recipe, grid, or group count | From the selected data checkout's root, run `python gen/create_project.py --spec requirements.json --dry-run`. For creation, use `--output <new-or-empty-directory>`. The data repository's `gen/README.md` describes the requirements, column mappings, and generated profile. |
| A nightly source file for an existing telescope | With the target profile, run `logs update <file>` on the delivered original or its existing path under the telescope’s `raw/nightly/` directory. WFST accepts `WFST_YYMMDD.xlsx`, `WFST_YYMMDD.csv`, or `WFST_YYMMDD.txt` with its observing-log columns. A different telescope can select its own file pattern, date format and reader. The update archives the source and refreshes the exposure ledger used by `report`, `map`, and `plan`. [Nightly updates and adapter interface](../../../docs/operations.md#update-observing-history) |
| A CSV with the team's own columns or quality flags | Run `python -m wfst_strategy.import_csv --input raw.csv --spec mapping.json --output normalized.csv`. The mapping names the source columns and translates quality flags. Point the profile to the normalized CSV or pass it to `report --exposures`. |
| A standalone conversion of a WFST CSV excerpt with unambiguous names | Run `python -m wfst_strategy.import_wfst` with `--input`, `--profile`, `--id-timezone`, `--min-sources`, and `--output`. Choose the quality cuts and the time zone encoded in the exposure IDs for the input night. For the full WFST archive, use the data repository's `wfst/tools/rebuild_logs.py --output-dir <new-directory>` from `wfst/`. That importer also uses positions to distinguish repeated M31 names and writes per-night audit totals. |
| Legacy WFST grid and group NumPy files | Run `python -m wfst_strategy.import_grid` with `--grid`, `--groups`, `--group-ids`, `--program`, and `--output-dir`. It reads the original positions in radians and writes `catalog.csv` in degrees, `groups.csv`, and `targets.csv`. Use the trusted group archive for this pickle-based import. |

After changing inputs, run `validate`, then compare `report` for a known local night against its source log. Changing from 48 to 96 groups preserves past counts when field IDs and pointing centers stay the same. A change in field geometry requires checking exposure assignments. [Import commands and worked examples](../../../docs/operations.md#import-existing-files)

## Rebuild the WFST map reference

The engine ships the numeric reference file used by profiles with `"daily_plot_reference": "builtin:wfst"`. It contains the equatorial extinction mask and the lookup table for field widths. [Packaged reference](../../../wfst_strategy/assets/wfst_plan_map.npz)

When the original survey geometry or extinction data changes, run the engine's builder with NumPy and Healpy. Pass the telescope data directory containing the archived SFD98 FITS file and `raw/grid/` inputs. For example, from the data repository root, create a candidate under `output/` using the installed engine.

```sh
python -m wfst_strategy.build_plan_map --data-dir wfst --output output/plan_map-review.npz
```

To review the result, set the profile's `daily_plot_reference` to the candidate's absolute path or a path relative to `project.json`. Omitting the setting gives a filter-colored map of commanded centers. [Nightly plotting conventions](plotting.md#how-the-wfst-drawing-code-maps-to-the-skill)


### Revisit-aware automatic WF filters

`programs.WF.cadence_nights` in the telescope profile defines the interval, independently of the monthly window. WFST uses `[4, 7]`; other profiles retain their own intervals. When both cadence and `wf_balance` are configured, the native planner screens active grid centers over the actual allocation (60-second sampling, telescope location, altitude bounds, Sun and Moon). This opportunity screen does not reserve time and does not replace final exposure/dither visibility checks.

For each filter, the latest **accepted** night determines each pointing's age. Rejected and pending attempts do not reset it. A filter with an observable deadline (age equal to the upper bound) or recent overdue pointing (age greater than the upper bound and no more than twice that bound) enters the first selection tier. Within each tier:

- Recent pressure is the sum of `clip((age - minimum + 1) / (maximum - minimum + 1), 0, 1)` for ages up to twice the upper bound, divided by all observable active fields. Older debt and unknown history are reported separately and do not inflate recent pressure.
- Monthly deficit is `(largest retained accepted field-night count - this filter's count) / largest count`, or zero when all counts are zero. It uses the same retained rolling window as before.
- The score is `recent_weight * recent_pressure + (1 - recent_weight) * monthly_deficit`. Optional `wf_balance.recent_weight` defaults to **0.75** and accepts values from zero to one. The deadline tier remains in force regardless of this weight. Equal scores use deadline count, then configured filter order.

The weighted ranking above is preliminary; the complete-schedule guard below makes the final automatic choice. The configured `bands_per_night` still limits automatic choices. Explicit requested filters override selection while retaining the diagnostics. Without a cadence policy, selection remains monthly-only. No fixed filter pair or guaranteed completion is implied.

`wf_balance.recent_revisit` records the full ranking, weights, field denominator, counts, and measured gaps. `mean_observed_gap_nights` uses consecutive distinct accepted nights within the preceding 30 nights and reports its sample count; fields with fewer than two visits have no measured gap. `mean_age_nights` is the age since last success across known fields, not the measured revisit interval.

`wf_balance.revisit_projection` reports all configured filters for both observable centers and all active fields: due visits served, overdue visits served/remaining, unserved last-night deadlines, and next-night overdue counts. The same-filter planned visits receive conditional credit only if all are accepted. Unknown histories are not classified as overdue. Weather, unconfirmed logs, group geometry, other programs and nightly capacity can leave demand unserved. For comparisons, apply the **same** cadence interval and historical ledger to both schedules; do not compare an old 3–4-night overdue total with a new 4–7-night total.


### Balance selected WF filters within one night

`wf_balance.nightly_balance` defaults to `true`. In soft monthly mode, the candidate comparison preserves critical revisit service and served due visits, then prefers a smaller range of distinct ordinary WF field/filter/night visits across the selected filters. Same-pointing paired coverage follows that range, then total WF exposures and monthly range. In hard mode the monthly gate and existing critical-service, pairing and due-service order remain active. Zero-visit selected filters remain in that range. Unselected filters are excluded from the nightly metric and remain included in the monthly diagnostic and any enabled hard constraint. DH, EX and temp do not contribute to the WF metric. For the current one-exposure WF recipe, distinct visits equal exposure counts; repeated exposures in another recipe must still count once per field/filter/night.

When the configured paired filters are both selected, the guard evaluates two complete schedules: the existing retry timing and a timing that reserves one additional exposure-plus-overhead interval for the retry. Each candidate runs science generation, optional-temp recovery and final validation independently. No completed exposure list is trimmed to improve the metric. This bounded search can return the same plan if the alternative loses higher-priority service, performs worse under the active mode ranking, violates an enabled hard monthly constraint, or fails visibility checks. Set `nightly_balance` to `false` to use only the original retry timing and omit the nightly-range preference.

The report at `wf_balance.nightly_balance` gives the chosen nightly counts, their range and a necessary monthly lower bound. In hard mode, if `H_b` denotes retained monthly counts and `C` the allowed final monthly range, then the selected-filter visit range is at least `max(0, max(H_selected) - min(H_selected) - C)`. This follows from the pairwise monthly inequalities. In soft mode this bound is reported as hypothetical and imposes no nightly requirement; the active lower bound is zero. Visibility, cadence, omitted filters and available time can require a larger range. Attaining this bound certifies only the nightly count-range minimum for those fixed inputs, not optimal coverage or routing. Report any loss of paired fields, revisit service, total visits or optional temp when comparing trials.

### Retry paired visits after monthly counts change

When both configured paired filters are selected, the final WF pass checks whether eligible partners in the period's earlier-filter groups can use the remaining time. The estimate includes the 300-second native filter change, group setup, exposure duration and 17-second native exposure overhead. If enough partners satisfy the active selection rules, the final pass stops and leaves time for one retry of the earlier filter. The retry also runs when the ordinary passes leave usable time without early stopping.

The retry considers only fields already scheduled in the other paired filter that night. It excludes completed field/filter visits and fields in cooldown. Within those candidates, the existing revisit priorities remain in force. Before retrying, the planner rebuilds provisional credits from visits retained by the commanded-position checks. Every retry exposure passes the altitude, Moon-separation and region checks. Hard mode additionally applies the monthly visit check. Soft mode permits retry only while that filter has fewer ordinary WF visits than its paired filter; the retry stops at equality. The complete exposure must fit the period's remaining interval. Final publication checks always apply. The complete-schedule monthly constraint applies in hard mode.

The retry emits ordinary WF science only. It does not replay EX recipes, optional temp groups, or cadence temp sequences. Optional temp placement and recovery continue on the resulting timeline. The time estimate is heuristic: visibility or later command rejection can leave unused time. Compare same-night paired fields, per-band visits, deadline/overdue omissions, monthly counts and every temp outcome using the same ledger and input settings. Trial output remains separate from official lists.

### Monthly balance modes

Set `wf_balance.monthly_constraint_mode` to `soft` or `hard`. The WFST operational recipe now explicitly selects `soft`. When neither the mode nor a legacy guard flag is supplied, the default is `soft`. An explicit mode takes precedence. For compatibility, legacy `monthly_gap_guard: true` selects hard mode and `false` selects soft mode. Invalid modes are rejected.

**Soft mode.** Generate and validate complete candidates, including optional-temp recovery. Preserve the existing critical revisit metric (deadline plus recent-overdue service), then served due visits. Next prefer the smaller nightly selected-filter count range, more same-pointing paired fields, more ordinary WF exposures and finally the smaller projected monthly range. The monthly range has no per-exposure veto and no final rejection threshold. Existing monthly group scores remain secondary preferences in candidate construction. Higher-level visibility, timing, cooldown and required-request checks remain active.

**Hard mode.** Preserve the prior behavior: each visit must not enlarge the current monthly range beyond the greater of the current range and final cap, and the completed candidate must meet the cap. Among passing candidates, rank critical revisit service, paired fields, due visits, nightly range, exposure count and monthly range. If no valid candidate meets the cap, a trial reports a partial result and automatic publication is blocked.

Both modes compute retained and previous complete 30-night counts, projected counts and their ranges. The historical reference cap is the smaller of the retained-history range and previous complete-window range. `balance-guard.json` and `wf_balance.monthly_gap_guard` identify the selected mode and candidate ranking. Each candidate's `monthly_range.enforced` identifies whether the reference cap is binding. Its `passed` field reports the numeric comparison with that reference, so it can be false for a valid soft-mode schedule. The enclosing candidate `feasible` and review `passed` report validity under the selected policy. `excess_over_reference` quantifies the diagnostic excess.

Explicit operator filters remain fixed. Automatic mode compares configured filter sets without adding an extra filter. Monthly counts use distinct accepted ordinary WF field/filter/night visits; DH, EX and temp do not contribute. Future projections assume successful execution. Old observations leave the rolling window by date; their correctness is not inferred from their age. Revisit histories continue to use accepted logs and may need separate correction if those records are inaccurate.

The service metrics remain priorities, and some deadlines can remain unserved. Report per-filter omissions, including the omitted WF filter, alongside nightly balance. Changing monthly policy does not establish a universal cadence guarantee. Existing official directories are never replaced by a trial.

### Same-night paired coverage

Set `wf_balance.same_night_pair_bands` to two distinct filters from the balance pool, or `[]` to disable. WFST configures `["u", "g"]`. The pairing policy activates only when both filters are selected. The two-pass time reservation and relaxation of single-band-only group passes apply when the selected WF pass consists of exactly that pair; other filter combinations retain their existing pass behavior.

Cadence remains the first pointing-level priority. Within the same cadence class, first close a pair whose partner survived the current night's command checks, then seed pairs whose other filter is eligible and urgent. Rolling three-color completion and the spatial tie-break follow. Earlier accepted history does not count as the other half of a same-night pair. A partner in cooldown gives no pairing bonus, and the requested visit itself must still pass its cadence checks and any enabled hard monthly-budget checks.

Reserve an equal share of remaining pass time for each remaining filter, after allowing for filter changes. This prevents the first filter from consuming the entire period. In paired mode, groups otherwise restricted to a single filter may receive both passes, subject to time and visibility. Command visibility and actual end times remain authoritative; pairing is a preference, not a requirement to execute an infeasible partner.

Read `wf_cadence.same_night_pairing` for active rules and `wf_balance.projection.same_night_pairing` for shared field IDs, unique-field union and paired-field fraction. This projection counts ordinary WF commands only, excluding DH, EX and temp. Complete candidate ranking follows the selected monthly mode described above. In soft mode, pairing follows preserved revisit service and the nightly count-range preference; monthly range is the final tie-break. It is a scheduling heuristic, not a proof of globally maximal shared area.

For an area audit, intersect and de-duplicate the two unions of commanded footprints across the full night. With the WFST Summary rectangular model, use the numeric width lookup and field height, split RA wrapping, and integrate spherical cell areas. State that detector gaps are not modeled. Dithers and adjacent-field overlaps mean that shared field IDs and common square degrees are different metrics. Compare the same footprint model, sample and ledger cutoff across trial and official schedules.
