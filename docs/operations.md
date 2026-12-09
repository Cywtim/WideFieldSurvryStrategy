# Survey setup and observing operations

Run the commands below from the repository root after installing all dependencies and activating the virtual environment. [Installation instructions](../README.md)

## Select the Data project and output layout

Install Strategy in the active Python environment and pass the chosen Data `project.json` with `--profile`. Its location defines the telescope root. Relative profile paths resolve from that root; relative CLI output paths resolve from the working directory. The repositories can have independent names and locations.

Use `raw/nightly/` for delivered originals and `logs/` for imported observations. Official plans use `obs/YYMMDD/`, with the merged CSV/PNG, numbered period files, `index.csv` and `rotation.json` together. Trial plans use `trials/<run>/` or an explicitly selected external location. New trial output inside `obs/` is rejected. The former `obs/trials/` directories have been consolidated in Data; their original bytes were retained. Only earlier dated official rotation snapshots participate in subsequent planning.

Data's `archive/legacy-obs/` holds superseded output, and `trials/archive/temp-editor/` holds the old dated editor export. Neither is an operational input. `survey-editor.html` beside the profile is the current editor entry. Keep configured `logs/legacy/` and `raw/grid/archived-dw2/` inputs: their historical names do not imply that the selected profile has stopped using them.

## Check the counts and sky map

```sh
python -m wfst_strategy --profile examples/wfst/project.json report --as-of 2026-12-01 --output output/wfst-counts.json
python -m wfst_strategy.plot_sky_map --input output/wfst-counts.json --band r --output output/wfst-r.png
```

The WFST example contains three WF fields, one DH field, one NEP pointing, and one M31 pointing. The nominal WF coordinates and group assignments come from `grid_dict.npy` and `set_2layer_DW_4.npy`. The coordinates of DH 3045 come from `DHugr_pointing_new.txt`. The example uses one M31 reference position from the notebook. Where pointings share a display name, identify the individual pointing before assigning exposures to it.

The log excerpt preserves the observing and quality fields from 13 rows of `WFST_261201.csv`. Under the example thresholds, five of the eight science exposures pass and three fail. The other five rows are focus exposures. WF 1850 has one known accepted r-band exposure and zero known accepted u-band exposures. Counts from this excerpt are lower bounds. The site constraints, overheads, DH exposure recipe, priorities, and observing windows in this profile are intended for replaying the example. [WFST profile](../examples/wfst/project.json) · [Log excerpt](../examples/wfst/night_excerpt.csv)

The independent example uses a different site, time zone, and camera. It observes two targets specified by coordinates in the i band on a seven-night cadence. The example directory includes all the inputs for these commands. [Independent survey profile](../examples/independent/project.json)

```sh
python -m wfst_strategy --profile examples/independent/project.json report --as-of 2026-12-01
python -m wfst_strategy --profile examples/independent/project.json plan --start 2026-12-09T02:00:00Z --end 2026-12-09T03:00:00Z
```

The duplicate exposure for A counts once. B's rejected exposure contributes zero qualifying visits. A is due again on the local observing night of December 8. The draft contains one 40-second i-band exposure of A. B is outside the site's visibility limits.

## Configure your survey

1. Copy an example directory. Set `project`, `revision`, `facility`, `instrument_id`, the IANA time zone, and the local hour that defines the observing-night boundary. Relative paths resolve from the directory containing the profile JSON. To coordinate several programs on one telescope, put them in the same profile and plan them within the same time allocation. Each profile produces an independent draft.
2. Under `programs`, define each program's name, filters, and exposure recipe. With `visit_rule=any`, an accepted science exposure in any specified band qualifies as a visit. With `sequence`, each band needs at least `exposures_per_band` accepted exposures on the same observing night, each at least `exposure_seconds` long. Set `cadence_nights=[earliest,latest]` to the revisit window in nights and optionally set `freshness_nights`. Use JSON `null` for the cadence of a one-time request or to disable the freshness requirement. When two programs can start at the same time, the larger `priority` takes precedence. Set `kind="temp"` for a program that handles temporary requests.
3. In `targets.csv`, identify each target uniquely by `program,target_id`. Supply either `ra_deg,dec_deg` in ICRS degrees or a `field_id` from a named grid. Each program can have a default `grid`, and a target row can select a different grid. Optional columns include `active` (set to `false` to pause scheduling or `true` to enable it), `window_start,window_end,dither_east_arcsec,dither_north_arcsec,log_name`. Version the grid catalog and the group assignments separately. The scheduler works by pointing. Group IDs are labels, so grids can be ungrouped or use 48, 96, or another number of groups. You can reuse the exposure history when regrouping the same pointings. When changing the pointings themselves, keep the old catalog, assign a new grid version, and use an exposure snapshot with verified field assignments. The report counts field centers. Recalculating sky area across grids requires actual exposure footprints.
4. The normalized exposure CSV requires `exposure_id,observed_at,program,target_id,band,seconds,quality`. Timestamps must include a UTC offset. Valid quality values are `accepted`, `rejected`, and `pending`. Include `project,grid,grid_version` when available. The importer reports any conflict between these values and the profile. Each input file covers one facility, camera, and project. For multiple nights, provide a CSV covering the required history with a single header row. The software deduplicates exposures by ID and reports line numbers for conflicting records. List only local observing nights with confirmed complete logs in `complete_nights`. This may include a night confirmed to have had zero exposures. Missing history or pending quality decisions make the reported counts lower bounds.
5. Set `exposures`, `targets`, and any grid paths in your profile. Run `validate`, then run `report` for a night with known results. Outputs record the profile and grid revisions, the exposure source, and request revisions. Retain the matching profile, logs, and request snapshot to reproduce past results.

### Update observing history

Each telescope keeps its original night files under `raw/nightly/` beside its `project.json`. For a new delivery, pass the original file to `logs update` from wherever it arrived and the importer archives it. If the file is already in `raw/nightly/`, pass that exact path. The CLI processes a selected file when invoked. Run this example from any directory with Strategy installed.

```sh
telescope=/path/to/wfst
profile="$telescope/project.json"
python -m wfst_strategy --profile "$profile" logs update "$telescope/raw/nightly/WFST_261202.xlsx"
python -m wfst_strategy --profile "$profile" report --since 2026-12-02 --as-of 2026-12-02
```

The full WFST profile accepts `WFST_261202.xlsx`, `WFST_261202.csv`, or `WFST_261202.txt` for the local observing night of December 2. Supply one of these files in its original format. The adapter checks the local observing night against exposure times, including observations taken after midnight. Inspect the matched, accepted, rejected, pending and skipped counts. Repeating the import counts each exposure once. For an authorized correction, pass the replacement from its delivery location with `--replace` so the importer can compare it with the archived original. Use the same flag when deliberately switching the selected format for that night.

For WFST, check the returned `night` and `status` (`updated` or `unchanged`) and that night's row in `logs/nightly_import.csv`. The refreshed `logs/exposures.csv` contains matched science exposures and their quality decisions. The next night's WF revisit and 30-night filter balance use accepted visits. The wider `logs/observations.csv` includes coordinate-bearing records such as focus exposures and unmatched targets. The per-band group tables in `logs/groups/<group_version>/sci_summary_<band>.csv` summarize group coverage before quality cuts. Use the updated profile for the next report or schedule. If a night log is still outstanding, state which history is available when describing the plan.

#### Configure an observatory's log reader

Set the following keys in the telescope's `project.json`. The full WFST data profile uses these settings.

```json
{
  "nightly_log_adapter": "tools/rebuild_logs.py",
  "nightly_log_filename_pattern": "^WFST_(?P<night>[0-9]{6})\\.(?:xlsx|csv|txt)$",
  "nightly_log_date_format": "%y%m%d"
}
```

The engine applies a case-insensitive Python `re.fullmatch` to the filename, including its extension. The named group `night` captures the local observing date. The engine parses this group with Python `strptime` using `nightly_log_date_format` (default `%y%m%d`) and checks it against the night returned by the adapter. A profile with both filename settings omitted can derive its night entirely from the adapter. For example, a team receiving `ChileCam_2026-12-02.txt` could use `"nightly_log_filename_pattern": "ChileCam_(?P<night>[0-9]{4}-[0-9]{2}-[0-9]{2})[.]txt"` and `"nightly_log_date_format": "%Y-%m-%d"`. Supply a reader for that camera's columns, time zone, observing-night boundary, target associations, and quality rules.

The `nightly_log_adapter` path selects a trusted Python script relative to the profile directory. The engine invokes it with `--nightly-input <file> --output-dir <new-directory>`, preserves the incoming filename, and runs it from the profile directory. `SURVEY_STRATEGY_PROFILE` gives the path to the selected profile.

1. Read the supplied night and the history needed to produce the complete replacement ledger. Write `exposures.csv`, `nightly_import.csv` (per-night audit) and `import_summary.json` to the supplied output directory. Use the exposure schema described above. Include one row per observing night in the audit, with an ISO date in the `night` column. The summary must be a JSON object.
2. Print a JSON object to standard output containing the ISO `night` and a project-relative `archive_path` under `raw/nightly/` with the incoming filename. When the observing night already has a selected file, return its project-relative `previous_archive_path` so switching sources requires `--replace`. Return `nightly_result` for the night's statistics and `product_counts` for optional products when available.
3. To publish additional telescope-specific products, return a `products` mapping from staged filenames to project-relative destinations under `logs/`. The engine validates the candidate exposures, archives the original source and publishes the outputs for `report`, `map`, and `plan`. The full WFST data checkout's `wfst/tools/rebuild_logs.py` implements this interface. [Shared nightly import module](../wfst_strategy/nightly_update.py)

### Import existing files

The WFST log adapter recognizes `WF<number>sci` and numeric dither suffixes. For DH and EX targets, supply an exact `log_name`. Unmatched names contribute to the skipped count. The example below interprets timestamps in exposure IDs using Asia/Shanghai and applies the source-count threshold from the notebook's plotting code. For operational use, the observing team should choose the time convention and quality threshold.

```sh
mkdir -p output
python -m wfst_strategy.import_wfst --input examples/wfst/night_excerpt.csv --targets examples/wfst/targets.csv --profile examples/wfst/project.json --id-timezone Asia/Shanghai --min-sources 700 --output output/accepted-and-rejected.csv
python -m wfst_strategy --profile examples/wfst/project.json report --exposures output/accepted-and-rejected.csv --as-of 2026-12-01
```

For CSV files with other column names or quality flags, run `python -m wfst_strategy.import_csv --input raw.csv --spec mapping.json --output normalized.csv`. This mapping reads the timestamp from the `Start` column and treats `OK` as an accepted exposure.

```json
{
  "columns": {"exposure_id":"Frame","observed_at":"Start","program":"Survey","target_id":"Field","band":"Filter","seconds":"Exposure","quality":"Flag"},
  "quality": {"OK":"accepted","BAD":"rejected","?":"pending"},
  "timezone": "America/Santiago"
}
```

The legacy WFST NumPy grid can be exported to three CSV files. With the engine installed, run this example from the telescope directory containing the archived WFST profile and its `raw/grid/` inputs. It reads a pickled group dictionary, so use a trusted local file. Point the new profile's `catalog`, `groups`, and `targets` paths to their respective exports and record the grid and group versions. Groups 0–47 of DW_4 contain 1,323 distinct WF fields.

```sh
python -m wfst_strategy.import_grid --grid raw/grid/grid_dict.npy --groups raw/grid/set_2layer_DW_4.npy --group-ids 0-47 --program WF --output-dir output/dw4
```

## Temporary requests

```sh
python -m wfst_strategy --profile examples/wfst/project.json temp add --program temp --id T12 --from-target WF 1850 --start 2026-12-04T20:00+08:00 --end 2026-12-04T23:00+08:00 --bands r --seconds 60 --count 2
python -m wfst_strategy --profile examples/wfst/project.json temp edit --program temp --id T12 --bands r g
python -m wfst_strategy --profile examples/wfst/project.json temp list
python -m wfst_strategy --profile examples/wfst/project.json temp cancel --program temp --id T12
```

To supply independent coordinates, use `--ra 15.2 --dec 25` in place of `--from-target`. By default, requests are stored in `state/requests.sqlite3` relative to the profile directory. Set `request_store` to choose another database path. A change creates a new revision. Resubmitting the same change retains the existing revision. Supply the full band list when editing it. The `--count` value applies to each listed band, and this version uses the same exposure count and duration for every band in a sequence. Frequency reports count actual exposures. Sequence completion uses the recipe loaded for the current run. The scheduler skips expired windows. You can still look up a canceled request and its associated exposures.

## Generate operational WFST periods

Use the full Data profile with `plan-night` to generate WF, DH and recurring EX periods from dated history and the native grid. Independent temp requests use the same command. The profile determines the paths to science inputs, history and publications. [Native recipe, flags and output files](../skills/survey-strategy/references/utilities.md#wfst-science-periods)

## Draft a nightly schedule

The selected telescope’s `project.json` supplies its fixed `site.latitude_deg`, `site.longitude_deg`, and `site.elevation_m`. With no site coordinates, the planner uses Lenghu (38.60638° N, 93.8972° E, 4163 m). Supply all three values together when specifying a site. Solar times, target visibility, Moon separation, and exposure altitudes in the CSV use the same location. The draft JSON records the coordinates in `site` and their source in `site_source`. The profile’s `timezone` sets the local dates and time labels.

For a full night, give `--night` the date of the evening at the observing site. With no date or times, `plan` uses the site's current calendar date, so a request before noon selects the upcoming evening.

```sh
python -m wfst_strategy --profile examples/wfst/project.json plan --night 2026-12-02 --output output/wfst-draft.json
```

The planner selects the longest continuous interval with the Sun below `night_sun_altitude_deg`, an optional top-level profile setting. The search covers one observing night between successive local `night_boundary_hour` boundaries (noon for WFST). In continuous darkness it uses that entire interval. If the Sun stays above the threshold, it reports that there is no solar window. The default of −19° comes from the full-night WFST notebook’s `night_window(..., alt=-19.0)` call.

At Lenghu on December 2, 2026, it gives approximately 20:02:56 that evening to 07:05:03 on December 3 (UTC+08:00). To reproduce the notebook's special 02:15 start, add `--start 2026-12-03T02:15:00+08:00` to the command above. The end still comes from morning twilight. With only `--end`, the start still comes from evening twilight. The profile's visibility limits still apply to every exposure.

For a fixed allocation, pass both timestamps with UTC offsets. The planner uses the supplied interval directly. If you omit `--night`, the supplied timestamp identifies the observing night, treating the end as exclusive. If you include `--night`, the allocation must belong to that night.

```sh
python -m wfst_strategy --profile examples/wfst/project.json plan --start 2026-12-04T20:00:00+08:00 --end 2026-12-05T02:00:00+08:00 --available-bands g r --output output/wfst-draft.json
```

The CSV and PNG are saved automatically in `obs/YYMMDD/` beside the active `project.json`. The example above writes `examples/wfst/obs/261204/261204_daily_update.csv` and `examples/wfst/obs/261204/261204_daily_update.png`. Both use the same local observing-night date, computed from the profile time zone and `night_boundary_hour`, including when an allocation continues past midnight. A rerun updates an existing generic draft for that night. If the directory already contains native period CSVs, the command stops to preserve the published period sequence. The command also writes the detailed JSON draft to `--output`, or prints it when that option is omitted.

For WFST, `plan-night` schedules successive periods and publishes the numbered files with the merged observing commands. [WFST period workflow](../skills/survey-strategy/references/utilities.md#wfst-science-periods)

To redraw the saved draft with the same profile, run the renderer directly.

```sh
python -m wfst_strategy.plot_daily_plan --profile examples/wfst/project.json --input output/wfst-draft.json --output output/wfst-preview.png
```

The CSV uses the WFST header `,Unnamed: 0,0,1,2,3,4,5,6`. The first two columns are row indices retained for existing readers. Each row describes one exposure in execution order.

| Column | Quantity |
|---|---|
| `0` | Target name |
| `1` | Scheduled exposure start, UTC Julian date |
| `2` | Commanded right ascension in hours, minutes, and seconds |
| `3` | Commanded declination in signed degrees, arcminutes, and arcseconds |
| `4` | Filter |
| `5` | Exposure time in seconds |
| `6` | Geometric altitude at exposure start, in degrees |

The PNG covers the full allocation and labels the time interval in UTC and local time. Both WFST profiles select the map bundled with the engine by setting `daily_plot_reference` to `"builtin:wfst"`. To use a different numeric map reference, set the same key to its absolute path or a path relative to `project.json`. Its map follows the `WFST_survey_twobands.py` calls to `WfstUtils.plot_groups_radec` and `WfstUtils.add_ecliptic`. Each exposure adds a translucent white rectangle with a red edge, extending from the commanded position toward increasing RA and Dec. The height is 2.6 degrees and the width follows `WfstUtils.find_ra_width` for the original grid. Repeated exposures accumulate in the plot. A gray extinction mask derived from the SFD map and a dotted yellow ecliptic provide orientation. These rectangles approximate the fields.

Profiles that omit `daily_plot_reference` plot the commanded centers by filter. In both displays, the positions include the same dither offsets as the CSV. An empty draft produces a header-only CSV and a sky map labeled as empty. These files are for review. Actual observations enter `logs/exposures.csv` through log ingestion.

The planner schedules one continuous interval using history through **the end of the previous local observing night**. It uses Astropy to sample the Sun's altitude, target altitude, and angular separation from the Moon every 60 seconds. It applies spherical dither offsets before checking visibility and includes fixed overheads for slewing, readout, and filter changes.

Use `--available-bands g r` to specify the filters available during the interval. When a WF pointing is due, the planner can schedule the bands needed to meet its recent-coverage requirements in the same night. The draft lists exposures in order, with pointings, reasons for deferrals, and a summary of log completeness. Offline calculations use local IERS data. Astropy warns of reduced coordinate accuracy when those data are out of date.

Review the draft before use. Season-long optimization, replanning during the night, crediting one exposure to multiple science programs, and export to telescope control systems are outside the current release.
