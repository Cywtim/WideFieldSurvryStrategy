# Survey setup and observing operations

Run the commands below from the repository root after installing all dependencies and activating the virtual environment. [Installation instructions](../README.md)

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

## Draft a nightly schedule

```sh
python -m wfst_strategy --profile examples/wfst/project.json plan --start 2026-12-04T20:00:00+08:00 --end 2026-12-05T02:00:00+08:00 --available-bands g r --output output/wfst-draft.json
```

The CSV and PNG are saved automatically in `obs/` beside the active `project.json`. The example above writes `examples/wfst/obs/261204_daily_update.csv` and `examples/wfst/obs/261204_daily_update.png`. Both use the same local observing-night date, computed from the profile time zone and `night_boundary_hour`, including when an allocation continues past midnight. A new run for that night replaces both files with the latest draft for the requested interval. The command also writes the detailed JSON draft to `--output`, or prints it when that option is omitted.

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
