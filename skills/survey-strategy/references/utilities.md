# Survey utilities

Use these entry points when a request involves dates, positions, visibility, or data conversion. The Python names below are modules in `wfst_strategy`. The installed command `survey-strategy` and `python -m wfst_strategy` both run the operator CLI.

## Trace a pointing from catalog to observing list

| Question | Entry point and contract |
|---|---|
| Which coordinates belong to this target? | `config.load(path)` returns `(profile, targets)`. It resolves catalog and group paths relative to the profile, joins a grid field to its target, and supplies nominal ICRS `ra_deg,dec_deg`. Identify a target by `(program, target_id)`. [Profile loader](../../../wfst_strategy/config.py) |
| Which night contains this timestamp? | `config.instant(value)` parses an ISO timestamp with a UTC offset or `Z`. `history.observing_night(stamp, zone, boundary)` converts it to the site's IANA time zone and returns the preceding date if the local hour is before the boundary. With a noon boundary, 02:15 on December 3 belongs to December 2. This date drives both cadence and the nightly filenames. [Night assignment](../../../wfst_strategy/history.py) |
| Where will the telescope point? | `dither.commanded_position(target)` takes the nominal ICRS position in degrees and spherical east/north offsets in arcseconds. It returns an Astropy `SkyCoord`. Use its commanded RA/Dec for the nightly plot, exposure CSV, and visibility checks. [Dither](../../../wfst_strategy/dither.py) |
| When is that position observable? | `location.feasible_windows(site, limits, start, end, positions)` takes UTC datetimes and a dictionary of commanded positions keyed by target. It returns a list of UTC intervals per key. Both endpoints of a sampled interval must pass the target-altitude, Sun-altitude, and enabled Moon-separation limits. Samples are at most 60 seconds apart. Site longitude and latitude are in degrees, elevation in meters, and angular limits in degrees. [Visibility](../../../wfst_strategy/location.py) |
| How is Moon separation calculated? | `moon.horizontal_moon(times, frame)` returns the topocentric Moon in the same Astropy `AltAz` frame as the target. The visibility code uses geometric altitude and the built-in ephemeris. A minimum separation of zero disables the lunar check. [Moon](../../../wfst_strategy/moon.py) |
| Where do the CSV columns and filenames come from? | `daily_csv.write_daily_csv(path, draft, profile, targets)` writes the legacy column order, including the UTC Julian date and geometric altitude at each exposure start. `daily_update.daily_paths(root, night)` builds both paths. Use `plan` to publish the matched CSV and PNG together. [CSV writer](../../../wfst_strategy/daily_csv.py) · [Pair writer](../../../wfst_strategy/daily_update.py) · [Column definitions](../../../docs/operations.md#draft-a-nightly-schedule) |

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

## Choose an input tool

| Input or task | Command and result |
|---|---|
| A new telescope, survey recipe, grid, or group count | From the selected data checkout's root, run `python gen/create_project.py --spec requirements.json --dry-run`. For creation, use `--output <new-or-empty-directory>`. The data repository's `gen/README.md` describes the requirements, column mappings, and generated profile. |
| A CSV with the team's own columns or quality flags | Run `python -m wfst_strategy.import_csv --input raw.csv --spec mapping.json --output normalized.csv`. The mapping names the source columns and translates quality flags. Point the profile to the normalized CSV or pass it to `report --exposures`. |
| A WFST nightly CSV with unambiguous names | Run `python -m wfst_strategy.import_wfst` with `--input`, `--profile`, `--id-timezone`, `--min-sources`, and `--output`. Choose the quality cuts and the time zone encoded in the exposure IDs for the input night. For the full WFST archive, use the data repository's `wfst/tools/rebuild_logs.py --output-dir <new-directory>` from `wfst/`. That importer also uses positions to distinguish repeated M31 names and writes per-night audit totals. |
| Legacy WFST grid and group NumPy files | Run `python -m wfst_strategy.import_grid` with `--grid`, `--groups`, `--group-ids`, `--program`, and `--output-dir`. It reads the original positions in radians and writes `catalog.csv` in degrees, `groups.csv`, and `targets.csv`. Use the trusted group archive for this pickle-based import. |

After changing inputs, run `validate`, then compare `report` for a known local night against its source log. Changing from 48 to 96 groups preserves past counts when field IDs and pointing centers stay the same. A change in field geometry requires checking exposure assignments. [Import commands and worked examples](../../../docs/operations.md#import-existing-files)

## Rebuild the WFST map reference

The engine ships the numeric reference file used by profiles with `"daily_plot_reference": "builtin:wfst"`. It contains the equatorial extinction mask and the lookup table for field widths. [Packaged reference](../../../wfst_strategy/assets/wfst_plan_map.npz)

When the original survey geometry or extinction data changes, run the engine's builder with NumPy and Healpy. Pass the telescope data directory containing the archived SFD98 FITS file and `raw/grid/` inputs. For example, from the data repository root, create a candidate under `output/` using the installed engine.

```sh
python -m wfst_strategy.build_plan_map --data-dir wfst --output output/plan_map-review.npz
```

To review the result, set the profile's `daily_plot_reference` to the candidate's absolute path or a path relative to `project.json`. Omitting the setting gives a filter-colored map of commanded centers. [Nightly plotting conventions](plotting.md#how-the-wfst-drawing-code-maps-to-the-skill)
