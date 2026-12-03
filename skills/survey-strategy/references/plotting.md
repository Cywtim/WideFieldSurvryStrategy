# Plotting observed and planned pointings

Choose the data source from the question. “Where did we observe in r last week?” uses the exposure history. “Where will we point tonight?” uses the scheduled exposures. The workflow for redrawing an existing result depends on whether the saved JSON contains report `rows` or draft `exposures`.

## Observed nights by target

From the strategy repository root, this example draws the observed nights in r for the bundled WFST log excerpt. Both dates are inclusive local observing nights. The first command makes the map from the profile and its normalized exposure log. The second and third show how to save the counts and reproduce the same map later.

```sh
profile=examples/wfst/project.json
python -m wfst_strategy --profile "$profile" map --since 2026-11-25 --as-of 2026-12-01 --band r --output output/observed-r.png
python -m wfst_strategy --profile "$profile" report --since 2026-11-25 --as-of 2026-12-01 --output output/counts.json
python -m wfst_strategy.plot_sky_map --input output/counts.json --band r --output output/observed-r.pdf
```

Each panel shows one program at its catalog centers. Color gives the number of distinct local nights with an accepted exposure. Without `--band`, a night with both g and r counts once for that target. An open circle marks a confirmed zero. A cross marks a lower bound, including a zero with incomplete records. Visit completion and per-band exposure counts are separate fields in the report. The renderer accepts PNG, PDF, or SVG. [Frequency map implementation](../../../wfst_strategy/plot_sky_map.py)

## Nightly plan

A new `plan` uses the requested allocation and active profile. It writes `obs/YYMMDD/YYMMDD_daily_update.csv` and `obs/YYMMDD/YYMMDD_daily_update.png` beside that profile. Use `--output output/draft.json` to retain the detailed draft. The map and CSV use the same commanded coordinates, including dither. The date follows the local observing-night boundary. A rerun updates an existing generic draft for that night. For a WFST period schedule generated with `plan-night`, use the sky map rendered from the final commanded coordinates. [WFST period workflow](utilities.md#wfst-science-periods)

| Active profile | What the nightly PNG shows |
|---|---|
| Both `examples/wfst/project.json` in the engine and `wfst/project.json` in the data repository | `"daily_plot_reference": "builtin:wfst"` selects the packaged WFST field map. Each exposure adds a translucent, red-edged rectangle over the gray SFD98 extinction mask. Repeats strengthen the outline. The dotted yellow curve is the J2000 ecliptic. |
| A profile with a custom NPZ path in `daily_plot_reference` | Uses that file's field widths, height, and extinction mask. Relative paths resolve from the profile directory. |
| A profile that omits `daily_plot_reference`, such as `examples/independent/project.json` | Markers show commanded centers by filter. The legend counts exposures per filter. A center used in several bands shows their colors together. |

Both modes use an east-left Mollweide projection centered at 18 h RA and label the allocation in UTC and local time. WFST's rectangles approximate field extents. Measuring observed area requires exposure footprints.

**To redraw a saved draft**, pass its matching profile, revision, and JSON to the nightly renderer. For the bundled WFST example, the following command writes a separate preview from the draft saved in the operations guide. The CSV and the observing order stay as published. [Nightly plan example](../../../docs/operations.md#draft-a-nightly-schedule)

```sh
python -m wfst_strategy.plot_daily_plan --profile examples/wfst/project.json --input output/wfst-draft.json --output output/wfst-preview.png
```

## How the WFST drawing code maps to the skill

In the original `WFST_Dither` repository, the full-night notebook calls the scheduler in `WFST/wide_field_explore/WFST_survey_twobands.py`. Its planned-field image uses these functions from `WFST/utils/WfstUtils.py`. The reference map is prepared ahead of time for use on observing servers.

| Original function | How the nightly renderer uses its convention |
|---|---|
| `plot_groups_radec()` | `_draw_reference_fields()` draws the saved SFD98 mask with its three cleared regions. `_field_boxes()` anchors each field at the CSV's commanded RA and Dec and extends it toward increasing RA and Dec. |
| `find_ra_width()` | `_field_width()` takes the RA width of the reference row minimizing the sum of the absolute RA and Dec differences. The WFST Dec height is 2.6°. |
| `add_ecliptic()` | `_draw_reference_fields()` transforms J2000 geocentric true ecliptic coordinates to ICRS and draws the sampled curve as yellow dots. |

The same notebook also calls `plot_sky_mask()` and `add_log_pointings()` for the previous night's quality-filtered **actual exposures**. If the user asks for that figure, identify it as the historical exposure-footprint view. The skill's historical `map` command currently draws observed-night counts at catalog centers. [Nightly renderer](../../../wfst_strategy/plot_daily_plan.py) · [Reference file and rebuild procedure](utilities.md#rebuild-the-wfst-map-reference)
