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
| Both `examples/wfst/project.json` in the engine and `wfst/project.json` in the data repository | `"daily_plot_reference": "builtin:wfst"` selects the packaged WFST field map. Each exposure adds a translucent, red-edged rectangle over the gray SFD98 extinction mask. Repeats strengthen the outline. The dotted yellow curve is the J2000 ecliptic. Symbols at the commanded centers distinguish the programs in the exposure list. |
| A profile with a custom NPZ path in `daily_plot_reference` | Uses that file's field widths, height, and extinction mask. Relative paths resolve from the profile directory. |
| A profile that omits `daily_plot_reference`, such as `examples/independent/project.json` | Markers show commanded centers by filter. The legend counts exposures per filter. A center used in several bands shows their colors together. |

WFST full-night and period maps use a square for WF, a triangle for DH, a circle for NEP, a diamond for M31 and a star for temp. The marker centers use the same filter colors as the WFST observed map (u blue, g green, r orange, i red, z purple). The fill inside each program symbol is divided into equal-width blocks. Each block represents one exposure, so repeated exposures in the same filter receive separate blocks of the same color. Separate legends give exposure counts by filter and program, including repeated visits at one center. Both project-optional and independently requested temp exposures use the star. An optional grid visit can share a name and coordinates with a WF exposure. Indexed trials carry the row-level attribution in the comparison report. A standalone historical CSV can lack that information.

Both modes use an east-left Mollweide projection centered at 18 h RA and label the allocation in UTC and local time. WFST's rectangles approximate field extents. Measuring observed area requires exposure footprints.

**To redraw a saved draft**, pass its matching profile, revision, and JSON to the nightly renderer. For the bundled WFST example, the following command writes a separate preview from the draft saved in the operations guide. The CSV and the observing order stay as published. [Nightly plan example](../../../docs/operations.md#draft-a-nightly-schedule)

```sh
python -m wfst_strategy.plot_daily_plan --profile examples/wfst/project.json --input output/wfst-draft.json --output output/wfst-preview.png
```

## WFST period maps

Open `YYMMDD_pointing_detail.pdf` to read the plan by pointing. The first sheet is also saved as `YYMMDD_pointing_detail.png`. Each static page enlarges a portion of a program footprint and labels each commanded center with its target name and counts such as `u×2  g×1`. The totals below the map apply to that page. Distinct dither positions are shown separately.

For `plan-night` and `plan-periods`, each WF or DH period map includes its own exposures and any independent temp periods assigned to it. Compare the time from the preceding WF or DH shutter close to the first temp shutter open with the time from the last temp shutter close to the following WF or DH shutter open. The shorter gap decides which map includes the temp period. Equal gaps go to the following period. With only one WF or DH neighbor, use that neighbor’s map. On a night without WF or DH, find independent temp visits on the full-night map. EX periods have their own maps.

The file `obs_seq2layer_YYMMDD_N.png` uses the original science period number `N` from `index.csv`. Its title lists any independent temp periods shown with it. The observing list has a CSV for every numbered period, including temp. To find a specific visit, look up the period and row in `comparison.json` under `trial.temp`, then use the index to find the corresponding CSV.

## How the WFST drawing code maps to the skill

In the original `WFST_Dither` repository, the full-night notebook calls the scheduler in `WFST/wide_field_explore/WFST_survey_twobands.py`. Its planned-field image uses these functions from `WFST/utils/WfstUtils.py`. The reference map is prepared ahead of time for use on observing servers.

| Original function | How the nightly renderer uses its convention |
|---|---|
| `plot_groups_radec()` | `_draw_reference_fields()` draws the saved SFD98 mask with its three cleared regions. `_field_boxes()` anchors each field at the CSV's commanded RA and Dec and extends it toward increasing RA and Dec. |
| `find_ra_width()` | `_field_width()` takes the RA width of the reference row minimizing the sum of the absolute RA and Dec differences. The WFST Dec height is 2.6°. |
| `add_ecliptic()` | `_draw_reference_fields()` transforms J2000 geocentric true ecliptic coordinates to ICRS and draws the sampled curve as yellow dots. |

The same notebook also calls `plot_sky_mask()` and `add_log_pointings()` for the previous night's quality-filtered **actual exposures**. If the user asks for that figure, identify it as the historical exposure-footprint view. The skill's historical `map` command currently draws observed-night counts at catalog centers. [Nightly renderer](../../../wfst_strategy/plot_daily_plan.py) · [Reference file and rebuild procedure](utilities.md#rebuild-the-wfst-map-reference)
