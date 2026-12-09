# Dither design, evaluation and command audit

## Shared implementation

`wfst_strategy.dither` supplies local east/north sky offsets and the native WFST legacy phase/RA shift. `native_wfst.geometry` and `sequence` use these shared functions. Native defaults retain integer-truncated group/filter history parity, the configurable RA-width shift `width / 3 * 1.02`, and the `-1`/`-2` command names. Per-field/filter cadence remains separate from group/filter dither phase selection. No official list or Data profile is changed by the design tools.

The separate `dither_model`, `dither_optimize` and `dither_cli` modules replace research-script global arrays, import-time plotting and hard-coded input paths with explicit inputs. Importing them does not read detector files, run searches or create figures. Python APIs are usable by other telescopes.

## Camera and model conventions

The built-in WFST model reconstructs the nine active CCD rectangles from `WFST_Dither/WFST/dither_pattern_explore/position_unit_gen.py`: 92.16/92.32 mm active dimensions, 162 mm circular field radius, 280.56 × 286.63 mm tile period, and 0.03 mm/arcsec plate scale. It includes the recorded detector orientations and gaps. The source script combined tiled integer masks; the new analytic rectangle rasterization is not pixel-identical to that legacy mask. It is a research geometry, not a calibrated throughput or detector-defect model.

Every raster cell is sampled at its center. Neighboring survey tiles contribute detector visits, including overlaps. Thus one survey pass can contribute more than one detector visit in an overlap. The output describes the **periodic interior of a flat focal-plane tiling**, not finite survey edges or spherical sky area. Shifts round to the nearest raster cell. Compare candidates on the same raster and verify promising candidates at a finer resolution. Small shifts below the raster scale cannot be resolved.

Supply `--camera camera.json` for another telescope:

```json
{
  "rectangles_mm": [[-50, -50, 100, 100]],
  "period_mm": [105, 105],
  "radius_mm": 80,
  "mm_per_arcsec": 0.03
}
```

This is a synthetic format example. Each rectangle is `[left, bottom, width, height]`. A custom `--mask tile.npy` replaces the geometric raster with a numeric, nonnegative, integer-valued 2-D tile-count array. Pickled objects, signed legacy diagnostic masks and padded full-survey arrays are not accepted as tile coverage. Extract and document the intended tile and count convention first. With a custom mask, the camera still supplies the physical period and plate scale for offset export; these must match the mask.

## Pattern input

Offsets use x/y tile fractions, including the first exposure explicitly:

```json
{"offsets_tile_fraction": [[0, 0], [0.34, 0]]}
```

Positive x translates the coverage right, positive y up. Legacy code that shifted a sampling window uses the opposite sign; convert that convention explicitly when importing an old search result. Include the unshifted exposure once, not implicitly in addition to this list. All patterns are periodic in coverage space, but their exported pointing offsets retain the supplied values.

The two-phase example is an interior-tile approximation to the current WFST pattern. The native RA-width formula depends on declination and uses a sky-coordinate convention different from these focal-plane fractions. An exact commanded-coordinate check uses `audit-night` below.

## Evaluate and search

From the Strategy checkout, with full dependencies installed:

```sh
python -m wfst_strategy.dither_cli evaluate \
  --pattern examples/dither/wfst-two-phase.json \
  --resolution 256 --output /tmp/wfst-dither-evaluation

python -m wfst_strategy.dither_cli optimize \
  --pattern examples/dither/eight-visits.json \
  --target-depth 4 --iterations 300 --seed 42 \
  --resolution 128 --output /tmp/wfst-dither-search
```

After reinstalling the package, `survey-dither` is an equivalent console entry point. Output directories must be new. Each run records camera parameters, mask dimensions/hash, input and candidate offsets, and the objective. `baseline.png` and `candidate.png` show the depth maps and histograms; the corresponding NPY files retain the numerical grids. `offsets.csv` gives phase and local east/north offsets in arcseconds. `pattern.json` can be evaluated again:

```sh
python -m wfst_strategy.dither_cli evaluate \
  --pattern /tmp/wfst-dither-search/pattern.json \
  --resolution 512 --target-depth 4 --output /tmp/wfst-dither-fine
```

The eight-visit example starts with eight coincident visits as a diagnostic baseline; it is not an operational recommendation. Compare the optimized result with the original baseline at the same finer resolution too.

The search uses seeded global random proposals mixed with bounded local proposals. It anchors the first exposure and preserves the number of visits. The lexicographic objective minimizes the fraction below the requested depth, then uncovered fraction, then standard deviation. The best incumbent is retained, so the search cannot worsen that objective on the search raster. This replaces the old notebook's solver-specific SA/PSO entry points with one dependency-light search interface; it does not reproduce their trajectories or prove global optimality. Historical four/five-hit preferences are not silently treated as universal science requirements.

## Connect to scheduling

The exported `dither_east_arcsec` / `dither_north_arcsec` columns use the same local sky-offset convention as generic Strategy targets. At position angle zero, camera +x maps east and +y north; positive PA rotates +x toward north. Use `--position-angle-deg` when that convention matches the camera orientation. Plate scale and orientation must be established before assigning offsets to targets. The generic planner applies a target's explicit offset through `commanded_position`; exporting a multi-phase pattern does not create visits or phase history automatically.

Native WFST continues to use its existing two-phase rule. A research candidate is **not automatically activated** in `plan-night`. A new multi-phase operational policy also needs phase selection from observed history, log matching for new commanded coordinates, and cadence/visibility tests. The current importer and native workflow must not be assumed to recognize arbitrary new patterns. A detector-level improvement is insufficient evidence for changing an operational schedule.

Audit actual native WF commands without changing them:

```sh
python -m wfst_strategy.dither_cli audit-night \
  --profile /path/to/Data/wfst/project.json \
  --schedule /path/to/Data/wfst/obs/YYMMDD/YYMMDD_daily_update.csv \
  --output /tmp/wfst-commanded-dither-audit
```

The adjacent `index.csv` selects WF periods, excluding independent temp visits with WF names. The active WF catalog supplies undithered coordinates. `commanded-offsets.csv` records field, band, phase, period, spherical local offsets and separation. This checks the final commands rather than estimating shifts from name suffixes alone. It does not assess detector coverage across the whole sky.

## Scope of the migration

Integrated: camera geometry, periodic multi-visit coverage, depth histograms/maps, bounded reproducible pattern search, sky-offset export, final-command audit, and shared native two-phase helpers. The old OpenCV animation wrappers and mutable plotting classes are not retained. Finite survey edges, arbitrary camera rotation during exposures, and multi-phase native history ingestion require separate implementations. No old absolute path, giant precomputed `position.npy`, or WFST_Dither import is required at runtime.

## Configure the existing even-visit WF offset

Set this top-level object in the telescope's `project.json`:

```json
"wf_dither": {
  "ra_fraction": 0.34,
  "dec_fraction": 0.0,
  "dec_height_deg": 2.6
},
"wf_dither_history": []
```

These are the defaults when omitted. Native group/filter history parity is unchanged: integer-even uses `-2`; integer-odd uses the unshifted `-1`. For even visits, RA increases by `ra_fraction * local_RA_field_width`; Dec increases by `dec_fraction * dec_height_deg`. Fractions are signed coordinate-width ratios, not tangent-plane east/north fractions. RA wraps at 360 degrees; a shifted Dec outside [-90,90] is rejected. The default RA coefficient retains the exact historical arithmetic order. DH and named EX recipes keep their existing handling. The effective normalized object is saved in `night-plan.json`.

For a trial with, for example, `0.20, 0.10`, copy the profile beside the original to retain relative path resolution, change only the copy's `wf_dither`, and pass that profile to `plan-night --output-dir <new trial directory>`. The resulting Dec shift is +0.26 degrees. This setting is a profile property, not a nightly `--recipe` key.

The WFST Data reader uses the same offset formula. It always recognizes the original `0.34,0` position, plus the active configuration and every entry of `wf_dither_history`. Before replacing a nondefault configuration, append its complete object to that list; retain configurations needed to rebuild old logs. `-1` still matches only the nominal position; `-2` matches documented shifted positions. The target name and measured coordinates remain required for association. A configured association records the selected coefficient object in `association_position`. This establishes positional compatibility, not a unique historical configuration identity when two configurations fall within the matching tolerance. Missing old custom configurations must be restored from their saved night-plan metadata before rebuilding history.

The Data reader now requires the matching Strategy version containing `dither_policy`. Upgrade both repositories together. Existing cumulative logs do not need rewriting merely to keep the default behavior. A trial does not change actual dither progress or any official schedule.
