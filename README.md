# WideFieldSurvryStrategy

Python scripts and a DSH skill for imaging surveys. Given a project profile, a target catalog, and an exposure log, the tools report observing frequency by filter, plot sky coverage, manage temporary observing requests, and draft a nightly schedule using target visibility and revisit windows.

The WFST example includes WF, DH, and EX targets and an excerpt from a real night log. The independent survey example provides a starting point for other teams. It observes targets specified by coordinates in the i band on a seven-night cadence. [WFST example](examples/wfst/project.json) · [Independent survey example](examples/independent/project.json)

[Traveller feasibility and optimality theory](docs/traveller-mathematical-model.md) studies constraint compatibility, existence of an optimum, computation and certification, and long-run survey feasibility. It includes a parameterized model and limited Lean-checked results; it does not adopt a solver or change scheduling behavior.

## Quick start

On macOS or Linux, run the following commands from the repository root to install all dependencies with Python 3.11.

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install '.[full]'
survey-strategy --profile examples/independent/project.json validate
survey-strategy --profile examples/independent/project.json report --as-of 2026-12-01
```

In the example report, target A has one qualifying visit and is due again on December 8. Target B has one exposure that failed the quality check and zero qualifying visits. Frequency reports and temporary requests require only the Python standard library. You can run both from the repository root with `python -m wfst_strategy`. After installation, you can run `survey-strategy` from any directory by supplying the path to the profile.

For a full night, run `survey-strategy --profile examples/wfst/project.json plan --night 2026-12-02`. The WFST window starts when the Sun descends through −19° at Lenghu and ends when it rises through −19° the following morning. An explicit `--start` or `--end` replaces that boundary.

Each `plan` run saves an exposure list and sky map beside the selected profile, in `obs/YYMMDD/YYMMDD_daily_update.csv` and `obs/YYMMDD/YYMMDD_daily_update.png`. The date identifies the local observing night. The WFST example uses the field rectangles and extinction mask included in the Python package. [Nightly schedule format](docs/operations.md#draft-a-nightly-schedule)

To redraw a figure from saved results, use `python -m wfst_strategy.plot_sky_map` for an observing-frequency report or `python -m wfst_strategy.plot_daily_plan` for a nightly draft. [Plotting commands and examples](skills/survey-strategy/references/plotting.md)

### From a delivered night log to the next WFST plan

When a new log arrives, import it before planning from that night's observations. Set `telescope` to the directory containing the operational Data profile. In this example the December 2 workbook is already in the telescope's raw archive.

```sh
telescope=/path/to/wfst
survey-strategy --profile "$telescope/project.json" logs update "$telescope/raw/nightly/WFST_261202.xlsx"
```

Copying the workbook into `raw/nightly/` only stores the file. The command updates the observing history. Check the returned night, import status and quality counts, then use the same profile to generate the December 3 trial. [Nightly imports and corrections](docs/operations.md#update-observing-history)

```sh
survey-strategy --profile "$telescope/project.json" plan-night --night 2026-12-03 \
  --wf-bands u r --dh-bands u g r --output-dir /path/to/new/trial
```

Leave out `--wf-bands` to let the operational WFST recipe select two filters using observable pointing/filter revisit demand and accepted WF visits in the rolling 30-night window. The operational WFST cadence is 4–7 nights. Deadline and recent-overdue filters enter the first tier; within a tier, the default score weights recent pressure at 75% and monthly deficit at 25%. Count each grid field and filter once per local observing night. Within the same revisit priority, prefer a visit that completes the field’s u, g and r coverage in that window. Automatic selection now compares complete schedules for all configured filter sets. The operational recipe uses `monthly_constraint_mode: "soft"`: monthly history is a final tie-break and diagnostic, with no per-visit monthly veto or final monthly cap. After timing and visibility validation, prioritize critical revisit service and due visits, then a smaller nightly selected-filter count range, more same-pointing pairs, more WF exposures and a smaller monthly range. Explicit `hard` mode remains available for projects requiring the historical cap. Read the [nightly planning workflow](skills/survey-strategy/references/nightly-planning.md) for input checks, report interpretation and trial comparisons. WFST configures `same_night_pair_bands: ["u", "g"]`: within each cadence class, prefer completing the other filter on the same field and reserve time for the second pass. The nightly plan records the counts, projected completions and `wf_balance.monthly_gap_guard` candidate review. The native WF scheduler checks the last accepted observation for each pointing and filter, skips early repeats, and prioritizes visits within the configured revisit window. Omit `--output-dir` for a new official night. Each night considers enabled entries in the project recipe’s optional temporary-target catalog, including visits that fit at WF or DH boundaries. Use `--temp ID` or `--spec requests.json` to add independent temporary visits. Temp placement defaults to `auto`. The trial reports feasible before/after choices using the neighboring commanded positions. [Agent review of placement](skills/survey-strategy/references/temporary-periods.md#automatic-placement-and-agent-review) [WFST period workflow](skills/survey-strategy/references/utilities.md#wfst-science-periods)

For an indexed WFST night or an unpublished native schedule, `plan-periods` compares temporary visits at the boundaries of WF and DH periods. A trial contains its own period files and a comparison with the source night. [Independent temp periods](skills/survey-strategy/references/temporary-periods.md)

## Companion data repository

The bundled examples and WFST plotting reference are self-contained. Use `WideFieldSurvryStrategyData` for the full WFST profile, field catalogs, group assignments, and nightly observing products. Its `gen/` tools also build profiles for other telescopes. See `gen/README.md` in that repository for a worked example.

The repositories can have different parents and directory names. Install the engine once from its checkout in your Python environment, as in the quick start. Then run the following from the data repository root. After a fresh clone, first restore `wfst/logs/exposures.csv` from the observing archive.

```sh
profile=wfst/project.json
python -m wfst_strategy --profile "$profile" validate
```

The WFST reader accepts nightly Excel (.xlsx), CSV and delimited text (.txt) files. Another telescope can supply its own reader and filename convention. [Configure a log reader](docs/operations.md#configure-an-observatorys-log-reader)

From any working directory, `--profile` accepts an absolute path or a path relative to that directory. Catalogs, logs and request storage configured with relative paths resolve from `project.json`. A relative CLI `--output` path resolves from the working directory. The nightly CSV and PNG go into `obs/YYMMDD/` beside the profile. The WFST module generates the numbered periods and merged products in the same dated directory. Trials belong in `trials/<run>/` beside the profile, outside the entire `obs/` tree. The engine rejects new trial output under `obs/`, including the former `obs/trials/` layout. An external trial directory is also supported.

| Data location relative to the selected profile | Strategy use |
|---|---|
| `raw/nightly/` | Originals passed to the configured log adapter |
| `logs/exposures.csv` | Matched, quality-labelled history used for planning and frequency reports |
| `logs/observations.csv`, `logs/nightly/` | Full observation archive and nightly import products |
| `logs/groups/`, `logs/legacy/sci_list/`, `logs/native/` | Current group histories and configured migration/rotation seeds |
| `catalogs/`, `groups/`, `raw/grid/`, `reference/` | Profile-selected targets, membership and native geometry |
| `obs/YYMMDD/` | Official lists and approved rotation snapshots |
| `trials/<run>/` | Trial lists, plots and comparisons; never a source of official rotation |

Data has consolidated old `obs/trials/` runs into `trials/`. Flat files such as `obs/YYMMDD_daily_update.csv` are no longer canonical. Read the dated bundle and its `index.csv`; archived maps and editors are historical outputs. The current editor is `<telescope>/survey-editor.html`, generated by Data's shared `tools/temp_editor/` tool.

For example, from any working directory:

```sh
telescope=/path/to/data/wfst
python -m wfst_strategy --profile "$telescope/project.json" validate
python -m wfst_strategy --profile "$telescope/project.json" plan-night \
  --night YYYY-MM-DD --output-dir "$telescope/trials/new-run"
```

Use the selected Data checkout's README for directory responsibilities and restoration instructions. Cross-repository paths are supplied by the operator or profile; no fixed sibling-directory link is required.

## Using the DSH skill

Activate the same environment and start DSH from the repository root. Try this request with the bundled WFST example.

> /survey-strategy Use the WFST example to report the number of observing nights for each target in the r band as of December 1, 2026. Plot a sky map and identify counts that are lower bounds.

## Repository guide

| Location | Contents |
|---|---|
| [skills/survey-strategy](skills/survey-strategy/SKILL.md) | How DSH selects a profile, runs the scripts, and interprets the results |
| [docs/operations.md](docs/operations.md) | Configure a survey, import logs or grids, manage temporary requests, and generate and review a nightly schedule |
| [wfst_strategy](wfst_strategy/) | Python modules for statistics, sky maps, scheduling, site coordinates, the Moon, and dithering |
| [tests](tests/) | Regression tests. After installing the full dependencies, run `python -m unittest discover -s tests -v`. |

## Dither design and evaluation

The shared dither modules support WFST detector geometry, periodic coverage maps and depth histograms, reproducible pattern searches, local sky-offset export and native command audits. The current two-phase nightly policy remains the default. See the [dither workflow](skills/survey-strategy/references/dithering.md) and [example patterns](examples/dither/). Research results do not automatically alter an observing list.
