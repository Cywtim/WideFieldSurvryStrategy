# WideFieldSurvryStrategy

Python scripts and a DSH skill for imaging surveys. Given a project profile, a target catalog, and an exposure log, the tools report observing frequency by filter, plot sky coverage, manage temporary observing requests, and draft a nightly schedule using target visibility and revisit windows.

The WFST example includes WF, DH, and EX targets and an excerpt from a real night log. The independent survey example provides a starting point for other teams. It observes targets specified by coordinates in the i band on a seven-night cadence. [WFST example](examples/wfst/project.json) · [Independent survey example](examples/independent/project.json)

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

For operational WFST scheduling, run the independent WFST module with the complete telescope profile. This example generates science periods from observed history and puts all outputs in a new trial directory.

```sh
survey-strategy --profile /path/to/wfst/project.json plan-night --night 2026-12-03 \
  --wf-bands u r --dh-bands u g r --output-dir /path/to/new/trial
```

Leave out `--wf-bands` to let the operational WFST recipe select the two filters with the fewest accepted WF visits in the rolling 30-night window. Count each grid field and filter once per local observing night. Within the same revisit priority, prefer a visit that completes the field’s u, g and r coverage in that window. The nightly plan records the counts and projected completions. The native WF scheduler checks the last accepted observation for each pointing and filter, skips early repeats, and prioritizes visits within the configured revisit window. Omit `--output-dir` for a new official night. Each night considers enabled entries in the project recipe’s optional temporary-target catalog, including visits that fit at WF or DH boundaries. Use `--temp ID` or `--spec requests.json` to add independent temporary visits. Temp placement defaults to `auto`. The trial reports feasible before/after choices using the neighboring commanded positions. [Agent review of placement](skills/survey-strategy/references/temporary-periods.md#automatic-placement-and-agent-review) [WFST period workflow](skills/survey-strategy/references/utilities.md#wfst-science-periods)

For an indexed WFST night or an unpublished native schedule, `plan-periods` compares temporary visits at the boundaries of WF and DH periods. A trial contains its own period files and a comparison with the source night. [Independent temp periods](skills/survey-strategy/references/temporary-periods.md)

## Companion data repository

The bundled examples and WFST plotting reference are self-contained. Use `WideFieldSurvryStrategyData` for the full WFST profile, field catalogs, group assignments, and nightly observing products. Its `gen/` tools also build profiles for other telescopes. See `gen/README.md` in that repository for a worked example.

The repositories can have different parents and directory names. Install the engine once from its checkout in your Python environment, as in the quick start. Then run the following from the data repository root. After a fresh clone, first restore `wfst/logs/exposures.csv` from the observing archive.

```sh
profile=wfst/project.json
python -m wfst_strategy --profile "$profile" validate
```

The full WFST profile accepts nightly Excel (.xlsx), CSV and delimited text (.txt) files. For example, from the data repository root, import the delivered December 2 workbook with one command.

```sh
python -m wfst_strategy --profile wfst/project.json logs update /path/to/WFST_261202.xlsx
```

From any working directory, `--profile` accepts an absolute path or a path relative to that directory. Catalogs, logs and request storage configured with relative paths resolve from `project.json`. A relative CLI `--output` path resolves from the working directory. The nightly CSV and PNG go into `obs/YYMMDD/` beside the profile. The WFST module generates the numbered periods and merged products in the same dated directory.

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
