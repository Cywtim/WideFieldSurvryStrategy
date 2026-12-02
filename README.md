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

Each `plan` run saves an exposure list and sky map beside the selected profile, in `obs/YYMMDD_daily_update.csv` and `obs/YYMMDD_daily_update.png`. The date identifies the local observing night. The WFST example uses the field rectangles and extinction mask included in the Python package. [Nightly schedule format](docs/operations.md#draft-a-nightly-schedule)

To redraw a figure from saved results, use `python -m wfst_strategy.plot_sky_map` for an observing-frequency report or `python -m wfst_strategy.plot_daily_plan` for a nightly draft. [Plotting commands and examples](skills/survey-strategy/references/plotting.md)

## Companion data repository

The bundled examples and WFST plotting reference are self-contained. Use `WideFieldSurvryStrategyData` for the full WFST profile, field catalogs, group assignments, and nightly observing products. Its `gen/` tools also build profiles for other telescopes. See `gen/README.md` in that repository for a worked example.

The repositories can have different parents and directory names. Install the engine once from its checkout in your Python environment, as in the quick start. Then run the following from the data repository root. After a fresh clone, first restore `wfst/logs/exposures.csv` from the observing archive.

```sh
profile=wfst/project.json
python -m wfst_strategy --profile "$profile" validate
```

From any working directory, `--profile` accepts an absolute path or a path relative to that directory. Catalogs, logs and request storage configured with relative paths resolve from `project.json`. The nightly CSV and PNG go into `obs/` beside it. A relative CLI `--output` path resolves from the working directory.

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
