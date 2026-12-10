# Nightly planning and comparison

Use this workflow for the native WFST `plan-night` command. Other telescopes use their selected profile and compatible planner; read site, filters, recipes and cadence from that profile. All paths below are examples, resolved from the chosen Data project. No checkout location or observing date is fixed by this skill.

## Establish the inputs

- Select `project.json` and validate it. Use the project's site and solar window when the operator supplies no explicit time boundary. Report the resolved local start/end with dates and UTC offset.
- Locate the delivered original observing log in `raw/nightly/` and check `logs/nightly_import.csv`. Import an outstanding source with `logs update <file>` before planning. The filename and site night-boundary convention identify its observing night. Verify accepted, rejected, pending and unmatched counts. [Import workflow](utilities.md#choose-an-input-tool)
- Plan from accepted history through the previous observing night. Planned lists provide no accepted-history credit. Missing logs and unconfirmed completeness remain explicit limitations. A suspected historical error requires correction or a quality annotation; changing monthly policy does not correct the source records or revisit ages.
- Honor the requested WF/DH filters, allocation, named requests and scoped exclusions. Read the current recurring and optional-temp catalogs. A named request supplements enabled candidates. Do not promote one night's exclusion or filter choice into a permanent catalog edit.
- Resolve the effective recipe from the profile and any authorized nightly overrides. Record the profile revision, grid/group versions, history cutoff, selected bands, monthly mode and night-specific input artifacts with the result.

## WF policy

The current WFST settings are:

```json
{
  "wf_balance": {
    "window_nights": 30,
    "bands": ["u", "g", "r"],
    "bands_per_night": 2,
    "same_night_pair_bands": ["u", "g"],
    "nightly_balance": true,
    "monthly_constraint_mode": "soft"
  }
}
```

These values describe the WFST recipe. Other projects can select different filters, windows and pairings. An override of `wf_balance` supplies the complete object; preserve required and unrelated policy fields when constructing it.

Visibility, telescope time, filter-change time, required requests and per-field/filter cooldown remain feasibility checks. WFST uses a 4-to-7-night revisit interval. Rejected and pending exposures do not reset the last accepted night. A newer rejection does not waive cooldown after an earlier accepted exposure. Deadline and overdue recovery are service priorities; the planner can still leave obligations unserved. Report those omissions for all WF filters, including filters not selected tonight.

Under **soft** monthly balance, compare valid complete candidates in this order:

1. More served deadline plus recent-overdue visits.
2. More served due visits.
3. Smaller nightly count range across selected WF filters, including selected filters with zero visits.
4. More same-pointing visits in both configured paired filters that night.
5. More ordinary WF exposures.
6. Smaller projected monthly range.

The monthly range imposes no per-exposure veto or final cap in soft mode. Historical monthly scores still inform group selection as preferences. The full candidate review determines the final choice. Counts refer to distinct ordinary WF field/filter/night visits; DH, EX and temp do not count toward WF balance. In the current one-exposure WF recipe, these visits equal exposure counts. For another recipe, report both measures.

An explicit **hard** mode retains the historical monthly cap and its ranking. An explicit mode overrides the legacy `monthly_gap_guard` flag. Without an explicit mode, legacy `true` selects hard mode and `false` selects soft mode; with neither setting, the default is soft. [Mode semantics and bounds](utilities.md#monthly-balance-modes)

For a group near the altitude ceiling with a gap in all WF bands, compare one-band candidates with `review-single-pass`. [Single-band recovery review and scheduler integration](../../../docs/wf-single-pass.md)

## Pairing and repeated filter passes

When both configured paired filters are selected, the planner reserves time for both passes and can retry the earlier filter after the later pass. In soft mode, the retry only adds to the less-observed paired filter and stops at equality. It rechecks retained commanded visits, cooldown, time and visibility. The retry contains ordinary WF science; EX and temp recipes are handled separately.

With nightly balance enabled, the planner compares the original retry timing and a timing that reserves one additional exposure-plus-overhead interval. This bounded candidate search can leave nightly counts unequal. Do not assert a global optimum or force equality by removing exposures from an exported list. State the achieved counts and remaining imbalance. [Retry details](utilities.md#retry-paired-visits-after-monthly-counts-change)

Same-pointing paired counts measure field IDs. For a shared-area request, intersect and de-duplicate actual commanded footprints, including dithers, and state the footprint model. Counts multiplied by nominal field area do not measure unique shared sky.

## Run and inspect

```sh
profile=/path/to/telescope/project.json
python -m wfst_strategy --profile "$profile" validate
python -m wfst_strategy --profile "$profile" plan-night \
  --night YYYY-MM-DD --output-dir /path/to/new/trial
```

Leave WF filters unspecified for automatic comparison. Use `--wf-bands u g` to hold the selected pair fixed for an algorithm comparison; state that other filter combinations were not evaluated. Use `--dh-bands` only when explicitly selecting a different DH recipe. The [CLI utility guide](utilities.md#wfst-science-periods) covers other arguments.

Inspect the final reports, not preliminary filter scores:

| Evidence | Required interpretation |
|---|---|
| `wf_balance.monthly_gap_guard` / `balance-guard.json` | Effective mode, candidates, ranking, selected candidate and policy validity |
| Candidate `monthly_range.enforced` and `passed` | In soft mode, `enforced=false`; `passed=false` only means the historical reference cap was exceeded |
| `wf_balance.nightly_balance` | Selected-filter counts and their nightly range; hard-monthly lower bounds are hypothetical in soft mode |
| `wf_balance.projection` | Projected accepted counts, same-night pairs, unique pointings and rolling three-color completion |
| `wf_balance.revisit_projection` | Served visits, missed deadlines, remaining recent/older overdue visits and cooldown violations |
| `comparison.json` | Visibility violations, overlap, filter changes, allocation bounds, required-request outcomes and actual temp visits |
| `index.csv` and merged CSV | Period order, row counts and actual exposure commands |

Monthly projections assume all scheduled ordinary WF exposures pass quality checks. Report the previous full-window range, retained-history range and projected range separately. An improvement relative to retained history can coexist with an increase relative to the previous complete window.

## Temp and recurring targets

Audit every enabled, in-window optional target and requested filter. Include named requests, authorized exclusions and omission reasons in the comparison. A total exposure count cannot establish that the same targets and filters survived.

- Verify bound one-off groups are all-or-none and consecutive within each requested filter in the final commands. Check actual identities and positions from `comparison.json`, including visits before or after WF and DH periods.
- Distinguish `scheduled`, `covered_by_science`, `omitted` and explicit exclusion. An optional omission can coexist with a complete result; report each one.
- Identify changed bands explicitly. Losing u and gaining g for one target is a recipe change even when its total exposure count stays constant.
- Report any named request left unplaced and any NEP/M31 omission from the recurring recipe. Preserve their own visibility limits.

[Independent temp workflow](temporary-periods.md) · [Optional-temp handling](utilities.md#wfst-science-periods)

## Deliver a trial comparison

Use the same history cutoff, cadence bounds, filter choices and applicable request inputs for baseline and trial. State any deliberate difference. Compare per-filter WF visits, nightly range, same-pointing paired count, unique pointing count, urgent/due service, unserved deadlines, monthly counts and every temp outcome. Report the tradeoff when pairing increases while unique sky decreases. Distinguish successful constraint checks from complete service of every target.

Save the trial in a separate directory, under the selected telescope's Git-ignored `trials/`, or an explicitly requested external directory. The engine rejects trial outputs anywhere inside the selected telescope's `obs/` tree, including `obs/trials/`. Keep a comparison report and per-target/filter temp audit with its outputs. Verify official files remain unchanged. A trial request does not authorize replacing official lists.

For an authorized new official night, the default destination is `obs/YYMMDD/` beside the selected profile. Existing official nights need the user's replacement instruction. Deliver the merged CSV, ordered period CSVs, whole-night map and period maps. Use the current multicolor exposure blocks and program markers. Plot independent temp visits with neighboring WF/DH periods. [Plotting conventions](plotting.md)
