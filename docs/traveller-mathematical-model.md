# Traveller: constraint feasibility, existence, and optimality

**Status:** theoretical specification on the `traveller` branch. The statements apply to a parameterized survey family. Scheduling code and operational policy remain unchanged.

A survey schedule selects exposures, assigns start times, and orders telescope transitions. The mathematical analysis has three questions:

| Question | Required evidence | Conclusion under the stated assumptions |
|---|---|---|
| Can all hard constraints hold simultaneously? | A verified feasible schedule, or a contradiction | Compatibility depends on the project parameters and service requirements |
| Does an optimal schedule exist? | A finite-set argument, or compactness and continuity | A nonempty finite model has an optimum; a continuous-time model needs additional assumptions |
| How can global optimality be proved? | A feasible schedule and a matching upper bound | Equality certifies optimality for the declared model |

Recurring service also requires a policy with feasible continuation across nights. Single-night feasibility alone leaves that question unresolved.

## 1. Model scope and logical definitions

Let `theta` contain the telescope configuration, candidate exposures, visibility intervals, accepted observation history, active program obligations, and scientific policy. Let `S` contain exposure selections, start times, and their chronological order. Define

$$
\mathcal F(\theta)=\{S:S\text{ satisfies every declared hard constraint}\}.
$$

A feasible schedule is an element of this set. If required service is positive, the constraints must state that requirement explicitly. Otherwise an empty observing plan may satisfy the model.

For a scalar maximization objective `f`, define the optimal value and an optimizer by

$$
f^*(\theta)=\sup_{S\in\mathcal F(\theta)}f(S),\qquad
S^*\in\mathcal F(\theta),\quad f(S^*)=f^*(\theta).
$$

An existence statement requires a nonempty feasible set and attainment of the supremum. Uniqueness is a separate property. For multiple objectives, the project must specify lexicographic order, service floors, or a Pareto criterion before claiming optimality.

### 1.1 Hard constraints and objective terms

| Requirement | Mathematical treatment | Condition for a guarantee |
|---|---|---|
| Visibility, exposure duration, telescope exclusivity | Hard constraints | Every expanded exposure and transition passes validation |
| Per-pointing, per-filter revisit | Hard obligation or penalized omission | A strict guarantee requires every applicable deadline to be imposed |
| Thirty-night filter balance | Declared range bound | Every projected final count satisfies the bound |
| Same-night two-filter coverage | Objective, or explicit minimum area | An objective alone supplies no positive minimum guarantee |
| DH, EX, and requested temp service | Mandatory recipes or declared optional priorities | Mandatory service is included in the feasible set |
| Bound temp groups | Atomic execution constraints | All required group members execute consecutively in the same filter |

A priority score for overdue visits permits deadline omissions unless an additional hard constraint excludes them. The current heuristic ranking therefore requires separate omission reporting. Model claims must identify which requirements are hard and which contribute only to the objective.

Sections 2 through 5 state the theoretical results. Appendix A supplies the parameterized formulation, including the WFST example values of 4 to 7 nights and a 30-night balance window. Appendix B records implementation correspondence. Appendix C contains the limited Lean verification.

## 2. Compatibility of the hard constraints

### 2.1 Local, aggregate, and joint feasibility

The model is infeasible if this set is empty. No objective weights, route search, or extra computing power can fix a logically inconsistent constraint set. A search failure requires diagnosis. An incomplete algorithm, a restrictive candidate set, or a time limit can leave feasibility unresolved.

Use three levels of feasibility checks:

- **Local:** each required task has at least one eligibility/visibility window long enough for its exposure or atomic recipe.
- **Aggregate:** required service and unavoidable setup time fit the available capacity; filter increments admit the required balance constraints.
- **Joint temporal/geometric:** there is one chronological route serving those tasks in their windows, with valid transitions and program constraints.

Passing the first two levels is generally necessary but not sufficient for the third. For example, two required one-hour tasks whose only windows are the same one-hour interval cannot share one telescope, even when the entire night has several free hours.

For any interval `I`, a necessary demand bound is:

$$
\sum_{j:\,j\text{ required and every feasible execution lies within }I}e_j
+ C_{\rm unavoidable}(I)\le |I|.
$$

The setup term must be a valid lower bound on additional occupied telescope time, with no double counting. A violating interval is an infeasibility certificate. Satisfying all simple demand bounds does not by itself certify a feasible route with sequence-dependent transitions.

### 2.2 Balance imposes lower bounds on filter visits

Here `H_b` is the retained accepted count after expired nights leave the window, `n_b` is the planned distinct field/filter/night increment under successful execution, and `Delta_max` is the allowed final count range. Appendix A defines the historical-window convention.

Write tonight's nonnegative accepted-visit increments as `n_b`, so `C_b = H_b + n_b`. If a band `l` is omitted, `n_l = 0`. Since counts in other bands cannot decrease within the fixed retained window:

$$
\operatorname{range}(C)\ge \max_b H_b-H_l.
$$

Therefore a necessary condition for omitting that band is:

$$
\max_b H_b-H_l\le\Delta_{\max}.
$$

For any two bands `h,l`, the pairwise range constraint also gives:

$$
H_l+n_l\ge H_h+n_h-\Delta_{\max}
\quad\Longrightarrow\quad
n_l\ge H_h-H_l-\Delta_{\max}+n_h.
$$

This is a general lower bound on the deficit-band work needed to permit more work in a band with a larger retained count. It may force unequal nightly filter totals even when the objective favors paired exposures. These statements do not depend on the labels u, g, or r.

### 2.3 Exact balance and a two-filter limit

**Proposition.** Suppose three retained filter counts are equal, the previous-window range is also zero, the range must never increase, and at most two of the three filters can receive visits tonight. Then all three nightly increments must be zero.

**Proof.** The cap is zero, so the three final counts must be equal. At least one filter is omitted and its increment is zero. Equality of the initial and final counts forces every other increment to be zero as well. If positive WF service is required, the constraint set is empty.

These assumptions imply an empty feasible set whenever positive WF service is required. More generally, with equal starting counts and a small integer cap `delta`, an omitted band forces every observed band's increment to be at most `delta`. Available telescope time may be plentiful while the balance policy permits very little science.

Strict monotonic balance, a fixed two-filter limit, positive nightly service, and broad recurring three-filter obligations therefore cannot be assumed universally compatible. Another conflict arises if every WF exposure must belong to a u/g pair, those are the only two permitted filters on every night, and r also has a recurring service obligation: r can never be served. Pairing must be scoped to a selected pair or treated as a preference unless the policy provides additional filter opportunities.

Alternative policies include an absolute imbalance envelope, balance at cycle checkpoints, allowing an additional filter when necessary, or a bounded temporary imbalance with a required recovery plan. These alternatives define **different feasible sets**. None is adopted or enabled by this document. In particular, relaxing strict monotonicity is a scientific-policy decision requiring an explicit change to the model.

### 2.4 A constructive compatibility example

**Assumptions.** Consider `N > 0` continuously active fields in three filters. Every exposure lasts `e > 0` seconds. Transition time is zero. Every field is visible throughout each allocated interval. Each of three service nights has duration at least `N e`. Other programs impose no service obligation. The initial accepted history is already consistent with the periodic schedule below, and every future exposure is accepted.

**Construction.** In each six-night cycle, observe every field in u on cycle night 0, g on night 2, and r on night 4. Each service night uses one filter.

**Verification.** Each field/filter is revisited after six nights, within the 4 to 7 interval. Every 30-night window contains five complete cycles. Each filter therefore has exactly `5N` accepted visits in that window, including across cycle boundaries. The monthly range remains zero. The duration and visibility assumptions permit the exposures in any field order.

This construction proves compatibility for the stated parameter family. The schedule has zero same-night paired coverage and contains nights with zero WF visits. A positive same-night paired-area constraint or positive WF service on every night would require another construction. A requirement to select two permitted filters remains compatible because the second permitted filter can receive zero exposures.

The construction and the preceding counterexample use different retained histories. In the construction, expiration of a service night removes `N` visits from the corresponding filter before the replacement service. In the counterexample, all three retained counts are equal before any new visit. Window expiration must therefore be included in every compatibility argument.

### 2.5 Infeasibility certificates and constraint diagnosis

A complete schedule that satisfies all hard constraints proves feasibility. A valid lower bound on required time exceeding available time proves infeasibility. The balance contradiction in Section 2.3 provides another certificate.

For constraint subsets `C_0` contained in the full set `C`, infeasibility of `C_0` implies infeasibility of `C`. A minimal infeasible subset is one for which removing any member restores feasibility. Minimality by inclusion does not imply the smallest possible number of constraints. A diagnostic report must distinguish a proven infeasible subset from an unverified explanation of solver failure.

Before a relaxation study, identify the scientific requirement associated with each constraint. Changing a deadline, range bound, or filter limit defines a new feasible set. Report that change and retain the result for the original model separately.

## 3. Existence of an optimal schedule

### 3.1 Finite and continuous-time models

**Finite/discretized model.** If there are finitely many candidate exposures, recipes, time slots, and filter/route choices, then the feasible schedule set is finite. A nonempty finite feasible set has a maximizer for every finite-valued objective. An optimal schedule need not be unique.

**Continuous-time model.** Sufficient conditions are: the candidate/route choices are finite; all times lie in a bounded horizon; the constraints define closed sets; and the objective is continuous on each feasible choice of discrete variables. Each choice then has a compact feasible time set, the finite union remains compact, and a continuous objective attains its maximum on a nonempty feasible set. A finite lexicographic objective with continuous components also attains an optimum: restrict successively to the compact maximizer set of each preceding component.

Each sufficient condition must be verified for the selected formulation. Strict inequalities can make the feasible set open. For the abstract problem `maximize t subject to 0 <= t < 1`, the supremum is 1 but no feasible `t` attains it. Arbitrary time-dependent footprint indicators or discontinuous penalties also require checking attainment rather than assuming it.

Use closed, declared safety margins and validated finite opportunity models where appropriate. That can make the model mathematically well behaved, but conservative margins may exclude physically feasible schedules. An optimum in the resulting model is not automatically an optimum of every more detailed physical model.

**Compactness proof.** Fix one discrete selection and route. The start-time vector belongs to a finite-dimensional box `[0,T]^m`. Closed visibility, precedence, and service constraints define a closed subset of that box. The subset is compact. A continuous objective attains its maximum on each nonempty subset. Taking the greatest of the finitely many route-specific maxima gives a global maximum.

The closedness assumption includes the dependence of transition durations on departure time. A discontinuous transition function requires an independent closedness argument. An unbounded number of candidate repetitions also invalidates the finite-choice premise unless another argument bounds the number of exposures.

For lexicographic objectives `f_1,...,f_k`, maximize `f_1` over the compact feasible set. Restrict to its maximizers and maximize `f_2`. Each restriction is nonempty and compact because the corresponding objective is continuous. Repeating this argument for finitely many components proves lexicographic attainment.

### 3.2 Multiple scientific objectives

With objectives such as common area, urgent visits, month-scale balance, and transition time, there may be no single schedule that simultaneously maximizes every benefit and minimizes every cost. A schedule is Pareto efficient if no feasible schedule improves at least one objective without worsening another.

For a finite nonempty feasible set, Pareto-efficient schedules exist. Under compactness and continuity, maximizing a strictly positive weighted sum also gives at least one Pareto-efficient schedule. However, the discrete feasible objective set can be nonconvex: weighted sums need not recover every efficient schedule. As an abstract example, benefit vectors `(0,3)`, `(1,1)`, and `(3,0)` are all nondominated, but no strictly positive weighted sum prefers `(1,1)` to both extremes.

Lexicographic order, explicit service floors, and epsilon-constraint/Pareto analysis answer different scientific questions. An optimal survey claim is incomplete until that preference is specified. Declaring pair coverage primary versus preserving a critical-service floor can lead to different, individually valid optima.

## 4. Proof of global optimality

### 4.1 Feasible lower bounds and valid upper bounds

For a maximization objective, let `L` be the reward of a verified feasible schedule and `U` a valid upper bound on all feasible rewards:

$$
L\le f^*\le U.
$$

- `L = U` proves global optimality **for the declared model and arithmetic**.
- `U - L <= epsilon` proves an absolute additive bound, in the objective's units.
- A time limit with only `L` establishes feasibility and the achieved objective value. A bound on distance from the optimum requires `U`.
- Relative gaps need an explicit definition and special handling when the scale is zero or signs differ. For a lexicographic objective, bound each stage with the preceding objectives appropriately fixed.

Upper bounds include:

$$
P_{\rm pair}\le\min(N_u,N_g,N_{\rm eligible\ pairs}),
\qquad
A_{ug}\le\operatorname{Area}(U_u^{\rm eligible}\cap U_g^{\rm eligible}).
$$

The eligible unions include all candidate opportunities before joint time allocation. Under fixed positive exposure durations, available WF time supplies a further paired-count bound based on two exposures per paired field, after subtracting only justified mandatory-service/setup lower bounds. This count bound is not an area bound obtained by multiplying by one nominal field size: different neighboring pointings can overlap in u and g without sharing a field ID.

Relaxing integer selections, dropping routing costs, or enlarging visibility windows can supply upper bounds **when every original feasible schedule remains in the relaxed set**. A relaxation declared infeasible then certifies the original model infeasible. A candidate restriction gives the opposite inclusion: an optimum over a finite pointing grid or fixed period scaffold is only a lower bound on the optimum of a broader physical model. An LP upper bound for that restricted candidate model need not upper-bound the broader model.

Solver tolerances, ephemeris errors, and footprint approximations remain separate from algebraic optimality. Solver primal/dual bounds and independently checkable certificates address the encoded optimization problem; their documented scope must be respected. The SCIP documentation, for example, distinguishes gap definitions and notes limitations of certificates after model transformations. [SCIP official FAQ: bounds and exact certification](https://www.scipopt.org/doc-10.0.3/html/FAQ.php)

### 4.2 Proof requirements for candidate algorithms

| Method or result | Evidence needed for a global claim |
|---|---|
| Complete enumeration | Every feasible discrete choice is covered; continuous subproblems are solved or bounded |
| Branch and bound | Every excluded branch has a valid bound or infeasibility proof; the final global upper bound matches the incumbent |
| Dynamic programming | State retains all information affecting future feasibility and objective increments; transitions cover all legal continuations; terminal conditions are correct |
| Decomposition | Every excluded selection has a valid cut; the remaining master bound bounds the full coupled problem |
| Heuristic or LLM-selected candidate | Independent feasibility validation and an independently established global upper bound |
| Restricted period or pointing candidates | An explicit inclusion relation between the restricted and original feasible sets |

For a restricted candidate set `F_R` and relaxation `F_U`, require

$$
\mathcal F_R\subseteq\mathcal F\subseteq\mathcal F_U.
$$

With the same objective on corresponding schedules, these inclusions imply

$$
\max_{S\in\mathcal F_R}f(S)\le f^*\le\sup_{S\in\mathcal F_U}f(S).
$$

For formulations with different variable spaces, supply the mapping that preserves feasibility and objective value. An optimality certificate must state its candidate scope, time discretization, footprint model, historical input, objective order, numerical tolerances, and bound values.

For real-valued area objectives, a floating-point equality within a solver tolerance supports the declared numerical gap. Exact equality requires exact arithmetic or certified bounds. Lean can check a proof using supplied bound hypotheses; the provenance of those bounds remains part of the certificate.

### 4.3 Computational complexity and paired coverage

The general route family contains a traveling-salesman special case: require every task, use one filter, make all windows broad, fix exposure durations, and minimize transition cost with a specified return state. General nonnegative transition costs can encode arbitrary graph travel costs. Therefore the unrestricted model family inherits hard combinatorial routing subproblems. This does not show that every physical telescope instance is equally hard, or rule out useful special structure. Classical reduction-based complexity provides the distinction between a feasible instance and a generally efficient exact algorithm. [Karp, *Reducibility Among Combinatorial Problems*](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf)

Separating selection from routing does not remove their coupling: the highest-reward chosen tasks may not admit a route in their windows. Conversely, the shortest feasible route can have lower paired coverage. A staged method needs feedback cuts, re-selection, or a bound explaining the loss; solving each stage optimally in isolation does not prove joint optimality.

**Complementarity of paired coverage.** Consider one unit-area cell with two available exposures, u and g. Let `f(S)` be paired coverage from selected exposure set `S`. Then:

$$
f(\varnothing)=f(\{u\})=f(\{g\})=0,\qquad f(\{u,g\})=1.
$$

Adding g to the empty set gains zero; adding it after u gains one. This violates the diminishing-returns property of a submodular reward. Thus standard greedy guarantees for ordinary maximum union coverage cannot simply be transferred to the paired-coverage objective. Bundling a pair into an atomic opportunity can change the structure, but shared exposures, overlapping footprints, time windows, and route costs must still be accounted for.

## 5. Feasible continuation across nights

Let `s_d` contain the historical visit ages, rolling counts, active obligations, and telescope state. Let `a_d` be a nightly plan, and `xi_d` its realized weather/quality outcome:

$$
s_{d+1}=\Phi(s_d,a_d,\xi_d).
$$

The long-run viability question is whether there exists a policy selecting plans that keeps all required constraints satisfiable over the intended horizon. A one-night feasible action can create too much demand in a shared future visibility window and leave the next state with no feasible continuation. Repeatedly maximizing a nightly objective does not prove long-run feasibility or optimality.

A periodic schedule is a constructive certificate only under matching periodic assumptions: the opportunities and policies must repeat, and all cadence and rolling-window constraints must hold across the cycle boundary. Seasonal geometry is not generally periodic on a short revisit cycle. A finite receding horizon likewise needs boundary obligations or a terminal viable-state condition to avoid postponing impossible work beyond the modeled horizon.

Under uncertainty, distinguish `there exists a plan for a forecast` from `there exists a policy that succeeds for every allowed outcome`. If arbitrarily long weather closures are permitted, unconditional finite-gap revisit guarantees for continuously active targets are impossible. Robust or probabilistic service must state the admissible disturbance set or probability model; weather does not disappear because a deterministic optimizer reports an optimum.

For a finite horizon, define `V_H` as the allowed terminal states. With admissible nightly actions `A(s)` and outcome set `Xi(s,a)`, robust viable states satisfy the backward recursion

$$
V_d=\left\{s:\exists a\in A(s),\ \forall\xi\in\Xi(s,a),\
\Phi(s,a,\xi)\in V_{d+1}\right\}.
$$

Here `A(s)` must enforce all current-night hard constraints. The action is selected before the night's outcome is known. Future actions may depend on observed outcomes. The quantifier order therefore represents an adaptive policy without knowledge of future weather. A forecast-only calculation uses a specified outcome trajectory and gives a conditional result.

A set `V` is robustly controlled invariant when each state in `V` admits an action whose successor remains in `V` for every admissible outcome. Membership of the initial state in such a set gives an indefinite continuation argument under the stated transition model. Infinite-horizon optimality additionally requires a defined criterion, such as discounted reward or average reward, and a separate existence proof. The finite-night compactness argument alone establishes no infinite-horizon optimum.

## 6. Research deliverables and proof scope

| Research question | A defensible output |
|---|---|
| Can the constraints coexist? | A constructive feasible schedule or a mathematical contradiction/validated infeasibility certificate |
| Can service continue indefinitely? | A policy/viability argument under declared geometry and weather assumptions |
| Does the best value get attained? | Finite-set or compactness/continuity argument, or a counterexample |
| What limits paired coverage? | Valid bounds from eligibility, monthly counts, time windows, and route capacity |
| How close is a proposed algorithm? | A feasible lower bound and an upper bound for the same model |
| Which rules create the conflict? | An inconsistent constraint subset, or a minimal declared relaxation study |
| Which scientific preference is intended? | A lexicographic order, explicit service floors, or an interpretable Pareto frontier |
| What can Lean establish? | Checked parameterized implications and certificate logic, with observational assumptions stated separately |

The theoretical analysis establishes the assumptions needed for solver selection. Symbolic counterexamples establish failures of universal claims. Constructive examples establish feasibility only for their stated parameter families.

## Appendix A. Parameterized survey formulation

### A.1 Requirements and their mathematical counterparts

| Survey requirement | Mathematical concept | Model object or constraint |
|---|---|---|
| Large-area WF with complementary colors | Coverage and set intersection | Per-filter footprint unions; their intersection area |
| Same-night u/g observations of the same sky | Complementary task rewards | Paired-field variable `p_i`; shared-area variable `z_k` |
| Each WF pointing/filter should revisit in 4 to 7 nights | Periodic service and deadlines | Eligibility from the last accepted night; explicit unserved obligations |
| Keep the 30-night ugr count difference from growing | Rolling inventory balance | Distinct accepted field/filter/night counts and a range cap |
| One telescope and a finite night | Single-machine scheduling and resource capacity | A single timed path; exposure and transition durations |
| Altitude, Moon separation, twilight | Disjoint time windows | Entire exposure must fit a valid interval |
| Slews and filter changes | Routing with setup costs | Transition time between exposure tasks |
| DH, EX, and temp compete for time | Multi-program resource allocation | Project-specific service requirements, recipes, and priorities |
| Bound temp targets must be consecutive in one filter | Atomic batch scheduling | All-or-none visit blocks with consecutive internal exposures |
| Temp can precede or follow WF or DH | Boundary-placement decisions | Choice of an eligible boundary and its actual transition cost |
| Replace 48 groups with 96, or use another grid | Parameterized partitions and catalog identity | Group membership is an input, not a fixed count in the algorithm |
| Update from nightly raw logs | State estimation and rolling optimization | Normalized accepted history, quality flags, and completeness metadata |
| Weather and quality are uncertain | Scenario-based planning | Separate planned visits from realized accepted visits |

WF and DH have no mathematical hierarchy merely because they have different names. Their service requirements and preferences must come from the selected project. EX may use free coordinates; temp may use a grid field or free coordinates. The following detailed coverage/cadence model focuses on **ordinary WF science**, while all programs share the telescope's time resource.

### A.2 Scope, units, and authoritative inputs

Use the selected Data `project.json`, resolved target/grid catalogs, recipe, normalized exposure ledger, and nightly request state. Paths resolve from the selected profile; the model has no dependency on a checkout named `WFST_Dither` or on a fixed sibling-directory layout.

- **Night `d`:** local evening date, with the configured night-boundary convention. After-midnight exposures can belong to the preceding evening.
- **Time `t`:** elapsed seconds from the allocation's UTC opening `T_0`. The allocation length is `T = T_1 - T_0` in seconds. Do not mix these times with integer observing-night ages.
- **Coordinates:** resolved celestial frame and angular units must be declared. Exposure footprints use the commanded coordinates, including dithers.
- **Area:** steradians or square degrees, with an explicit footprint model. The reported WFST reference model uses rectangles and does not model detector gaps.
- **History:** only quality-accepted, correctly matched ordinary WF visits credit the WF rolling totals. Raw exposure counts and historical group-coverage matrices are different statistics.
- **Identity:** aliases of the same active field are deduplicated. Regrouping preserves field identities; changing the pointing grid requires a validated historical association or a new history scope.
- **Completeness:** a missing log is not proof of no observation. Age and deficit estimates describe the recorded history; incomplete nights limit their interpretation.

For any planning epoch, fix actual accepted history through the preceding local observing night. A proposed schedule is never inserted into that history as an observation. Future counts assume successful execution unless a scenario model is explicitly used.

### A.3 Sets, parameters, and variables

#### A.3.1 Index sets and fixed inputs

| Symbol | Meaning |
|---|---|
| `F` | Active ordinary WF field IDs in the selected grid |
| `B` | WF balance-filter pool; currently `{u,g,r}` for WFST |
| `P` | Programs, including WF, DH, recurring EX programs, and temp |
| `J` | Candidate exposure tasks across all programs |
| `J_ib` | Ordinary WF tasks for field `i` and filter `b` |
| `J_kb` | Ordinary WF tasks in filter `b` whose commanded footprint covers sky cell `k` |
| `G` | Optional group partition of the fields; size and membership are configurable |
| `L_j` | Valid visibility intervals for task `j` |
| `K_sky` | Disjoint sky cells used to measure footprint union/intersection |
| `e_j > 0` | Exposure duration in seconds |
| `c_jl(t)` | Transition duration from task `j` to task `l`, evaluated at departure |
| `W_jm = [a_jm,b_jm]` | A valid exposure interval, measured in seconds from `T_0` |
| `omega_k` | Area of cell `k` |
| `L_ib` | Last recorded accepted WF night for field/filter `(i,b)`, if known |
| `r_min, r_max` | Revisit bounds; WFST currently uses `4,7` nights |
| `W` | Rolling balance-window length; currently 30 nights |
| `K_band` | Configured number/limit of available WF filters per night |

A candidate task has a fixed filter, exposure duration, program, and commanded footprint. Different dither choices or exposure recipes require different candidates or additional decision variables. A coordinate-only EX/temp target need not have an element of `F`.

#### A.3.2 Decision variables

| Variable | Domain | Meaning |
|---|---|---|
| `v_j` | `{0,1}` | Execute exposure task `j` |
| `x_ib` | `{0,1}` | Complete at least one planned ordinary WF exposure for `(i,b)` this night |
| `w_b` | `{0,1}` | Permit WF filter `b` in the selected nightly filter set |
| `p_i` | `{0,1}` | Schedule both configured paired filters on field `i` this night |
| `q_kb` | `{0,1}` | Cover sky cell `k` in filter `b` this night |
| `z_k` | `{0,1}` | Cover cell `k` in both configured paired filters |
| `y_jl` | `{0,1}` | Task `l` immediately follows task `j` in the route |
| `t_j` | `[0,T]` | Start time of task `j` |
| `h_jm` | `{0,1}` | Use visibility interval `m` for task `j` |
| `s_ib` | `{0,1}` | Leave an applicable field/filter service obligation unserved |

The `x` variables count **field/filter/nights**. Link them to ordinary WF exposure decisions by:

$$
v_j\le x_{ib}\quad(j\in J_{ib}),\qquad
x_{ib}\le\sum_{j\in J_{ib}}v_j.
$$

If `J_ib` is empty, set `x_ib = 0`. For the current one-exposure WF recipe, redundant repetitions can be excluded by `sum(v_j, j in J_ib) <= 1`. If a future recipe requires multiple exposures, retain the logical visit definition and model the required sequence separately; do not count each repeated exposure as another nightly visit.

Restrict filters using `x_ib <= w_b` and `sum_b w_b <= K_band`. If the policy requires exactly `K_band` permitted filters, replace the inequality with equality. The existing native generator enumerates filter sets of the configured size. A permitted filter need not receive an ordinary WF exposure; report permitted and actually used filters separately.

### A.4 Scientific state and rewards

#### A.4.1 Revisit state and eligibility

For a known last accepted night, define the integer age:

$$
\alpha_{ib}=d-L_{ib}.
$$

| State | Definition | Treatment |
|---|---|---|
| Cooldown | `alpha < r_min` | `x_ib = 0` under the current rule |
| Due | `r_min <= alpha <= r_max` | Eligible, with positive revisit value |
| Last allowed night | `alpha = r_max` | Explicit deadline-service count |
| Recent overdue | `r_max < alpha <= 2 r_max` | Explicit recovery count; ages 8 to 14 for WFST |
| Older overdue | `alpha > 2 r_max` | Report separately; not treated as recent pressure |
| Unknown/no accepted history | `L_ib` unavailable | First-visit candidate; not a measured overdue interval |

A rejected or pending exposure does not reset `L_ib`. The current implementation checks cooldown before retry priority: a newer rejected attempt does **not** automatically waive cooldown after an earlier accepted visit. Any future retry exception requires an explicit policy.

Let `O_ib = 1` when at least one permitted candidate has an exposure-length visibility opportunity during the allocation. This condition screens individual opportunities. Joint route feasibility requires additional constraints. Use a common `O` when comparing schedules.

For each applicable obligation, define an omission exactly:

$$
s_{ib}=1-x_{ib}.
$$

Set `s_ib = 0` for pairs outside that obligation set. Service metrics are:

$$
D=\sum_{i,b}O_{ib}\,\mathbf{1}[\alpha_{ib}=r_{\max}]\,x_{ib},
$$

$$
R=\sum_{i,b}O_{ib}\,\mathbf{1}[r_{\max}<\alpha_{ib}\le2r_{\max}]\,x_{ib},
\qquad K_{\rm critical}=D+R,
$$

$$
N_{\rm due}=\sum_{i,b}O_{ib}\,\mathbf{1}[r_{\min}\le\alpha_{ib}\le r_{\max}]\,x_{ib}.
$$

Never substitute a mean revisit age for these per-field obligations. A mean can improve while a subset remains indefinitely unserved. Also distinguish **age since last success** from **measured gaps between two successive accepted nights**; fields with fewer than two successes have no measured gap sample.

A single-night model cannot guarantee future 4 to 7-night service. It must report unserved deadlines, known overdue pairs remaining, and the next night's overdue pairs. Setting every `s_ib = 0` is a stricter service requirement that can be infeasible.

#### A.4.2 Thirty-night accumulated balance

Let `A_ibn` be 1 if at least one accepted ordinary WF visit exists for `(i,b)` on past local night `n`, and 0 in the recorded ledger otherwise. Restrict the sum to active, correctly associated fields.

The previous full window and tonight's retained history are different:

$$
H_b^{\rm prev}(d)=\sum_{i\in F}\sum_{n=d-W}^{d-1}A_{ibn},
\qquad
H_b(d)=\sum_{i\in F}\sum_{n=d-W+1}^{d-1}A_{ibn}.
$$

The first contains `W` historical nights; the second contains `W-1`, because the planned night occupies the final slot. Under the all-accepted planning assumption:

$$
C_b(d)=H_b(d)+\sum_{i\in F}x_{ib}.
$$

Define `range(C) = max_b C_b - min_b C_b` and the current guard:

$$
\Delta_{\max}(d)=\min\left(\operatorname{range}(H^{\rm prev}),
                                      \operatorname{range}(H)\right).
$$

The hard planned-balance constraint is:

$$
C_b-C_c\le\Delta_{\max}\qquad\text{for every ordered pair }b,c\in B.
$$

This linear family is exactly equivalent to `range(C) <= Delta_max`. Alternatively, use enclosing extrema variables and a bounded difference, but calculate reported ranges from actual `C_b`, not potentially loose auxiliary extrema.

The cap compares the proposed night with **actual recorded historical windows**, not necessarily with the lowest gap achieved by another unpublished trial. A candidate can satisfy the historical cap while having a larger gap than another unpublished candidate. Both the constraint result and the tradeoff must be shown. Whether a strict non-increasing cap permits continuing science at all is a separate feasibility question; Section 9 gives a counterexample.

During sequence construction, the current heuristic permits a proposed visit only if:

$$
\Delta_{\rm after}\le\max(\Delta_{\rm current},\Delta_{\max}).
$$

This allows incremental repair when outgoing history already violates the final cap. It is **not sufficient** to establish final feasibility: the completed, visibility-filtered schedule must still satisfy `Delta_final <= Delta_max`. Only distinct ordinary WF visits release/spend this budget; DH and temp do not credit the WF ledger for planning purposes.

#### A.4.3 Same-night paired fields

For the configured pair `(b_1,b_2)`, currently `(u,g)`:

$$
p_i=x_{i,b_1}x_{i,b_2}.
$$

Its exact binary linearization is:

$$
p_i\le x_{i,b_1},\quad p_i\le x_{i,b_2},\quad
p_i\ge x_{i,b_1}+x_{i,b_2}-1.
$$

The paired-field reward is `P_pair = sum_i p_i`. Last month's visit in the other filter does not count as tonight's partner. A pair need not be consecutive: a filter-batched second pass can be preferable to repeated filter changes.

The counting upper bound is:

$$
P_{\rm pair}\le\min\left(\sum_i x_{i,u},\sum_i x_{i,g}\right).
$$

This bound ignores eligibility, windows, route time, and monthly balance; it is not an attainable-coverage promise.

#### A.4.4 Common footprint area

Let `F_j` be the commanded footprint of task `j`. For ordinary WF:

$$
U_b=\bigcup_{j:\,v_j=1,\ b(j)=b}F_j,
\qquad A_{ug}=\operatorname{Area}(U_u\cap U_g).
$$

Discretize into disjoint cells whose areas are `omega_k`. For fixed footprints, the per-filter logical union is:

$$
q_{kb}\le\sum_{j\in J_{kb}}v_j,\qquad
q_{kb}\ge v_j\quad(j\in J_{kb}).
$$

Set `q_kb = 0` if no candidate covers that cell. Enforce intersection by:

$$
z_k\le q_{ku},\quad z_k\le q_{kg},\quad z_k\ge q_{ku}+q_{kg}-1,
\qquad A_{ug}=\sum_k\omega_kz_k.
$$

This handles repeated exposures and adjacent-field overlaps without counting area twice. To reproduce the current WFST area audit, partition at all centered rectangular footprint edges, split RA wrap, and use spherical cell areas. With angles in radians:

$$
\omega_k=\Delta\alpha_k(\sin\delta_{k,\rm upper}-\sin\delta_{k,\rm lower})
\left(\frac{180}{\pi}\right)^2\quad\text{square degrees}.
$$

That integration is exact for the declared rectangular model, not for the physical focal plane. For curved/rotating footprints, use an appropriate spherical pixelization or geometry method and report its approximation error. If footprints depend on time, the fixed incidence sets `J_kb` require candidate time/orientation states or a more general model.

Shared-field count is a fast surrogate. It is not interchangeable with area, and maximizing it does not prove maximal common area. Report both `A_ug` and `Area(U_u union U_g)`; larger overlap can reduce total distinct sky covered.

#### A.4.5 Rolling three-color completion

This is a separate reward from same-night pairing. Let `h_ib = 1` if the retained window already contains an accepted visit to `(i,b)`. A field is complete in the configured rolling band set when every band has either `h_ib = 1` or `x_ib = 1`. An auxiliary binary `z_i^all` can represent that conjunction using the same logical linearization pattern.

Do not confuse the three metrics: **same-night u/g pair**, **three-band coverage somewhere in the rolling window**, and **three-band cadence compliance**.

### A.5 Feasibility: visibility, time, and route

#### A.5.1 Complete exposures inside valid windows

Precompute disjoint valid intervals using the telescope site, Sun, Moon, altitude limits, and exposure geometry. Select exactly one interval for an executed task:

$$
\sum_{m\in L_j}h_{jm}=v_j,
$$

$$
t_j\ge a_{jm}-M(1-h_{jm}),\qquad
t_j+e_j\le b_{jm}+M(1-h_{jm}).
$$

A valid interval means constraints hold throughout the exposure, not just at shutter opening. A sampled visibility calculation is an approximation and must retain a final shutter/trajectory check. An empty interval set forces `v_j = 0`.

#### A.5.2 One telescope: one time-ordered path

Introduce a source `0` and sink `omega`. Permit arcs from source to tasks, between distinct tasks, and from tasks to sink; allow a source-to-sink arc for an empty schedule. Source has no incoming arcs and sink no outgoing arcs.

For each real task `j`:

$$
\sum_l y_{jl}=v_j,\qquad\sum_l y_{lj}=v_j.
$$

The source has one outgoing arc and the sink one incoming arc. Set `t_0 = 0`, `t_omega = T`, and for each permitted arc:

$$
t_l\ge t_j+e_j+c_{jl}(t_j+e_j)-M(1-y_{jl}).
$$

Source duration is zero; source transitions encode the actual initial pointing/filter state when known. A sink transition includes only operations required to finish inside the allocation. For example, do not charge a final readout inside twilight unless that is the declared operational requirement.

Positive real-task durations and nonnegative transitions rule out disconnected directed cycles: summing the active time inequalities around a cycle would require a strictly positive duration to be nonpositive. Together with the flow equations, this yields one chronological path. A different routing formulation without these monotone time inequalities needs explicit subtour elimination.

Choose `M` from valid time and transition bounds, not an arbitrary enormous constant. The formulation is a MILP only when transition-time functions and window/footprint choices are fixed or appropriately linearized/discretized. A general continuous time-dependent slew model is not automatically linear.

#### A.5.3 Transition costs and waiting

A declared transition model can include:

$$
c_{jl}(t)=r_j+s_{jl}(t)+\mathbf{1}[b(j)\ne b(l)]f_{jl}+o_{jl}.
$$

Here `r_j` is readout not already included in `e_j`, `s_jl` is slew/settle time, `f_jl` is filter-change time, and `o_jl` is any remaining overhead. Account for each cost exactly once. If readout and slew overlap, use the instrument's concurrency model instead of summing them blindly.

Waiting is allowed by the start-time inequalities. Shorter angular travel alone does not imply earlier completion or higher scientific value. Transition costs can depend on direction and time; symmetry and the triangle inequality must not be assumed without checking the instrument model.

### A.6 Multi-program service and period structure

A pure WF objective could allocate zero time to DH, EX, or temp unless their service is modeled. Therefore the input specification must define which visits/blocks are required, which are optional, and how optional science is valued. The model must not invent equal status, fixed superiority, or new quotas for these programs.

For an initial controlled WF optimization, keep the selected project's DH recipes, eligible recurring EX, and temp policy fixed, or supply explicit lower/upper service bounds. Compare their achieved outcomes as well as WF metrics.

- **DH:** model its required filters, repeated/dithered exposures, cadence, and any fixed allocations as recipe constraints. Distinct exposure rows are not necessarily distinct fields.
- **EX:** use its own coordinates and recipe windows. NEP/M31 need not be forced into the WF lattice.
- **Temp:** include all enabled, in-window project candidates; a named request adds to that pool and resolves duplicate identity according to the request policy. Optional does not mean silently discardable: report every target/filter outcome and omission reason.
- **Night-specific exclusions:** set the relevant task selections to zero for that night. Do not convert a night-specific target exclusion into a universal mathematical rule.

For a bound group `R` in filter `b`, let `z_Rb` select the whole group. If member `m` requires `n_mb` shots:

$$
\sum_{j\in J_{Rmb}}v_j=n_{mb}z_{Rb}\quad\text{for every enabled member }m.
$$

These equations enforce all-or-none completion but **not** consecutiveness. To enforce consecutiveness, either add explicit no-interleaving constraints or contract a validated internal sequence into an atomic routing block. In the latter formulation, map the block's constituent exposures back into visit and footprint variables so they are not counted twice. A block's start window must make every internal exposure feasible at its own offset; the intersection of shifted member windows gives that condition for fixed offsets.

If retaining native periods, temp blocks choose eligible boundaries before or after **either WF or DH**, with real neighboring pointings, filters, and times. When periods move, boundary feasibility and transitions must be recalculated. If a bound group does not fit before a period, an after-period boundary can be considered without splitting the group.

Groups are configurable computational partitions. Replacing 48 groups with 96 changes membership and candidate generation; it should not redefine accepted field history or the coverage objective. A period-constrained model and a fully free route model have different feasible sets and should not be claimed to have the same optimum.

### A.7 Objective functions and explicit tradeoffs

#### A.7.1 Current implementation, accurately stated

For valid complete native candidates that pass the monthly guard, the current cross-candidate ordering is lexicographic:

$$
\max_{\rm lex}\left(K_{\rm critical},\ P_{\rm pair},\ N_{\rm due},\ -\Delta\right).
$$

There is no global route solver or shared-area maximization certificate. Within individual field/filter passes, the current ordering is cadence priority, same-night partner preference, rolling band completion, then spatial preference. A due window outranks older backlog; the final day receives extra priority. The group and pass heuristics do not constitute a global maximization of the tuple above.

A preliminary recent/monthly weighted filter score also exists, but it does not override the completed-schedule monthly guard. Actual selection compares a finite set of schedules generated by the native heuristics.

#### A.7.2 Proposed joint optimization model

With the scientific program requirements fixed, an area-based target is:

$$
\max_{\rm lex}\left(K_{\rm critical},\ A_{ug},\ N_{\rm due},\ N_{\rm all\ bands},\ -\Delta,\ -C_{\rm transition}\right),
$$

subject to all feasibility, eligibility, and monthly constraints above. `N_all bands` counts rolling three-color completion. The positions of that reward and other optional-program rewards are science-policy choices; this ordering is a **proposal**. Operational defaults remain unchanged.

Lexicographic optimization means solve one objective, fix its achieved optimum (or an explicitly permitted tolerance), then optimize the next. Each stage requires a certified optimum for a global lexicographic claim. If the first stage is heuristic rather than solved to optimality, describe the subsequent result as conditional on that heuristic service level.

#### A.7.3 Controlled improvement over a reference plan

For an experiment that must not reduce existing urgent service, record a feasible reference plan's `D_ref` and `K_ref` on the same inputs and impose:

$$
D\ge D_{\rm ref},\qquad K_{\rm critical}\ge K_{\rm ref},
\qquad \Delta\le\Delta_{\max}.
$$

Then maximize `A_ug`, with secondary efficiency/balance objectives. Preserving `K` alone can trade a lost deadline for an extra overdue recovery; the separate `D` floor prevents that substitution. These reference floors are proposed acceptance conditions. Current code does not impose them universally.

If retaining all of these conditions makes the model infeasible, report that fact. Do not relabel a violation as an optimization gain. A Pareto frontier can show the tradeoffs among common area, urgent service, monthly gap, and total unique sky. A lower gap in an alternative unpublished trial does not automatically become the historical guard unless explicitly chosen as an additional experimental constraint.

### A.8 Cross-night planning and uncertainty

For a horizon of nights, use `A_ibn` for historical accepted visits and explicit planned/scenario visit variables for future nights. A strict continuing 4 to 7-night contract for an established, active service obligation can be expressed as:

$$
\sum_{n=t}^{t+3}A_{ibn}\le1,\qquad
\sum_{n=t}^{t+6}A_{ibn}\ge1.
$$

The first prevents visits less than four nights apart; the second prevents a gap longer than seven. Include historical boundary nights and a terminal-service condition, or the horizon boundary can hide violations. First visits and seasonally inactive targets need separately declared activation/deadline rules. The current nightly planner does not solve this horizon model.

These hard constraints can be impossible under weather, seasonal visibility, or insufficient capacity. Soft service then needs explicit deficit variables and reported penalties. For `N` continuously obligated WF fields in three filters, an idealized steady-state lower bound is `3N/7` distinct visits per night on average, even before transitions and other programs. This is only a necessary capacity check. For any time interval, the total required service whose entire allowed window lies inside it cannot exceed the available telescope time.

Replan after importing actual quality outcomes. For scenario `xi`, let `a_j(xi)` indicate whether a selected exposure is accepted; the realized nightly field/filter credit is the logical OR of successful selected exposures in `J_ib`, not the sum of them. Recompute rolling counts from those realized credits. Expected exposure counts cannot simply replace that OR when several exposures serve one field.

A robust or chance-constrained monthly guard needs an explicit uncertainty model. An all-accepted planning guard is not an execution guarantee. In particular, if every exposure can fail and the retained-history gap already exceeds the cap, requiring the cap in every possible outcome is impossible. Lean proofs about deterministic arithmetic do not remove this observational uncertainty.

## Appendix B. Relation to the current implementation

| Model component | Current implementation | Limit or proposed extension |
|---|---|---|
| Accepted visits and monthly state | [wf_balance.py](../wfst_strategy/native_wfst/wf_balance.py) | Complete projections assume successful execution |
| Visibility opportunity and revisit diagnostics | [wf_selection.py](../wfst_strategy/native_wfst/wf_selection.py) | Center-based opportunity screen; final commands still checked |
| Cooldown, due tiers, partner preference, visit budget | [wf_cadence.py](../wfst_strategy/native_wfst/wf_cadence.py) | Local priority rules |
| Filter passes and paired time reservation | [sequence.py](../wfst_strategy/native_wfst/sequence.py) | Equal remaining-time shares are a heuristic |
| Group/period generation | [scheduler.py](../wfst_strategy/native_wfst/scheduler.py) | Existing grouping and period scaffold restrict candidate routes |
| Complete candidate guard and ranking | [wf_guard.py](../wfst_strategy/native_wfst/wf_guard.py) | Evaluates generated candidates; uses shared field count |
| Optional temp recovery | [optional_boundaries.py](../wfst_strategy/native_wfst/optional_boundaries.py) | Boundary-constrained placement |
| Operational entry and policy description | [survey-strategy skill](../skills/survey-strategy/SKILL.md) and [utilities](../skills/survey-strategy/references/utilities.md) | Preserve operator filters, data ownership, and independent trial outputs |

A future solver experiment should fix the same inputs, enumerate validated exposure/block opportunities, solve the selection/coverage subproblem, then incorporate the timed route. Validate expanded commands using the existing visibility and export checks. Independent selection followed by routing requires feasibility feedback. Revise selections whose timed routes are infeasible.

Before claiming improvement, report: per-program/filter exposure counts; distinct WF visits; shared fields and de-duplicated area; day-7 and overdue omissions; actual previous/retained/projected monthly counts; temp omissions and bound-group continuity; overlaps, filter-change violations and visibility failures; and any solver bound, time limit, or feasibility relaxation. Compare the same ledger and the same cadence interval.

## Appendix C. Lean verification: general algebra and certificate logic

The following self-contained Lean 4 block was checked locally using **Lean 4.36.0**, with `Std` only, no Mathlib, no `sorry`, and no custom axioms. Extract it to a temporary file and run:

```sh
lean +leanprover/lean4:v4.36.0 Checks.lean
```

The verified statements are binary pair linearization, paired-count upper bounds, preservation of both range caps, a general deficit-band credit bound, the zero-gap/omitted-band obstruction, the paired-reward complementarity counterexample, and transfer of upper bounds and optimality certificates. The Boolean list represents one entry per field for interpreting the count bounds as distinct pointings; the theorem itself does not validate that catalog convention.

The integer-reward certificate theorem proves an implication from a feasible witness and a valid matching upper bound; it does not construct those witnesses. The compactness/existence and complexity discussions above are mathematical arguments. This file contains no Lean formalization of those arguments. This block does **not** verify astronomical transforms, log associations, the scheduler, quality outcomes, a particular schedule's optimality, or numerical footprint areas. Lean checks the supplied statements and assumptions; it does not establish that real observations satisfy those assumptions.

```lean
import Std

namespace TravellerModel

def bit (b : Bool) : Nat := if b then 1 else 0

theorem pair_linearization (u g p : Bool) :
    (bit p ≤ bit u ∧ bit p ≤ bit g ∧ bit u + bit g ≤ bit p + 1) ↔
      p = (u && g) := by
  cases u <;> cases g <;> cases p <;> decide

def pairedCount (xs : List (Bool × Bool)) : Nat :=
  (xs.map (fun p => bit (p.1 && p.2))).sum

def leftCount (xs : List (Bool × Bool)) : Nat :=
  (xs.map (fun p => bit p.1)).sum

def rightCount (xs : List (Bool × Bool)) : Nat :=
  (xs.map (fun p => bit p.2)).sum

theorem paired_le_left (xs : List (Bool × Bool)) :
    pairedCount xs ≤ leftCount xs := by
  induction xs with
  | nil => simp [pairedCount, leftCount]
  | cons p xs ih =>
    rcases p with ⟨u, g⟩
    cases u <;> cases g <;>
      simp_all [pairedCount, leftCount, bit] <;> omega

theorem paired_le_right (xs : List (Bool × Bool)) :
    pairedCount xs ≤ rightCount xs := by
  induction xs with
  | nil => simp [pairedCount, rightCount]
  | cons p xs ih =>
    rcases p with ⟨u, g⟩
    cases u <;> cases g <;>
      simp_all [pairedCount, rightCount, bit] <;> omega

theorem cap_respects_both (projected previous retained : Nat)
    (h : projected ≤ min previous retained) :
    projected ≤ previous ∧ projected ≤ retained := by
  omega

theorem frozen_band_lower_bound (oldMax frozen newMax newMin cap : Int)
    (hMax : oldMax ≤ newMax) (hMin : newMin ≤ frozen)
    (hCap : newMax - newMin ≤ cap) : oldMax - frozen ≤ cap := by
  omega

-- General lower bound on low-filter visits under a monthly range cap.
theorem required_low_filter_credit (hLow hHigh nLow nHigh cap : Int)
    (h : (hHigh + nHigh) - (hLow + nLow) ≤ cap) :
    hHigh - hLow - cap + nHigh ≤ nLow := by
  omega

theorem omitted_low_filter_infeasible (hLow hHigh cap cLow cHigh : Int)
    (hConflict : cap < hHigh - hLow) (hFrozen : cLow = hLow)
    (hHighBound : hHigh ≤ cHigh) (hGuard : cHigh - cLow ≤ cap) : False := by
  omega

-- If histories are equal and one band is omitted, zero final range freezes all bands.
theorem zero_gap_omitted_band (history nu ng nr : Nat)
    (hOmitted : nr = 0)
    (hUR : history + nu ≤ history + nr)
    (hGR : history + ng ≤ history + nr) :
    nu = 0 ∧ ng = 0 ∧ nr = 0 := by
  omega

-- Adding g has larger marginal reward after u is present.
theorem paired_reward_complementarity :
    bit (false && true) - bit (false && false) <
    bit (true && true) - bit (true && false) := by
  decide

theorem upper_bound_transfer {α : Type} (feasible relaxed : α → Prop)
    (reward : α → Int) (upper : Int)
    (hSubset : ∀ x, feasible x → relaxed x)
    (hUpper : ∀ x, relaxed x → reward x ≤ upper) :
    ∀ x, feasible x → reward x ≤ upper := by
  intro x hx
  exact hUpper x (hSubset x hx)

theorem optimality_certificate {α : Type} (feasible : α → Prop)
    (reward : α → Int) (candidate : α) (upper : Int)
    (hFeasible : feasible candidate)
    (hUpper : ∀ x, feasible x → reward x ≤ upper)
    (hEqual : reward candidate = upper) :
    feasible candidate ∧ (∀ x, feasible x → reward x ≤ reward candidate) := by
  constructor
  · exact hFeasible
  · intro x hx
    rw [hEqual]
    exact hUpper x hx

end TravellerModel

```
