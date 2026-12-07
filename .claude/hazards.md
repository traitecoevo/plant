# Hazards — plant

The invariants in this code that a later edit can break without any test failing at once, each with the reason it holds. [agents.md](../agents.md) §11 is the short checklist and points here; [measurements.md](measurements.md) says where the baselines live and how a change is measured.

**The numbers are stable.** Comments may cite "hazard N", so a hazard keeps its number for life. A resolved hazard keeps its slot and says what replaced it; a new one is appended at the end.

## Solver and events

### 1. What "bit-identical" means for a run

A run is bit-identical when its set of stop times and its actions are unchanged. Node introductions are already stop-and-jump events, so a change that adds or moves no stop time and no action must leave every number unchanged, and is checked with `identical()` on raw arrays. Adding an event adds a stop time, which changes the adaptive step sequence and so legitimately moves the trajectory at the solver's tolerance. Say which of the two a change is, so a reviewer does not read an expected movement as a regression.

### 2. The step size is inherited across a leg boundary

odelia's `step_size_last` survives `set_state_from_system()` and every `advance_*` call, so a leg that starts after a discrete change (a pulse, a harvest, an introduction) begins at whatever step the previous quiet leg grew to, up to `ode_step_size_max` (5 years by default). It is what triggers TF24's failures under rainfall pulses (PR #608), and pulses create far more leg boundaries than introductions do. Setting `ode_step_size_max = 0.05` on a pulsed run is a measured guard, not a fix. The same channel means swapping one `advance_*` for another moves every later step, even on an empty ODE system.

### 3. A guard a trial stage can reach must reject the step

`phylloptim::util::infeasible_error` and `odelia::util::DomainError` are siblings, both deriving from `std::runtime_error`, so odelia's step handler cannot see phylloptim's throw: it escapes the step and kills the run. `TF24_Model::solve_leaf()` translates it. Any new call into phylloptim from a rate evaluation has to go through the same translation.

The same holds for plant's own guards on the rate path. A Runge–Kutta trial stage evaluates rates at states the run will never keep, and a stage can carry a newborn to a log density of hundreds or below its stem's terminal segment. A guard such a stage can reach (`Patch::check_finite_ode_state`, `Species`' competition contribution, `TF24_Model::update_leaf_specific_conductance_max`) throws `odelia::util::stop_domain`, which rejects the step so the stepper retries it smaller; written as `util::stop` it kills the run at a state no accepted step would reach, which was the robustness sweep's most common failure. The rule is about which guards, not where they fire: a guard a trial stage can reach is a `DomainError` wherever it fires, and a guard only preparation or an introduction can reach stays a `util::stop`. Where the step cannot shrink the message survives: at the minimum step odelia stops with "Cannot leave an invalid state at t = ...: <message>", and outside a step (at preparation, at an introduction, from R) a `DomainError` reaches R as an error of that class with the message. On a pinned run a row with a recorded step size is taken at that size (`step_by`), so a guard there reaches R as itself; a grid-only row goes through `step_to`, which splits the interval on a `DomainError`, so that run now finishes and a later sweep or replay refuses the split row.

### 4. The event queue is built by a linear scan

`Schedule::entry_at` walks the schedule from the start for every event it places, so building a queue is quadratic in its length. It does not show at the hundreds of entries of a normal run; at the 10^4 to 10^5 events of a long pulsed run it will.

## The reverse sweep

### 5. `Patch::assign_from` must equal a rebind

`Patch::assign_from(from)` must leave the patch equal to `from.rebind<value_type>()` in every member a recording reads, for a `from` built from the same parameters. It does not rebuild the parameters, node schedule or disturbance regime. odelia's sweep holds one active patch and re-seats it at every width through this hook (`AssignsFrom` in odelia's `ode_interface.hpp`); `rebind()` constructs a fresh patch and calls `assign_from`, so a member added to one is added to both. A member that a rate evaluation writes and a rebind would reset, but that `assign_from` leaves alone, gives finite wrong gradients and raises nothing. To check a change, build once with the hook renamed, so odelia falls back to a rebind per width, and compare `stand_gradient()` bit for bit.

Three parts of this are easy to undo by tidying:

- Each species' strategy is re-assigned in `assign_from`, not kept. A TF24 strategy holds a `phylloptim::Leaf` reused across evaluations; a rebind copies the passive strategy's, and so does `assign_from`.
- The environment is rebound afresh, so no cache a previous width's evaluations left (TF24's soil-potential and driver memos, the clamp counters) reaches the next.
- `Patch::rebind()` copies every `Parameters` field that `validate()` reads, the fitness-window fields included, or the rebound patch runs a different regime with nothing raised.

### 6. The light spline's coefficients are double at every scalar

odelia's `hermite_spline` keeps its span coefficients in double, so a read at an active scalar is the passive read with the knot data's partials attached. Hand the spline its knot vectors by `std::move`: a copy is a recorded statement per knot.

### 7. plant compiles odelia's tape layout

`XAD_REDUCED_MEMORY` is set in odelia's vendored `Config.hpp`, and plant compiles odelia's tape layout into its own objects. plant must be built against the odelia it links, which the `==` pin in `LinkingTo` enforces.

### 8. Four things tried on the sweep's cost and decided against

Each looks like a win and is not; try one again only with a new reason:

- Moving stage states into the System (about 1% in a spike). XAD's move leaves the value and drops the slot, so a System that reads an iterator entry twice gets a value with no derivative and nothing reports it.
- Field-reduction rows (2% at one metric, 6% at five). They are a second copy of `Species::field_splits_nodes` and `CanopyShape::Q_and_q` that must agree with the first bit for bit.
- Building the excluded field only below the boundary node (1%). It threads a parameter through `Patch`, three environments and `ResourceSpline`.
- A Gram–Schmidt basis of output adjoints. The only dependence seen is one row proportional to another, which `adjoint_multiples` catches in a pairwise test.

## Soil water

### 9. The inter-layer cascade is free drainage, and has no internode distance

The flux from layer `i` into layer `i+1` is the donor's free drainage `K(theta_i)`, Darcy's `q = -K(dpsi/dz + 1)` with the matric gradient dropped, less what a nearly full receiver refuses (hazard 12). Neither part carries an internode distance, so unequal layer widths need nothing rescaled, and mass conservation `sum(dz[i] * dtheta_i/dt) = infiltration - drainage - uptake` is exact at any width distribution (`test-tf24-water-budget.R`, on four graded profiles). `water_flux[i]` is the flux out of the base of layer `i` as accepted by the layer below, not `K(theta_i)`. If a capillary or diffusive flux is added, as soil evaporation will want, its distance is `z_mid[i+1] - z_mid[i]`, not `dz[i]`, and the interfacial conductivity is a distance-weighted harmonic or geometric mean of the two cells. The two distances agree only for equal layers, so a uniform-profile budget test passes on the mistake and the graded one does not.

### 10. The root network reads the layer widths as differences of `z`

- `TF24_Model` passes `phylloptim::layer_thicknesses(z)` to the root network, at both call sites (the rate evaluation reads the copy `TF24_Environment` computes once when its geometry is set, `z_thickness`; the gradient path takes it from the leaf's own profile), and must not switch to `environment.dz`: on the default 1.5 m over 5 layers, layers 3 to 5 differ from `depth / n` in the last bit, so the switch moves every TF24 number. Make it at the next rebaseline.
- Both geometry setters build `z` as the running sum of the widths, so the same widths give the same `z`, and with it `z_mid` and `z_thickness`, whichever setter took them (`test-environment-TF24.R` holds `z` and `z_mid` identical over a sweep of equal-layer columns). `z` feeds `Q()` and the gravitational head, so a setter that builds it another way, as `(i + 1) * depth / n` for one, makes TF24's numbers depend on the route. Under `set_soil_number_of_depths` the `depth` field stays the total the caller stated, which `z.back()` reaches only to rounding; the environment recipe keeps it for that reason.

### 11. A thin wet layer has a stiffness floor

Layer widths are validated for being finite, positive and not thinner with depth; nothing bounds how thin the top layer may be. The cascade's diagonal `K'(theta)/dz` grows as the layer thins and as it wets: at 0.99 θ_sat it is 1.8e4 yr⁻¹ at the default 0.30 m (stable step 1.1e-4 yr) and 2.6e5 yr⁻¹ at 0.02 m (7.6e-6 yr, about 4 minutes); at 0.5 θ_sat and 0.02 m it is 8.5. So the hazard is the post-rain transient. `Control()$ode_step_size_min` is 1e-6 yr, which the stable step reaches at a layer of about 2.6 mm; below that the controller cannot be stable at all, which is a hard floor on layer thickness in this model. `soil_widths_graded()`'s documentation (now in `fieldtrial`) carries the same warning. A thin top layer also shifts runoff: infiltration keys off layer 0 alone, through `(theta_0/theta_sat)^b_infil`, and `a_infil` and `b_infil` were calibrated against a 30 cm surface layer, so a thinner layer 0 saturates sooner in a pulse and sheds more.

### 12. Saturation is a barrier the balance keeps, through the receiver's refusal

A layer takes of its supply from above `supply - w (supply - smooth_min(supply, out))`, with `w` its saturated share, `(theta / theta_sat)^16` bounded smoothly above, and `out` what the layer passes on below (`TF24_Environment::accepted_inflow`). At saturation its inflow is at most its outflow, so its rate is not positive while its roots draw on it or leave it alone; above saturation `w > 1` pushes it back. What a layer refuses stays above it, and at the surface is runoff (`sum_rainfall - sum_infiltration - sum_pulse_runoff`), so the budget closes. Five things hold this up:

- **The fluxes are found from the bottom up.** `out` is the flux the layer below actually accepts, not the layer's own `K(theta)`. Comparing the supply with the receiver's own drainage instead overfills a layer above a full one: tried, a middle layer reached 4 against 0.428.
- **The smooth minimum never exceeds the smaller argument**, which is what makes the inflow at saturation at most the outflow. A smooth minimum that can overshoot (a hyperbola with an additive width) breaks the barrier, and one that can go negative for widely separated arguments pumps water upward. Where the smaller argument is not positive (an overfilled stage below turned the outflow upward) it is that argument exactly: the p-norm form lies above a negative argument. Over 20,000 random states (random K_sat profiles, rain and `a_infil`, one to three layers set full, the rest up to 1.3 times saturation), it gave 3,415 of 39,930 full layers a positive rate, up to 2e4 /yr; taking the argument exactly, none exceeds rounding (1.5e-12). Conductivities span ~25 orders of magnitude, so it is evaluated from the larger argument. Its sharpness is kept low (`inflow_limit_sharpness`, 4): a draining column's interfaces sit where its two arguments are equal, its sharpest point, and at 16 a pinned-step central difference in `lma` (`test-tf24-pulse-gradient.R`'s 2 mm stand, a relative step of 1e-5) carried 50 times the truncation error it does at 4, 5e-6 off the sweep, while the default stand moved by 2e-4. The price of a gentle minimum is a shortfall of up to 16% where the supply equals the outflow, weighted by `w`: a uniform column that never fills but sits wet, under rain near its K_sat, sheds a little more. Uniform K_sat, rain 1 m/yr, a 2-year default stand, runoff over rain against free drainage alone: 0.0730 to 0.0740 at K_sat 163, 0.336 to 0.352 at 5, 0.542 to 0.572 at 1.2.
- **The conductivity continues along its tangent above saturation** (`TF24_Environment::conductivity`), where it used to be held at K_sat. A perched layer sits about 1e-10 below saturation and its stages cross it all the time; held flat, the curve's slope jumped from `(2 n_psi + 3) K_sat / theta_sat` to zero exactly there (1578 conductivity clamps counted in 927 steps on the saturated-column gradient test's stand; continued along the tangent, the stand takes 883). The tangent is linear, so it cannot blow up a stage either.
- **The weight is bounded above saturation** (by `inflow_refusal_bound`), and exactly 1 at it. Unbounded, an explicit stage far above saturation weighs the refusal by `theta^16`, each later stage grows by that power, and a TF24w column under rain pulses and fast mixing overflowed to NaN, which phylloptim's `set_physiology` refuses with an error the stepper cannot reject (hazard 3).
- **The weight's exponent (`inflow_refusal_exponent`, 16) trades a column's fidelity against a perched layer's stiffness.** A flatter weight refuses water a layer has room for; a steeper one stiffens a layer held full above a slower one, about `b (supply - out) / (theta_sat dz)`, beside the soil's own `K'(theta_sat) / dz`. Measured at a smooth-minimum sharpness of 4, on the default TF24 stand (5 years, rain 1 m/yr) and on a column whose K_sat falls to 0.5 m/yr at the base (10 years):

  | exponent | default stand: offspring vs free drainage | runoff | perched column, steps under `Control()` | under `control_tf24()` | perched offspring |
  |---|---|---|---|---|---|
  | 8 (`b_infil`, the surface curve) | -3.1% | +27% | 6409 | 619 | 0.2694 |
  | 16 | -0.05% | +1.5% | 12812 | 688 | 0.2756 |
  | 32 | -3e-6 | 0 | 23269 | 1612 | 0.2757 |

  At 16 the perched outcome no longer depends on the exponent. `control_tf24()` substeps the soil, which is what keeps a perched column cheap.

The one inflow not limited is water the roots release into a layer (a negative uptake): released into a full layer it overfills it, and `Patch::ode_state_valid` stops the run, naming the layer. Error control can also carry a step past saturation; the same check rejects it and the step is retried smaller.

Do not change the soil physics to fix a pulse failure. What kills a pulsed run is an inherited step (hazard 2) or an exception thrown where the stepper cannot reject it (hazard 3); PR #608 has the measurements. Clamps in the water balance were measured and do not help a pulsed run (5 of 40 failing seeds became 4 of 40), and a θ ≤ θ_sat clamp in `psi_from_soil_moist` would hide an overfilled layer rather than prevent it. What the pulse feature did need, a cap on the pulse jump at free capacity with the excess to runoff, is in `TF24_Environment`.

## The continuous patch

### 13. A cohort leaves the integrated set only by passing the absorbing height

Each species has one top cohort pinned at the height where its strategy allocates 1 − ε of its maximum to reproduction (`Control$absorb_epsilon`). At every introduction instant a live cohort that has reached that height moves its share of every trapezium into the top cohort and stays in the node list as a frozen zero-density grid point. There is deliberately no survival floor, for any cohort, scored ones included: retiring a cohort discards the biomass old trees still hold. The cost is accepted: on the pulsed TF24 stand at b*, 65 of 101 window cohorts are still integrated at year 350, which makes the window run 2.5 times what it cost under a floor.

### 14. The top layer's limits

- The layer is birth-date coordinate only, and is refused on the height coordinate.
- The reverse sweep differentiates the layer because absorption runs inside the insertion map it transposes (`Patch::apply_insertion`), at the sweep's scalar. So everything an absorbed cohort carries into the layer, and the height the layer is pinned at (`asymptotic_height()`, from `hmat` and `a_f2`), must stay at the strategy's scalar. A `to_passive` there drops a column's dependence and leaves every number finite. `test-absorb.R` referees `hmat`, `a_f2` and `S_D` for this reason.
- With the layer on, the sweep refuses a harvest or climate extreme that reached any cohort (`require_transposable_events`). Unlike a node, which carries log density, the layer carries its density and weights as they are, so an event scales them, and the sweep crosses an event as the identity. An event at an introduction instant also falls between the recorded state and the absorption the sweep replays from it. Measured across a harvest on the layer: `S_D`'s fitness column 17% off, every number finite. To lift the refusal, the event's scaling has to be transposed, and absorption has to be replayed from the state after the event.
- Refining the schedule with the layer on is refused, because `refine_schedule` pairs per-node errors with schedule times.
- The absorbing height is a selection on state. The sweep holds it as the run chose it. A trait perturbation that changes which cohorts merge makes a pinned-step finite difference disagree with the sweep at that kink, so a referee must check that both of its runs absorbed the same cohorts.
- The layer also makes the canopy top a `max()`. `height_max()` is the larger of the layer's height and the tallest live cohort's, and a cohort growing through the absorbing height between two introductions switches it, so the light field's knots follow a different height from that stage on. The sweep differentiates the branch the run took. A difference whose step moves the switch past a stage straddles a kink that its absorption record does not show: on the resumed FF16 stand in `test-absorb.R`, a relative step of 1e-5 in `hmat` put the net reproduction ratio 6e-5 off the sweep, and 1e-6 agreed to 1e-7. Shrink the step until the difference stops moving before reading a disagreement as a gradient error.
- A younger TF24 cohort can overtake an older one (the reserve gate). Absorption reads each cohort's own height, so the younger goes first and the older when it arrives.
- A spent layer is emptied, not left subnormal: at each introduction instant a density or weight below the smallest normal double is put to zero, keeping the seeds it accrued. Left alone, a decay step at the bottom of the subnormal range rounds back to where it started, and the layer pinned `height_max` and the light field's knots at the absorbing height. Anything that changes how the layer decays has to keep that.
- A cohort born with no density is frozen at birth, so a species at birth rate zero would read zero per-capita output; `Patch::push_nodes` refuses it wherever the regime weights the cohort.
- R-side integrals (`integrate_over_size_distribution()`, `tidy_species()`, `tidy_patch()`) see the nodes only; `tidy_species()` warns when the layer carries density. Read the layer from `species$top_layer` or the snapshots' `top_density`.

### 15. Long runs and resumes

- A resumed run is not bit-identical to a straight one at the seam; say so beside any number that crosses one.
- A resume with no introductions left stops where it starts, because the deterministic runner's `$complete` counts schedule entries. It is refused when the run begins; keep at least one introduction ahead of a resume.
- `make_initial_state()` on the birth-date coordinate stamps every node at time 0 and is refused for more than one node per species; it is not the resume entry point.
- `history` under `collect` is a Patch copy per leg; never turn it on for a long run.
- An invader must stop wherever the residents' run stopped. A pulse leaves the rates stale until the runner re-reads the system at its stop, so an invader that stepped through one began its next step from rates taken before it, and a copy of a pulsed TF24 resident scored 36% low. `run_mutant()` therefore gives invaders every action of the residents' run; a filter on event types there brings that back.
- A species' first cohort takes establishment only from its birth on (`Species`' open interval), while a later cohort's cell reaches back to the cohort before. An invader's first cohort therefore differs from the residents' cohort of the same date unless the residents' is also their first. `run_mutant()` refuses a window that weights it; a resume is one way to get there, an invader schedule that starts at the window is another.
- The introduction grid can make a fixed point a periodic orbit: between introductions the field swings (1.8% in held R for FF16 at b* with a cohort a year), and a field held at an introduction is the top of the swing. `fixed_point_fitness()` checks: it resumes a copy of the resident to mid-interval and warns when an invader's R moves by more than `grid_tol` (1e-3). The copy resumes, so it needs the resident stopped on arrival at an introduction (`run_to()`); a finished run is warned of as unchecked. `run_to()` alone cannot see the swing: it reads every schedule at the same phase.

## TF24 variants

### 16. TF24t

- `TF24t_Model::rebind` is deleted and must stay deleted until TF24t has a derivative of its own. The inherited one returns a `TF24_Model<U>`, so it would rebind a TF24t patch as a TF24 patch: no thermal states, no damage, every number finite.
- The thermal parameters are top-level strategy fields, not `TF24_Pars`, as TF24f's are. A trait matrix reaches them as numeric top-level fields (`generate_strategy` assigns them beside `pars`), and because they are outside `pars` the drift guard snapshots them only through the explicit `top_level_science` list in `test-model-version.R`: a new thermal parameter must be added there.
- TF24t refuses the DeepCrown shading model: the leaf's damage rates are read at its leaf temperature after the crown loop, which under DeepCrown would be the last node's.
- At non-damaging settings a rate evaluation is bit-identical to TF24 with `pars$use_energy_balance = 1` (alpha = 0, k_i = 0, topt_offset = 0, all costs 0).
- The leaf's damage rates are per day; TF24t multiplies them by `DAYS_PER_YEAR = 365.25` for the yearly ODE clock, except leaf turnover and growth dilution, which are already per year.
- `Individual$set_initial_states` must run before a TF24t plant is grown with `run(individual, ...)`. The growers do not seed, and an unseeded storage pool starts empty, where a plant losing carbon has every step refused.

### 17. Flexible allometry (TF24's leaf and sapwood states)

- Height's monotonicity holds by construction: `dh/dt` is a product of non-negative factors. It has to stay structural, because the solver cannot check it.
- Every expression in the carbon-to-growth and carbon-to-mortality maps must be smooth: no `min`, `max` or `?:`. Shape the flow so bounds follow from its form, as the storage rate in `TF24_Model::compute_rates` does.
- `competition_effect` is load-bearing. `compute_rates` never calls `area_leaf`; it reads the aux written only by `update_dependent_aux`, so an allometry change not routed through that function passes every test that calls `area_leaf` directly.
- `Individual::set_ode_state` refreshes aux per slot, in slot order, so an aux that depends on several states sees the old value of any later slot when an earlier one fires. TF24's `update_dependent_aux` therefore recomputes the carried leaf area, in full, on both the height slot and the leaf-departure slot; whichever fires last leaves it consistent. Keep any such aux a full recomputation on every slot it depends on.
- The allocation derivatives are differentiated by hand and move together: `dmass_sapwood_darea_leaf` carries an `(a_l2 + 1)` factor that is the product rule against `H(A)`, `dmass_bark_darea_leaf` inherits it, and `darea_leaf_dmass_live` is their reciprocal sum. With the Huber profile on (`theta_c != 0`) the sapwood term is `rho * theta_tip * exp(psi) * (V + a_l2 * H * eta_c * m)`; `test-tf24-stem-hydraulics.R` checks it against a tangent derivative of the mass, which is the only thing that fails if the two drift apart.
- The Huber profile switches at the terminal segment, `H * eta_c = L_tip`, on a passive test of the height: below it the plant is all terminal segment and uniform. The stem's masses and the slope of its volume are continuous there, but the basal factor `m(H)`, and with it the basal areas, has a kink. It lies below any seed height at the defaults (about 2.3 cm), and the rate path refuses heights below the segment whenever `beta != 0`; a configuration that grew plants through it would need a smooth switch.
- On a uniform stem (`theta_c == 0`) every structural function returns the uniform stem's own expression, bit for bit, and an active scalar attaches the `theta_c` column by hand as `theta_c * (d/dtheta_c at 0)`. Do not route the uniform case through the general closed forms: they reach the limit only to rounding, which moves every TF24 number, and `effective_path_length` returns a value that does not read its exponent there.
- Canopy shape stays `Q(z/height)`, so a smaller leaf area at unchanged height is a sparser crown of the same depth, not a shallower one.
- `set_initial_states` is not virtual; TF24f must keep chaining to the base, or the leaf-area seed is silently dropped.
- Height crossings are routine on the height coordinate once leaf area is free; `scale_node_densities` selects by height, and the competition reduction runs over the abscissa set rather than the node list so a crossing cannot give it a negative width (`test-canopy-methods.R`'s permutation test).
- `test-model-version.R` snapshots only `pars` and `control` defaults, so adding a state without a parameter passes it. Bumping `scientific_version` for that is review discipline.
- The six flexible-allometry parameters carry no gradient column (they are `undifferentiable`): at `a_pl0 = 0` four of them multiply zero, and a zero column reads as an answer. A gradient taken with `a_sw > 0` is refused, because the sapwood sensitivity is a finite difference through two further leaf solves that carry no rows.
- The replacement gate's logistic has two branches by the sign of its exponent. A healthy plant sits tens of gate widths above the centre, where `1/(1 + e^x)` overflows: the value survives, its derivative is `inf/inf`, and a NaN partial times `a_pl0 = 0` is still NaN.
- The tracked return is seeded at birth only when `a_pl0 > 0`; it reaches no rate otherwise, and seeding costs a leaf solve per birth.
- `set_initial_states` seats a newborn (it rewrites the seed's height), so it cannot seed reserves at an arbitrary size. Tests use `tf24_seat()` in `tests/testthat/helper-tf24-seat.R`.

### 17b. TF24w's cached column potentials

- The strategy object is shared by every cohort, and it caches the soil potentials of one column (`psi_soil_own_`) for the leaf solve to read through `soil_water_potential_for_leaf`. Every call that reaches a leaf solve must fill them first from the column it means: `compute_rates` from the cohort's water states, and `establishment_probability` and `set_initial_states` from the newborn's column. A new path to a leaf solve that skips this reads whichever column was filled last, with no error unless the cache is still empty.

## Adding a state

### 18. A state held at zero error loosens every run's tolerance

odelia's step rule reads the error as an RMS over every state. A state that is inert at the defaults (zero error every step) dilutes that mean, so adding one loosens the effective tolerance of every run that carries it, and default runs move inside the ODE tolerance though nothing they compute changed. For TF24's three allometry states the movement is 2e-7 on the default-run baseline and 1.1e-5 on a substepped-soil stand. Expect it, measure it, and say so in the PR; it is not a bug in the new state.

## Cohorts rated on threads

### 19. What a cohort's rate evaluation may write

With `run(threads = )` above 1, `Patch::rate_cohorts_on_workers` rates a patch's cohorts on several threads, each cohort on a worker's copy of its species' strategy, and brings back what the copies counted and recorded so that the run is the run on one thread to the last bit. That holds only while five things stay true, and none of them fails a build.

- **Everything a cohort's rate evaluation writes is the cohort's own, or the worker copy's, or one of the shared things listed here.** New scratch on a strategy is safe, because the copy has its own. A new tally or cache on the environment, a new `shared_ptr` member of a strategy, a static or a global is shared by every worker. The shared things today are the leaf-point record (`leaf_points`, gathered per worker and stored in cohort order by `merge_worker_records`), the strategy's tallies (`clamps.forward`, `operating_point_counts` and the leaf's clamp counts, added back by `fold_worker`), the environment's and the light field's clamp tallies (counted per worker through `util::current_worker()`), and the environment's two values filled on first read, the soil potentials and the driver memo (filled under `cache_fill_`). A new one joins the fold, the worker's context or the guarded fills, and `test-cohort-workers.R` gains the comparison that reads it. A worker copy also shares `clamps.differentiated`, `curvature_margin` and `recorded_refusal` with the strategy, which is safe only because every writer of those is on the active-scalar path, where cohorts are never rated on workers. TF24f, TF24t and TF24w inherit `rates_cohorts_on_workers` from TF24, so a member added to a subclass is rated on workers without saying so.
- **What a cohort's evaluation leaves on a strategy depends on that cohort alone.** A memo keyed on a value must return on a hit exactly what a miss computes, and nothing may carry from one cohort's solve into the next one's numbers. The tests deal cohorts over three copies in reverse order on one thread, which is where a dependence shows without a race to hide it.
- **Nothing on a worker thread calls R.** `util::stop()` and `util::check_length()` throw a plain `std::runtime_error` on a worker, because `Rcpp::stop`'s exception takes a stack trace through state that belongs to R's thread. A worker's error ends the attempt: the patch drops what the workers did and rates the stand again in the plain loop, which raises the error as a run on one thread does. So a new `Rcpp::stop`, `Rcpp::warning`, `Rprintf` or interrupt check reached from `Model::compute_rates` is a crash that appears only with threads.
- **A worker computes at the calling thread's floating-point settings.** A thread does not start with the settings of the thread that hands it work, and the threads are a pool's. `src/parallel.cpp` sets each worker to the caller's rounding and x87 precision for as long as it runs a range, and puts its own back. Without that, Windows rated a cohort to different last digits on a worker than on the caller (about 1e-13 relative), and a run's result depended on its thread count. Anything else that runs work on another thread has to do the same.
- **Both paths rate a cohort through `Node::compute_rates`, which is never inlined.** Where a compiler contracts a multiply and an add (GCC on aarch64), two inlined copies of the arithmetic could round differently.

The worker copies are assigned from the live strategy at every evaluation and are not kept, because trait differences write parameters into the live strategy between evaluations. A cohort is rated on workers only at `double`: an active scalar records onto one tape. The threads are RcppParallel's and are named in one file, `src/parallel.cpp`, behind `plant/parallel.h`; a process forked from the one that loaded them rates on one thread, since TBB's threads do not survive a fork.

## Patches on threads, and patches extended

### 20. What a runner built or advanced off R's thread may do

`PatchEngine::advance_together()` runs each patch's extension, `run_to()` and census on a thread that is not R's (`PatchEngine::advance_on`, through `DeterministicPatchRunner::run_to_off_main_thread`), and `PatchEngine::start_together()` builds, seats and censuses a runner there (`begin_off_main_thread`), where hazard 19 covers only a cohort's rate evaluation. It holds while five things stay true, and none of them fails a build.

- **Nothing a construction or a run reaches calls R.** The thread holds a `util::worker_context`, so `util::stop()` and `util::check_length()` throw a plain exception, which comes back as a message; odelia's `util::stop()` always throws plainly. `Rcpp::stop`, `Rcpp::warning`, `util::warning`, an interrupt check, an R allocation or R's own maths reached from a constructor, `Parameters::validate()`, `prepare_strategy()`, `Patch::reset()`, a step, an introduction, an event or the census is a crash that appears only on patch threads. Every Rcpp object in the model, environment and community headers is made in an R accessor (`recipe()`, `set_recipe()`, the `r_*` getters), which construction does not reach. R's gamma function is reached only through `Weibull_Disturbance_Regime`, which `Parameters::validate()` builds only under the `"patch_age"` weighting, and a patch engine refuses any weighting but `"none"`. The deterministic runner draws no random numbers, since a landscape's transition times are drawn in R. A new call of that kind joins the refusal or is moved to R's thread.
- **The parameters a thread copies carry no R object.** `Parameters::hyperpar` holds the trade-off closure in an `RObjectHandle`, which calls `R_PreserveObject` on every copy and `R_ReleaseObject` on every destruction, and building a runner copies its parameters into the runner, its patch and its solver. No run reads the closure, so a patch engine builds every runner from parameters with it cleared and gives it back (`DeterministicPatchRunner::set_hyperpar`, `PatchEngine::r_parameters`) only on the copies it hands to R, where `stand_gradient()` reads it. A runner whose parameters do hold it copies the patch into `history` when it collects, so `refusal_off_main_thread()` refuses `collect` there. A new R object on `Parameters`, a strategy or an environment (an Rcpp member, an `RObjectHandle`, a closure) makes every copy call R, and must be cleared the same way or kept off these threads.
- **Runners share nothing that a run writes.** Each engine's runner is built from its own copy of the engine's parameters and environment, so two runners never share a strategy, an environment or a cache; an engine is listed once. A start point's state and the seed rain its cohorts were born under are read from their source on R's thread before any build starts, so no source is read while another engine is being built.
- **The cohort loop runs plain on such a thread.** `rate_cohorts_on_workers` sets the thread's worker context back to null on leaving a range, and a pool can run a range on the thread that asked for it, so nested cohort workers would leave this thread calling R. The runner's `threads` is set to 1 for the call and restored after.
- **Clamp tallies come back.** With a worker context set, the environment and its light field count their clamps into it; `run_to_off_main_thread` adds the counts back to the live patch and to `$patch` when the call ends, so a tally reads what the run on R's thread leaves. A construction step or a census that counts a clamp into the engine's own worker context is refused, since nothing folds that one back. A new tally counted through `util::current_worker()` joins a fold.

`test-advance-together.R` holds every thread count to what the engines give one at a time, for FF16, K93 and TF24, bit for bit. A change here is checked by running that file on a build with `-fsanitize=thread -DPLANT_PARALLEL_STD_THREADS` (measurements.md), which should give no ThreadSanitizer report.

### 21. An appended birth rate is read before everything else

`DeterministicPatchRunner::extend()` writes a piecewise-constant, left-continuous birth rate onto the strategies the species run (`Model::birth_rate_appended_from`, `_to`, `birth_rate_appended`), and every model's `birth_rate_at()` reads it first, so every reader of the birth rate sees it: the inflow condition at each rate evaluation, the cohort an introduction pushes, the insertion map a replay applies, offspring production, the top layer's birth weight and the zero-rate refusal at an introduction. Three things keep it right.

- **A segment starts no earlier than the time the patch has read up to**, which is the solver's time or the live patch's, a leg's final stage being able to leave the patch an ulp past it. Left-continuity is what lets a segment start at the current time: it changes the rate only after it, so an extended run is the run given the whole rate up front, bit for bit (`test-patch-extension.R`). A right-continuous segment set at the current time would change the rate the patch read at the end of the last leg, where the boundary node the next introduction pushes was formed.
- **It lives on the strategy objects the species hold**, which the runner's patch and the solver's share and a reset keeps, and not on the parameters' copies, which R sees and a rebuild starts from. So `run()` repeats an extended run, and `run_mutant()`, which replaces the species, drops it. It is not a field R sees.
- **A rebind carries it** (`assign_from` in FF16 and TF24, hazard 5). Without that line the sweep's rebound patch would read the rate before the appended stretch, and a gradient of an extended run would be finite and wrong.
