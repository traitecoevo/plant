# trajectory-graph-910

A prototype solver for a state-and-trajectory model, in R over plant's existing interface. For [#910](https://github.com/traitecoevo/plant/issues/910), the time-domain counterpart of [#427](https://github.com/traitecoevo/plant/issues/427). `design-note.md` gives the reasoning.

**None of this has been run.** It was drafted on 3 December 2026 by Claude from a reading of plant `develop` at d3426cb (30 Nov 2026), in a session where R could not be installed. Treat it as a design written in code.

## Files

| File | What |
|---|---|
| `trajectory_graph.R` | the solver: events, one edge, hazards and survival, the breadth-first build, the linear solve, a damped seed-rain iteration |
| `check_weibull.R` | step 1 of the test ladder: one node with plant's Weibull hazard, against plant's own patch-age result |
| `example_surface_fire.R` | step 2: a canopy fire that resets and a surface fire that spares tall plants |

Run the check first, from this folder: `Rscript check_weibull.R`. If it does not agree to about 1e-3, nothing after it means anything.

## How it solves

1. Run the edge from a node as one ordinary patch run with `fitness_weighting = "none"`, recording every step.
2. Evaluate each event's hazard on the recorded steps; survival along the edge follows.
3. An event that forgets sends its flow to the root. One that does not is fired at `K` steps, chosen as equal shares of its firing density; the state is exported at each and the event applied.
4. A child merges into an existing node if its descriptor is close, or if it is too deep or too light; otherwise it becomes a node and its edge is run.
5. Solve the inflows (one eigenvector), then patch mass and seed output per edge.
6. Repeat with the seed rain updated until it stops changing.

## Checked by reading the source

- A resumed run takes its events from the exported state, and refuses a scenario with events of its own (`resume_scenario()` in `R/run.R`). So an event is added to `state$events` before `run(from = )`.
- The deterministic solver refuses a harvest fraction of 1 (`require_partial_harvests()` in `src/events.cpp`); 0.999 is allowed.
- A harvest lowers a cohort's log density and raises its `mortality` state by the same amount (`scale_node_densities()` in `patch.h`), so seed produced after the event is reduced with the cohort.
- `fitness_weighting = "none"` gives density 1 and survival 1 (`no_disturbance.h`), so cumulative offspring production is unweighted.
- `export_patch_state(x, step = )` takes a step of a run recorded with `record = "steps"`.
- `Patch` exposes `time`, `height_max`, `species` and `offspring_production` to R; `Species` exposes `height_max` (`inst/RcppR6_classes.yml`).

## Assumed, to check on the first run

- That each element of `solver$history` is a patch whose `offspring_production` is the cumulative total at that step.
- That an event added at exactly `state$time` is applied at the start of the resumed run and not dropped.
- That a resumed run's history starts at the export time, so step indices line up with the census.
- That the recorded steps are fine enough for the hazards; `tg_solve()` warns when a row of `P` is far from one.
- Whether plant's reported `offspring_production` includes establishment in the same way on both sides of the Weibull check.

## Known limits of this version

- Merging is at nodes only, on a descriptor the event supplies (tallest survivor per species). Edges do not yet join other edges partway.
- No invaders: residents only.
- One environment; no node distributions beyond those the firing ages produce.
- The seed-rain iteration is a plain damped fixed point.
