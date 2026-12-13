# Parked: coupled lockstep patches, patches on threads, and the appended birth rate

This branch is the head of #916 (`3173a7af`) as it stood before the landscape solvers were cut down to the declared graph, the emergent graph and independent finite patches (branch `landscape-910-tight`). Everything here builds and passes its tests at this commit. Nothing on this branch is on the tightened branch.

## What is parked here

- **Coupled lockstep patches** (`R/finite_patches_coupled.R`): finite patches that run in lockstep and pool their dispersed seed at a fixed exchange interval, the soil bank (`bank_lifetime`), seed landing between patches (`coupled_landing()`, `coupled_rain()`), transition spread between patches (`spread_transitions()`), the transition-flow checks in `R/run_landscape.R` and `lattice_transition()` in `R/landscape_lattice.R`. Under a closed seed rain, finite patches ran through this loop. Tests: `tests/testthat/test-finite-patches-coupled.R`.
- **Patches advanced together on threads** (`PatchEngine::advance_together()`, `seed_accounts()`, the threaded bodies of `start_together()` and `advance_each()`, `DeterministicPatchRunner::run_to_off_main_thread()`, `run_as_worker()`, `refusal_off_main_thread()`, the clamp-tally fold and the hyperpar clearing). Hazard 20 in `.claude/hazards.md` states the rules. The emergent graph also used these to run its trajectories on several threads (`trajectory_graph(patch_threads = )`), bit for bit as on one. Tests: `tests/testthat/test-advance-together.R`.
- **The appended birth rate** (#911): `PatchEngine::extend()`, `DeterministicPatchRunner::extend()`, `Schedule::extend()` and `stops_at()`, `Model::birth_rate_appended_*` read first by every model's `birth_rate_at()` and carried by `assign_from()`, and `util::segment_at()`. Only `advance_together()` used it. Hazard 21 states the rules. Tests: `tests/testthat/test-patch-extension.R`.

## What used it

- Finite patches under `seed_coupling(closed = TRUE)` (the default), and the manuscript's scripts `lockstep_*.R`, `stage5*.R` and `ensemble_fixed_point.R`.
- Issue #917 (gene flow along a gradient): routes A and B build on the coupled loop, `coupled_landing()`, `check_coupled()` and offspring flows between patches.
- Issue #918 (regional runs): the engine, which stays on the tightened branch, and later seed exchange between cohorts of patches, which needs the coupled loop.
- Closed seed coupling for the declared graph solved forward in time would need a rain computed as the march proceeds; the appended birth rate is one way to feed it to a running trajectory.
