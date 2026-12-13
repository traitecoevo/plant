# Parked: invader fitness and fitness by arrival with a seed store

This branch is the head of #916 (`3173a7af`) as it stood before the landscape solvers were cut down to the declared graph, the emergent graph and independent finite patches (branch `landscape-910-tight`). Everything here builds and passes its tests at this commit.

## What is parked here

- **Invader fitness on a landscape**: `run_mutant()` on a finite-patches run or an emergent graph (`run_mutant_finite()`, `run_mutant_graph()`, `ride_patch()`, `engine_to_ride()`, `check_invader_seed()`), and the engine's `ride()`, which carries invaders through a recorded trajectory, with `DeterministicPatchRunner::invaders_from_state()`.
- **Fitness by arrival when seed is held**: the arrival ledger of finite patches (`arrival_ledger()`, `ledger_*()`, `ledger_ratio()`, `window_output()`), the engine's attribution of seed output by arrival (`attribute()`, `attribution`, `split_seed_output()`, the rain-only and release-only histories), the emergent graph's arrival matrix (`graph_attribute()`, `graph_attribution()`, the store branch of `graph_ratios()`), and the next-generation matrix (`arrival_ratio()`, `dominant_eigenvalue()`). With a store, a resident's or an invader's net reproduction ratio is the dominant eigenvalue of this matrix over the ways seed arrives.
- Tests: the invader and ledger tests in `tests/testthat/test-finite-patches.R` and `test-trajectory-graph.R`.

## What used it

- `run_mutant()` on landscape results, and net reproduction ratios of graphs and finite patches with a seed store.
- Issue #917, add-on B3 (invader fitness under gene flow).
- Issue #921, items 1 and 2: the two solvers disagree on an invader's fitness with a store, and invaders on coupled patches are refused.
- The recipes of `landscape-910-parked-recipes`: the ride replays a trajectory from its recipe.
