# Parked: recipe serialisation

This branch is the head of #916 (`3173a7af`) as it stood before the landscape solvers were cut down (branch `landscape-910-tight`). Everything here builds and passes its tests at this commit.

## What is parked here

The patch engine's record of how each trajectory was started (its recipe: start time, state, outcome, store, release, rain and its histories, draws, stops), written out for R (`r_recipes`, `r_recipes_data`), read back (`load_recipes()`), and used to run a trajectory again (`replay()`, `run_again()`, `recipe_at()`, the `past` list and the `loaded` flag), together with `finite_patches.R`'s copy of the recipes onto a result.

Of these, only the serialisation is parked. `replay()`, `run_again()`, `recipe_at()` and the `past` list stay on `landscape-910-tight`, because the declared graph's gradient replays each trajectory to sweep it backwards. What is gone from there is `r_recipes`, `r_recipes_data`, `load_recipes()`, the `loaded` flag and the copy onto a finite-patches result.

## What used it

Only the invader ride (`landscape-910-parked-invaders`): `ride_patch()` read a finite-patches result's recipes, possibly from disk, rebuilt the engines and carried invaders through each trajectory. No other R code called `replay()` at this commit; on `landscape-910-tight` the declared graph's gradient does.
