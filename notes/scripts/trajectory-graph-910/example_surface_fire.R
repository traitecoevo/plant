## Step 2 of the test ladder (plant#910): one event that does not forget.
## Two kinds of fire in a two-species FF16 stand:
##   canopy fire   kills everything; the patch returns to bare ground
##   surface fire  kills plants under 5 m; taller ones stand
## A surface fire early in a stand's life is a reset. Later it clears the
## understorey under a surviving canopy. Where that changes is the fork, and
## the graph finds it from the stand's height, not from an age it is given.
##
## NOT YET RUN (see trajectory_graph.R). Parameter values are placeholders
## chosen to make both events common; they describe no real forest.

library(plant)
source("trajectory_graph.R")

make_p <- function(birth_rate) {
  p <- default_parameters("FF16", quiet = TRUE)
  p$max_patch_lifetime <- 150
  add_strategies(p, trait_matrix(c(0.0825, 0.2), "lma"), birth_rate = birth_rate)
}

events <- list(
  tg_event("canopy fire", hazard = function(census) rep(1 / 80, nrow(census))),
  tg_fire_below("surface fire", hazard = function(census) rep(1 / 25, nrow(census)),
                height = 5)
)

## At fixed seed rain: the graph, its occupancy and its transition matrix.
g <- tg_build(make_p(c(20, 20)), events, K = 6, max_depth = 1, merge_tol = 1)
print(g)
print(round(g$P, 3))
print(g$flows)

## Closing the seed rain (slow: one graph per iteration).
## eq <- tg_equilibrium(make_p, events, birth_rate = c(20, 20), K = 6, merge_tol = 1)
## print(eq)

## Things to look at once it runs:
## - the descriptors of the surface-fire children against firing age: where
##   they step from 0 (nothing stood above 5 m) to the canopy's height;
## - whether the node set is stable as K goes 4, 8, 16;
## - occupancy and offspring production as the surface fire's interval shortens.
