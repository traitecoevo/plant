## Step 1 of the test ladder (plant#910): one node, one loop.
## A reset-only event with plant's own Weibull hazard must give the offspring
## production that plant reports under its patch-age weighting.
##
## NOT YET RUN (see trajectory_graph.R).

library(plant)
source("trajectory_graph.R")

p <- default_parameters("FF16", quiet = TRUE)
p <- add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = 20)

## plant's answer: the default fitness_weighting, "patch_age".
ref <- run(scenario(p))

## The same regime as a hazard. plant's Weibull has shape 2, so
## S(a) = exp(-scale a^2) and h(a) = 2 scale a, with scale read off S(1).
regime <- Weibull_Disturbance_Regime(p$max_patch_lifetime)
scale <- -log(regime$pr_survival(1))
fire <- tg_event("stand-replacing fire", hazard = function(census) 2 * scale * census$age)

g <- tg_build(p, list(fire))
print(g)

cat("plant, patch-age weighting: ", ref$offspring_production, "\n")
cat("trajectory graph:           ", g$offspring_production, "\n")
cat("relative difference:        ",
    (g$offspring_production - ref$offspring_production) / ref$offspring_production, "\n")

## Expect agreement to about 1e-3, not to solver tolerance: plant normalises
## the age density over all ages and this divides by int_0^T S da, which differ
## by the tail beyond max_patch_lifetime (S there is about 6e-5), and the two
## integrate over different grids (node birth dates there, recorded steps here).
