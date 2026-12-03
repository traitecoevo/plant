# Solving the state-and-trajectory model: a practical route

3 December 2026. Written by Claude for Daniel Falster, from a reading of plant `develop` at d3426cb. Nothing here has been run. The prototype code is beside this note; the implementation epic is [#910](https://github.com/traitecoevo/plant/issues/910).

## Summary

The model can be solved with two nested loops of the shape plant already uses: an outer fixed point on seed rain, and inside it a breadth-first build of a graph in which each edge is one ordinary patch run. A first version needs no change to plant's C++.

## A simplification

Score seed output from rates, not from each cohort's lifetime total. The landscape's seed production is the sum over edges of patch density times the patch's rate of seed output at that age. It does not depend on which cohort crossed which fork, so the question of how to weight a cohort's lifetime fitness across a fork (raised in #910) does not arise for a resident. Run each edge with `fitness_weighting = "none"`, read cumulative offspring production at each step, and weight its increments by survival along the edge.

The same should hold for an invader, whose density is linear in its seed rain. Not yet worked through.

## The algorithm

```
repeat until seed rain converges:
  queue = [root: bare ground]
  while queue not empty:
    1. run the edge from this node, recording every step
    2. evaluate each event's hazard on the recorded steps -> h(a), S(a)
    3. for each event type:
         forgets   -> its flow goes to the root; no run
         otherwise -> choose K firing steps from h(a) S(a),
                      export the state at each, apply the event
    4. each child: merge into a close node, or prune, or queue as a new node
  solve the inflows J (one eigenvector)
  seed rain = sum_i J_i int S_i dC_i / sum_i J_i int S_i da
```

- Hazards are evaluated after the run, so a hazard that depends on stand state costs nothing extra and needs no trigger in the solver.
- One run serves every firing age, since a state can be exported at any recorded step.
- Firing ages start as equal shares of the firing density. Add ages where neighbouring children land in different nodes; that is where the window's edge is.

## Cost

One patch run per edge, per outer iteration. With stand-replacing events returning to the root, a one-fork example is a root edge plus up to K children. Edges at one depth are independent and can run in parallel. Keep the graph's shape between outer iterations and re-run only the edges.

## Order of build

1. One node, reset only, with an age-dependent hazard. Must reproduce plant's Weibull result (`check_weibull.R`).
2. One event that does not forget, depth one, merging at nodes (`example_surface_fire.R`). Enough for the paper's worked example.
3. Depth beyond one, node distributions, hazards that depend on stand state.
4. Edges that join other edges partway; the container shared with plant#427; invaders.

## What was checked, and what was not

Checked by reading the source: a resumed run takes its events from the exported state; the deterministic harvest needs a fraction below 1; a harvest reduces later seed output with the cohort; `fitness_weighting = "none"` is unweighted; a state can be exported at a recorded step.

Not checked, because nothing was run: that a recorded step reports cumulative offspring production; that an event at the export time is applied on resume; that the step grid is fine enough for the hazards. The prototype's `README.md` lists these.

The session that wrote this had no R, so the code is untested until someone runs `check_weibull.R`.
