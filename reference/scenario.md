# Describe a run of plant

A scenario holds everything a run takes: who is present and how fitness
is weighted (`p`), the forcing (`env` and `events`) and the numerics
(`control`).
[`run`](https://traitecoevo.github.io/plant/reference/run.md) takes one,
or builds one from the same arguments, and every result carries the
scenario it ran as `$scenario`, so `run(res$scenario)` runs it again.

## Usage

``` r
scenario(p, env = NULL, control = plant::control(), events = NULL)
```

## Arguments

- p:

  A `Parameters` object.

- env:

  An `Environment`, or a recipe of one (a scenario's `env`); by default
  the model's own.

- control:

  A `Control` object.

- events:

  An [`events`](https://traitecoevo.github.io/plant/reference/events.md)
  object, or `NULL` for the introductions in `p$node_schedule_times`
  alone.

## Value

A list of class `plant_scenario` with `p`, `env` (the environment's
recipe), `control` and `events`.

## Details

A scenario is a value: it keeps its environment as a recipe, plain
values for everything a run reads from it, and each run builds the
environment afresh from that recipe. So a scenario, and a result
carrying one, survives
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) and runs after
[`readRDS()`](https://rdrr.io/r/base/readRDS.html), and a change made to
`env` after the scenario was made does not reach it.
`Environment(sc$env)` builds the environment a scenario describes.

## See also

[`run`](https://traitecoevo.github.io/plant/reference/run.md)

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 20
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
sc <- scenario(p, control = control_accurate(),
               events = events(harvest(10, fraction = 0.5)))
res <- run(sc)
res$offspring_production
#> [1] 2.250712e-05
```
