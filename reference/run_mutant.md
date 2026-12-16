# Run invaders against a resident

The invaders in `p` run in the field the resident recorded, which they
read and do not move; with `constant = TRUE`, in the one field the
resident stands in now (see
[`fixed_point_fitness`](https://traitecoevo.github.io/plant/reference/fixed_point_fitness.md)).

## Usage

``` r
run_mutant(resident, p, constant = FALSE)
```

## Arguments

- resident:

  A complete `plant_run` of the resident, or a landscape's run.

- p:

  The invaders' `Parameters`, as
  [`add_mutant`](https://traitecoevo.github.io/plant/reference/add_strategies.md)
  builds them. For a landscape, either one `Parameters`, whose
  strategies invade every patch under that patch's own `Parameters` (its
  fitness weighting, and introductions at every time its residents had
  one); or a list of one for each patch, named as the patches are and
  used as given, each built from its own patch's `scenario$p`.

- constant:

  Hold the field the resident stands in now, rather than replay the one
  it recorded.

## Value

A `plant_run` of the invaders: their outputs, with `mutants` set to `p`
and `scenario` the resident's. It shares the resident's solver, which
now holds the invaders, so the resident's result is refused from here on
(see [`run`](https://traitecoevo.github.io/plant/reference/run.md)). For
a landscape, a `plant_landscape_run` of the invaders, its patches each
such a result.

## Details

Against a landscape's run, the invaders run in every patch, each in what
that patch's resident recorded, what flowed into it included. They
change nothing that flows. The result's landscape-wide fitness is
theirs. Every patch's result is used up, as a single resident's is; if a
patch refuses the invaders after others have run them, the landscape
must be run again.

Invaders meet every event of the resident's run: its pulses, harvests
and climate extremes, and are introduced around a harvest or climate
extreme as the residents were (see
[`events`](https://traitecoevo.github.io/plant/reference/events.md)). On
the birth-date coordinate a cohort's density carries establishment
averaged over the intervals beside it, and an invader species' first
cohort has none before it. A
[`fitness_window`](https://traitecoevo.github.io/plant/reference/fitness_window.md)
that weights an invader's first cohort born after the residents' first
(or after the resume of a resumed resident) is refused: open the window
after the invaders' first introduction. TF24w's invaders are refused,
because its private water is not in the field a replay reads.

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
res <- run(p)
# Invasion fitness of three invaders in the resident's light environment
pm <- add_mutant(p, trait_matrix(c(0.06, 0.0825, 0.1), "lma"),
                 birth_rate = rep(1, 3))
run_mutant(res, pm)$net_reproduction_ratios
#> [1] 2.675150e-05 1.983300e+01 1.555589e+02
```
