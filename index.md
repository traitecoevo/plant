# plant: size- and trait-structured forest dynamics

plant is for ecologists who want to ask how plant traits shape growth,
competition for light and water, and the structure and composition of a
stand. It grows plants whose physiology and demography follow from their
traits, alone, in patches of competing plants, or across a landscape
under a disturbance regime, and it integrates those dynamics up to stand
structure and the invasion fitness of new strategies. The core is C++
and is driven from R.

plant exists to put the model and methods of [Falster et
al. (2011)](https://doi.org/10.1111/j.1365-2745.2010.01735.x) and, above
all, [Falster et al. (2017)](https://doi.org/10.1073/pnas.1610206114)
into an open-source package. The first showed how four major plant
traits set the average height, leaf-area cover, net primary productivity
and biomass of a forest; the second showed how trade-offs among several
traits, played out through succession after disturbance, let many
species coexist. With plant, anyone can explore how such trait-based
trade-offs scale, from the dynamics of a leaf to individual plants,
stands and landscapes.

## What is new since the 2016 paper

[Falster et al. (2016)](https://doi.org/10.1111/2041-210X.12525)
described the FF16 light-competition model and one solver. Since then
plant has gained:

- **TF24**, the hydraulic model introduced by [Towers et
  al. (2024)](https://doi.org/10.1111/pce.15042), in which water as well
  as light limits growth: leaf gas exchange and plant hydraulics from
  [phylloptim](https://github.com/traitecoevo/phylloptim), coupled to a
  layered soil column, beside FF16 and Kohyama’s K93;
- **one verb for running**,
  [`run()`](https://traitecoevo.github.io/plant/reference/run.md), with
  [`scenario()`](https://traitecoevo.github.io/plant/reference/scenario.md)
  and [`tidy()`](https://generics.r-lib.org/reference/tidy.html), over
  an adaptive stepper from
  [odelia](https://github.com/traitecoevo/odelia);
- **events**: harvests, rain and resource pulses and climate extremes
  applied during a run;
- **invasion fitness** by replaying a recorded resident
  ([`run_mutant()`](https://traitecoevo.github.io/plant/reference/run_mutant.md)),
  schedule refinement, resumed runs and threads;
- experimental features: TF24’s variants (TF24f, TF24t, TF24w), stand
  gradients, a stochastic runner, landscapes and a continuous patch. The
  [support
  tiers](https://github.com/traitecoevo/plant-meta/blob/main/governance/support-tiers.md)
  say which results the family stands behind.

## Install

``` r

remotes::install_github("traitecoevo/plant@v3.0.0")
```

This installs the release, with the odelia and phylloptim it pins. Leave
out `@v3.0.0` for the development version on `develop`. plant needs R
4.5 or newer and a C++20 compiler (Rtools on Windows).

## Quickstart

``` r

library(plant)

p <- default_parameters("FF16")                      # plant's testing trade-offs
p <- add_strategies(p, trait_matrix(0.0825, "lma"))  # one species
res <- run(p, record = "steps")
res$offspring_production                              # seed output per seed
out <- tidy(res)                                      # tidy tables of the run
head(out$species)
```

## Where to go next

- **[Overstorey](https://traitecoevo.github.io/overstorey/)**, the
  family’s guides and theory: start with its first guide, then the
  guides on patches, parameters and the TF24 model.
- **[The reference](https://traitecoevo.github.io/plant/)** for every
  function, with examples.
- **[NEWS.md](https://traitecoevo.github.io/plant/NEWS.md)** for what
  changed and how to migrate code.
- **[agents.md](https://traitecoevo.github.io/plant/agents.md)** to
  change or extend plant, and the family’s [contributing
  guide](https://github.com/traitecoevo/plant-meta/blob/main/CONTRIBUTING.md)
  to report a bug or ask a question.

plant is one of a family of packages:
[odelia](https://github.com/traitecoevo/odelia) steps its equations,
[phylloptim](https://github.com/traitecoevo/phylloptim) computes TF24’s
leaf, [regnans](https://github.com/traitecoevo/regnans) assembles
communities by evolution on top of it, and
[plantpress](https://github.com/traitecoevo/plantpress) draws and
reports stands.

## Citation

Falster DS, FitzJohn RG, Brännström Å, Dieckmann U, Westoby M (2016)
plant: A package for modelling forest trait ecology & evolution.
*Methods in Ecology and Evolution* 7: 136–146. doi:
[10.1111/2041-210X.12525](https://doi.org/10.1111/2041-210X.12525)

To cite the version you used as well, run `citation("plant")`.

Contributions are welcome under the [Contributor License
Agreement](https://traitecoevo.github.io/plant/CLA.md).
