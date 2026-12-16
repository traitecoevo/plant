# Creates an environment object of specified type

An environment is a live C++ object, which
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) cannot keep. A
[`scenario`](https://traitecoevo.github.io/plant/reference/scenario.md)
therefore keeps its environment as a recipe: plain values for everything
a run reads from it (for TF24, the soil column, its parameters, the soil
water a run starts from and the drivers; FF16 and K93 read nothing a run
does not reset). Given a recipe, `Environment()` builds the environment
it describes, so `Environment(res$scenario$env)` gives back the one a
result ran in, after [`readRDS()`](https://rdrr.io/r/base/readRDS.html)
as well.

## Usage

``` r
Environment(type = NULL)
```

## Arguments

- type:

  Any environment name as a string, e.g.: `"FF16_Env"`, or a recipe, as
  a scenario's `env` holds one.

## Examples

``` r
env <- Environment("FF16")
# A run keeps its environment as a recipe, from which it can be rebuilt
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 5
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
res <- run(p, env)
env2 <- Environment(res$scenario$env)
```
