# Scientific version of a physiological model

The scientific version increments only when a model's equations or
default parameters change the simulation output for identical inputs. It
is independent of the package `Version` (which also moves for refactors,
performance and interface changes). Downstream tools such as logpile use
it to decide when archived simulations must be re-run: reruns happen
when the scientific version changes, not on every software release.

## Usage

``` r
model_version(type)

model_id(type)
```

## Arguments

- type:

  Any strategy name as a string, e.g.: `"FF16"`.

## Value

For `model_version`, a version string (e.g. `"1"` or `"2.1"`). For
`model_id`, a string of the form `"FF16@v1"` (model name and scientific
version).

## Details

The version is returned as a string. It is usually a single integer
(`"1"`), but may be compound for a model defined relative to another:
`TF24f` is an approximation of `TF24`, so its version is
`"<TF24 version>.<approximation revision>"` (e.g. `"2.1"`); the major
component auto-tracks `TF24`, so a `TF24` scientific change also
invalidates `TF24f`. `TF24t` is compound the same way,
`"<TF24 version>.<thermal revision>"`, the revision moving only for a
change to its thermal-damage layer.

The number is authored in C++ (the `scientific_version`,
`approximation_revision` and `thermal_revision` constants on each model
class, see `inst/include/plant/models/*_model.h`) and read here through
the compiled `strategy_scientific_version()`; there is no duplicated
copy in R.

## Examples

``` r
model_version("FF16")
#> [1] "4"
model_id("TF24")
#> [1] "TF24@v19"
```
