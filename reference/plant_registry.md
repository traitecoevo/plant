# The model registry

Reads plant's model registry: one record per equation of the
size-structured layer plant's models share (and, as they are added, of
each model), per parameter those equations read, and per slot (a
quantity the shared layer reads and every model supplies). Each record
names the C++ symbol that evaluates or holds it. The registry is a
record of the model, not a second implementation of it; documents render
their equations from it (see
[`registry_equation`](https://traitecoevo.github.io/plant/reference/registry_equation.md)).

## Usage

``` r
plant_registry(path = system.file("model-registry.yml", package = "plant"))
```

## Arguments

- path:

  The registry file; the installed one by default.

## Value

A list of class `plant_model_registry` with `package`, `sections` (a
named character vector, in document order), `slots`, `parameters` and
`equations` (data frames, one row per entry, keyed by `id`; `reads`,
`writes` and `also` are list columns; a linked parameter's `link` names
its target), `links` (one row per link: the entry it is on, its target's
package and id, the target's kind, and whether it resolved), `linked`
(one row per package linked to: the installed and the pinned version),
`not_parameters` (a named character vector of reasons), `raw` (the
parsed YAML) and `path`.

## Details

An entry may link to another package's registry instead of restating it:
TF24's leaf parameters are phylloptim's, and its equations read
phylloptim's equations. A link is written `package:id`. A linked
parameter takes its symbol, units, class and meaning from its target
when the registry is read, so nothing is copied, and states its own
source and placeholder, since its value is plant's. In an equation, a
link in `reads` is something of the other package's that the equation's
code reads or calls, and a link in `writes` is an input of the other
package's that it seats. Links resolve against the installed package,
which is the version plant compiles against (`LinkingTo` pins it
exactly); a target that is missing there is an error, and an installed
version other than the pinned one is a warning, because the other
registry's ids are not versioned. Where the package is not installed,
links stay unresolved and their borrowed fields are `NA`.

## Examples

``` r
reg <- plant_registry()
reg$sections
#>                                              individual 
#>          "Individual plants along their characteristic" 
#>                                                   light 
#>                 "The light environment and crown shape" 
#>                                            size_density 
#>                             "The size-density equation" 
#>                                         characteristics 
#>                         "Solving along characteristics" 
#>                                               patch_age 
#>                   "Patch-age structure and disturbance" 
#>                                            reproduction 
#>                      "Offspring production and fitness" 
#>                                                   stand 
#>                                          "Stand totals" 
#>                                         ff16_production 
#>          "FF16: photosynthesis and net mass production" 
#>                                             ff16_growth 
#>                           "FF16: allocation and growth" 
#>                                          ff16_allometry 
#>                "FF16: the functional-balance allometry" 
#>                                          ff16_fecundity 
#>                                 "FF16: seed production" 
#>                                          ff16_mortality 
#>                     "FF16: mortality and establishment" 
#>                                        ff16_competition 
#>              "FF16: birth size, competition and census" 
#>                                              k93_growth 
#>                                           "K93: growth" 
#>                                           k93_fecundity 
#>                                        "K93: fecundity" 
#>                                           k93_mortality 
#>                                        "K93: mortality" 
#>                                         k93_competition 
#>                      "K93: size-structured competition" 
#>                                       k93_establishment 
#>          "K93: birth size, dispersal and establishment" 
#>                                          tf24_allometry 
#>                                       "TF24: allometry" 
#>                                              tf24_light 
#> "TF24: the light and the atmosphere the leaf is handed" 
#>                                               tf24_leaf 
#>            "TF24: the leaf traits handed to phylloptim" 
#>                                         tf24_hydraulics 
#>                            "TF24: stem and root supply" 
#>                                         tf24_production 
#>    "TF24: assimilation, respiration and net production" 
#>                                            tf24_storage 
#>                                "TF24: the storage pool" 
#>                                             tf24_growth 
#>                           "TF24: allocation and growth" 
#>                                         tf24_plasticity 
#>      "TF24: flexible allometry and sapwood acclimation" 
#>                                          tf24_fecundity 
#>                                 "TF24: seed production" 
#>                                          tf24_mortality 
#>                     "TF24: mortality and establishment" 
#>                                        tf24_competition 
#>              "TF24: birth size, competition and census" 
#>                                               tf24_soil 
#>                           "TF24: the soil water column" 
#>                                          tf24f_tracking 
#>                    "TF24f: the tracked collar position" 
#>                                           tf24t_thermal 
#>                 "TF24t: thermal damage and acclimation" 
#>                                             tf24w_water 
#>                        "TF24w: private root-zone water" 
registry_equation("density_pde_height", reg)
#> [1] "\\frac{\\partial}{\\partial a} N(H | x, a) = - d(x, H, E_a) \\, N(H | x, a) - \\frac{\\partial}{\\partial H} \\left[g(x, H, E_a) \\, N(H | x, a)\\right]"
```
