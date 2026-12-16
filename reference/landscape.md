# Describe a landscape of linked patches

A landscape is a set of patches and the flows that link them. Each patch
is a
[`scenario`](https://traitecoevo.github.io/plant/reference/scenario.md):
its own species, environment, numerics and events, so patches can differ
in anything a single run can. A flow says what passes from one patch to
another. [`run`](https://traitecoevo.github.io/plant/reference/run.md)
takes a landscape as it takes a scenario.

## Usage

``` r
landscape(patches, ..., area = NULL)

flow(from, to, type, out_of = 1L, into = out_of, weight = 1, ...)
```

## Arguments

- patches:

  A list of
  [`scenario`](https://traitecoevo.github.io/plant/reference/scenario.md)s,
  one per patch. Its names are the patches' names; an unnamed list is
  named `"1"`, `"2"`, and so on.

- ...:

  For `landscape`, the flows between the patches, as `flow` returns
  them, or none for patches that run side by side unlinked. For `flow`,
  further values that its kind takes; a resource flow takes none.

- area:

  The patches' areas, or any numbers in proportion to them, since only
  their ratios are read: one per patch, in the patches' order or named
  as they are. By default the patches are equal.

- from, to:

  The names of the patch the flow leaves and the patch it reaches.

- type:

  The kind of flow, which says what it carries: `"resource"` or
  `"offspring"`.

- out_of:

  Which part of `from`'s patch the flow comes out of, an index that its
  kind reads. For a resource flow, a resource pool of the environment,
  as
  [`resource_pulse`](https://traitecoevo.github.io/plant/reference/events.md)
  counts them: TF24's are its soil layers, so 1 is the surface. An
  offspring flow reads none.

- into:

  Which part of `to`'s patch it goes into, read the same way; by default
  the same index.

- weight:

  How strongly the flow joins the two patches: what leaves `from` is
  multiplied by it on the way to `to`. For a resource flow, the share of
  what `from` sheds that reaches `to`; for an offspring flow, the share
  of `from`'s seed that lands in `to`. Both are between 0 and 1.

## Value

A list of class `plant_landscape` with `patches`, the named scenarios;
`flows`, a data frame with one row per flow (`from`, `to`, `type`,
`out_of`, `into` and `weight`); and `area`, one number per patch.

## Details

Nothing here is specific to a model, or to what flows. Every flow is one
row of the same table: the patch it leaves (`from`) and the patch it
reaches (`to`); its `type`, which says what it carries; which part of
the source it comes `out_of` and which part of the receiver it goes
`into`, each an index that the type reads; and its `weight`, how
strongly it joins the two.

`flow` writes rows of that table. There are two kinds of flow:

- `"resource"` carries whatever the patches' environments count as a
  resource, during the run. In TF24 that is water in a soil layer, and
  `flow("ridge", "gully", "resource")` passes the part of each rain
  pulse the ridge's surface cannot hold to the gully.

- `"offspring"` says where a patch's seed lands: the share of it that
  reaches each patch, its own included. Together these flows are the
  landscape's dispersal matrix. They are read when a run is scored, not
  during it.

The patches run over one span of time and share its clock, so they must
have the same `max_patch_lifetime`.

Each patch stands for a share of the landscape, set by `area`.
Everything a patch reports is per unit of its own ground area, so an
amount that leaves one patch reaches another scaled by the ratio of
their areas: a patch three times the size of the one below it delivers
three times the depth it shed. A run's landscape-wide fitness weights
each patch by its share (see
[`run`](https://traitecoevo.github.io/plant/reference/run.md)).

[`lattice_flows`](https://traitecoevo.github.io/plant/reference/lattice_flows.md)
writes the flows of a regular grid of patches, each joined to its
neighbours.

Flows that pass something during the run must lead one way. A landscape
is run patch by patch, each one whole, sources before the patches they
feed, so a loop of resource flows (one patch feeding another that feeds
it back) is refused. Offspring flows are read after the patches have
run, so they may go any way.

A landscape is a plain list, and `run` checks it again, so a patch or a
flow can be changed in place.

`flow`'s arguments are vectorised over everything but `type`, so several
flows of one kind are one call.

## Resource flows

A resource flow links two patches by what a resource pool cannot hold. A
resource pulse is capped at what its pool can take, and the rest is shed
([`resource_pulse`](https://traitecoevo.github.io/plant/reference/events.md)).
With a flow out of that pool, the shed amount, times `weight`, becomes a
pulse into the receiving patch's pool at the same instant, after any
pulse the receiver has of its own at that instant. The receiver may shed
it in turn, and pass it on down its own flows. The weights of the flows
out of one pool sum to at most 1; what they leave over leaves the
landscape. Between patches of unequal area the pulse that arrives is the
share times the ratio of the areas, so that the water arriving is the
water that left.

Only what a pulse sheds is passed. A resource a patch loses in any other
way stays lost to the landscape: in TF24, the run-off and drainage of
rain given as a continuous rate (the `rainfall` driver) are not passed
on, so a patch whose rain all comes that way passes nothing. Nor does a
flow out of a pool that no pulse reaches, or that the patch's
environment does not have; a flow into a pool the receiving environment
does not have stops the run at that patch.

## Offspring flows

An offspring flow says what share of the seed produced in `from` lands
in `to`. A patch may flow into itself, the share of its seed that stays,
and two patches may each feed the other. The shares out of one patch sum
to at most 1, and what they leave over is lost. An offspring flow joins
two patches for every species alike, so it takes no `out_of` or `into`.

These flows are the landscape's dispersal matrix, and they are read when
a run is scored: a landscape's net reproduction ratio is the dominant
eigenvalue of the next-generation matrix they make with the patches' own
ratios (see
[`run`](https://traitecoevo.github.io/plant/reference/run.md)). A
patch's ratio already counts the seed lost in dispersal (the strategy's
`S_D`), so a share is of the seed that survives it.

With no offspring flows, seed is taken to land evenly over the
landscape, each patch receiving its share of the area from every patch.
Once any is given, seed lands only where a flow takes it: a patch with
no offspring flow out of it loses all its seed, and `landscape` warns of
one.

They do not pass seed between patches during a run. Each patch's
residents arrive at the birth rates its own `Parameters` give, and
finding the birth rates that the residents' own seed would supply is
left to whatever calls `run`. A share is of a patch's whole seed output,
so between patches of unequal area the seed arriving per unit area of
`to` is the share, times the seed produced per unit area of `from`,
times the area of `from` over the area of `to`.

## See also

[`run`](https://traitecoevo.github.io/plant/reference/run.md),
[`scenario`](https://traitecoevo.github.io/plant/reference/scenario.md),
[`resource_pulse`](https://traitecoevo.github.io/plant/reference/events.md),
[`lattice_flows`](https://traitecoevo.github.io/plant/reference/lattice_flows.md)

## Examples

``` r
p <- default_parameters("TF24", quiet = TRUE)
p$max_patch_lifetime <- 2
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
## Two patches under the same storms, the upper one on a shallow soil.
storms <- events(rainfall_pulse(time = c(0.5, 1, 1.5), depth = 0.06))
shallow <- Environment("TF24")
shallow$set_soil_layer_widths(c(0.05, 0.1, 0.15, 0.2, 0.25))
land <- landscape(
  list(ridge = scenario(p, shallow, events = storms),
       gully = scenario(p, Environment("TF24"), events = storms)),
  flow("ridge", "gully", "resource"))
# \donttest{
res <- run(land)
res$transfers                         # what the ridge passed to the gully
#>   time  from    to     type out_of into     amount
#> 1  0.5 ridge gully resource      1    1 0.05410563
#> 2  1.0 ridge gully resource      1    1 0.05414694
#> 3  1.5 ridge gully resource      1    1 0.05407713
res$patches$gully$offspring_production
#> [1] 7.753565e-17
# }
```
