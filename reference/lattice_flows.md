# Flows between neighbouring patches on a lattice

Lays patches out on a regular grid and writes the flows that join each
patch to its neighbours, as rows of a landscape's flows table. The rows
are those
[`flow`](https://traitecoevo.github.io/plant/reference/landscape.md)
writes, so a lattice landscape is run and scored as any other, and can
be set beside a graph of another shape.

## Usage

``` r
lattice_flows(
  patches,
  type,
  neighbours = 8,
  boundary = c("reflecting", "absorbing", "periodic"),
  stay = NULL,
  elevation = NULL,
  routing = NULL,
  weight = NULL,
  out_of = 1L,
  into = out_of
)
```

## Arguments

- patches:

  A character matrix of the patches' names, laid out as the patches lie:
  `patches[i, j]` is the patch in row `i` and column `j`. Each name is a
  patch of the landscape the flows are for, and no two are the same. A
  lattice has two patches or more.

- type:

  The kind of flow: `"resource"` or `"offspring"`.

- neighbours:

  The patches each is joined to: 4, the patches beside it, or 8, those
  and the patches on its diagonals.

- boundary:

  What lies beyond the lattice's edges: `"reflecting"`, `"absorbing"` or
  `"periodic"` (see Details).

- stay:

  For offspring flows, the share of a patch's seed that lands in it,
  between 0 and 1; by default 0.

- elevation:

  For resource flows, and needed by them: a numeric matrix the shape of
  `patches`, the elevation of each patch in units of the cell's width.

- routing:

  For resource flows, how what a patch sheds is split among its lower
  neighbours: `"steepest"` (the default) or `"slope"`.

- weight:

  For resource flows, the share of what a patch sheds that is routed to
  its neighbours, between 0 and 1; by default 1.

- out_of, into:

  For resource flows, the resource pools the flows leave and reach, as
  in
  [`flow`](https://traitecoevo.github.io/plant/reference/landscape.md).

## Value

The flows, as
[`flow`](https://traitecoevo.github.io/plant/reference/landscape.md)
returns them: one row for each pair of patches something passes between,
ordered by the patch it leaves, then the patch it reaches, each in the
lattice's column-major order.

## Details

A patch's neighbours are the four patches beside it (`neighbours = 4`),
or those and the four on its diagonals (`8`). Each is one direction a
flow can leave by.

`boundary` says what lies beyond the lattice's edges. `"periodic"` joins
each edge to the one opposite, so that every patch has a full set of
neighbours and the lattice has no edge. Otherwise a patch on an edge has
fewer neighbours. For offspring flows, under `"reflecting"` what a patch
passes to its neighbours goes to those it has, and under `"absorbing"`
the share that would have gone off the lattice leaves the landscape. For
resource flows the two are the same (see below).

On a periodic lattice only one or two rows (or columns) wide, a patch
meets the same patch in two directions, or itself: above and below are
one patch. A share is given to each direction, and the shares of a pair
of patches are summed into one flow.

## Offspring flows

The share `stay` of a patch's seed lands in it, and the rest is split
evenly among its neighbours, diagonal or not. Under `"absorbing"` a
patch on an edge gives each neighbour it has the share a patch away from
the edges gives each of its own, and the shares of the neighbours it
lacks are lost.

## Resource flows

A resource runs downhill. What a patch sheds is routed to its neighbours
lower than it, given by `elevation`, and to no other: a lattice of
resource flows leads one way, as a landscape's run needs. Under
`routing = "steepest"` all of it goes to the neighbour the slope to
which is steepest (the D8 scheme, with 8 neighbours), split evenly among
neighbours tied for steepest within rounding; under `"slope"` it is
split among all the lower neighbours in proportion to the slope to each.
A slope is the drop in elevation over the distance between the patches'
centres, one cell beside and \\\sqrt{2}\\ cells on the diagonal, so only
the elevations' ratios to the cell's width matter. The share `weight` of
what is shed is routed; the rest leaves the landscape.

What a patch with no lower neighbour sheds leaves the landscape: a pit,
or the foot of the slope. On flat ground, where neighbours are level,
nothing flows. Water that spreads both ways between level neighbours
would form loops, which a landscape cannot yet run. Beyond the lattice
there is no elevation, so a resource never leaves by an edge, and only
`"periodic"` changes where it goes.

## See also

[`landscape`](https://traitecoevo.github.io/plant/reference/landscape.md),
[`flow`](https://traitecoevo.github.io/plant/reference/landscape.md)

## Examples

``` r
cells <- matrix(sprintf("r%dc%d", row(diag(3)), col(diag(3))), 3, 3)

## Seed: a fifth stays, the rest lands evenly on the four patches beside.
lattice_flows(cells, "offspring", neighbours = 4, stay = 0.2)
#>    from   to      type out_of into    weight
#> 1  r1c1 r1c1 offspring      1    1 0.2000000
#> 2  r1c1 r2c1 offspring      1    1 0.4000000
#> 3  r1c1 r1c2 offspring      1    1 0.4000000
#> 4  r2c1 r1c1 offspring      1    1 0.2666667
#> 5  r2c1 r2c1 offspring      1    1 0.2000000
#> 6  r2c1 r3c1 offspring      1    1 0.2666667
#> 7  r2c1 r2c2 offspring      1    1 0.2666667
#> 8  r3c1 r2c1 offspring      1    1 0.4000000
#> 9  r3c1 r3c1 offspring      1    1 0.2000000
#> 10 r3c1 r3c2 offspring      1    1 0.4000000
#> 11 r1c2 r1c1 offspring      1    1 0.2666667
#> 12 r1c2 r1c2 offspring      1    1 0.2000000
#> 13 r1c2 r2c2 offspring      1    1 0.2666667
#> 14 r1c2 r1c3 offspring      1    1 0.2666667
#> 15 r2c2 r2c1 offspring      1    1 0.2000000
#> 16 r2c2 r1c2 offspring      1    1 0.2000000
#> 17 r2c2 r2c2 offspring      1    1 0.2000000
#> 18 r2c2 r3c2 offspring      1    1 0.2000000
#> 19 r2c2 r2c3 offspring      1    1 0.2000000
#> 20 r3c2 r3c1 offspring      1    1 0.2666667
#> 21 r3c2 r2c2 offspring      1    1 0.2666667
#> 22 r3c2 r3c2 offspring      1    1 0.2000000
#> 23 r3c2 r3c3 offspring      1    1 0.2666667
#> 24 r1c3 r1c2 offspring      1    1 0.4000000
#> 25 r1c3 r1c3 offspring      1    1 0.2000000
#> 26 r1c3 r2c3 offspring      1    1 0.4000000
#> 27 r2c3 r2c2 offspring      1    1 0.2666667
#> 28 r2c3 r1c3 offspring      1    1 0.2666667
#> 29 r2c3 r2c3 offspring      1    1 0.2000000
#> 30 r2c3 r3c3 offspring      1    1 0.2666667
#> 31 r3c3 r3c2 offspring      1    1 0.4000000
#> 32 r3c3 r2c3 offspring      1    1 0.4000000
#> 33 r3c3 r3c3 offspring      1    1 0.2000000

## Water: a slope falling to the right, routed down its steepest descent.
lattice_flows(cells, "resource", elevation = col(cells) * -0.1)
#>   from   to     type out_of into weight
#> 1 r1c1 r1c2 resource      1    1      1
#> 2 r2c1 r2c2 resource      1    1      1
#> 3 r3c1 r3c2 resource      1    1      1
#> 4 r1c2 r1c3 resource      1    1      1
#> 5 r2c2 r2c3 resource      1    1      1
#> 6 r3c2 r3c3 resource      1    1      1

# \donttest{
p <- default_parameters("FF16", quiet = TRUE)
p$max_patch_lifetime <- 20
p <- add_strategies(p, trait_matrix(0.0825, "lma"))
patches <- setNames(rep(list(scenario(p)), length(cells)), cells)
land <- landscape(patches, lattice_flows(cells, "offspring", stay = 0.5))
run(land)$net_reproduction_ratios
#> [1] 9.798418e-06
# }
```
