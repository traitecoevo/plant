# Discrete events applied during a run.

An event is a `(time, action)` pair applied between solver legs: the
integrator is stopped at the event time, the action changes the patch,
the system is recomputed, and integration resumes from the new state.
Node introduction has always worked this way; these functions make the
same mechanism available for resource pulses, harvest and climate
extremes.

## Usage

``` r
events(...)

events_default(p)

node_introductions(p)

resource_pulse(time, resource, amount)

harvest(time, fraction, size_min = 0, size_max = Inf, species = NULL)

climate_extreme(
  time,
  intensity,
  duration = 14/365,
  threshold = 40,
  sensitivity = 1,
  species = NULL
)

census(time)
```

## Arguments

- ...:

  For `events`, objects returned by the individual event constructors,
  or whole `Events` objects; these are concatenated. Each constructor is
  vectorised over its arguments, so a whole series of pulses is one
  call.

- p:

  Parameters object, whose `node_schedule_times` supply the introduction
  times.

- time:

  Event time(s), in years of patch age.

- resource:

  Index of the environment's resource pool to add to. What a resource is
  depends on the environment: TF24's are its soil layers, so
  `resource = 1` is the surface. See
  [`rainfall_pulse`](https://traitecoevo.github.io/plant/reference/rainfall_pulse.md)
  for that case under a name that reads correctly.

- amount:

  How much to add, in whatever the environment measures that resource
  in. What the pool cannot hold is shed rather than forced in;
  `solver$event_log` reports how much of each.

- fraction:

  Fraction of individuals removed, in `[0, 1]`. The deterministic solver
  needs it below 1, since it scales each cohort's density; the
  stochastic solver removes each individual with this probability, so 1
  removes them all.

- size_min, size_max:

  Only individuals whose size falls in this band are removed. Size is
  the individual's size coordinate — height, for plant's models. The
  defaults take the whole population.

- species:

  Index of the species to act on; `NULL` (the default) acts on every
  species in the patch.

- intensity:

  Peak level reached during the episode, in whatever the model measures
  the stressor in (deg C for a heatwave, say).

- duration:

  Nominal duration of the episode (years; a fortnight is `14 / 365`).
  The action sub-integrates over it at half-hourly steps; patch time
  does not advance.

- threshold:

  Level above which dose accrues; below it the episode does nothing.

- sensitivity:

  Dose accrued per unit-year above `threshold`.

## Value

An `Events` object: a list with `time`, `type`, `target`, `target_index`
and `params`, in schedule order.

## Details

The vocabulary here is deliberately model-agnostic, because the
machinery is shared by every strategy and environment and nothing about
it is specific to plants: a resource pulse is water in TF24 and could be
anything countable in a size-structured animal model, and a climate
extreme is heat in one model and could be cold or salinity in another.
Names that are only true of one model live with that model —
[`rainfall_pulse`](https://traitecoevo.github.io/plant/reference/rainfall_pulse.md)
is a resource pulse of water into TF24's surface soil layer.

Each event carries when it happens, what kind of thing it is, what it
acts on, and the values it needs. The target is `"environment"` (its
resource pools and drivers), `"patch"` (every species) or `"species"`
(one, named by `species`). There is deliberately no per-cohort target: a
cohort has no stable address across a run, because nodes are appended
and never removed and schedule refinement changes how many exist.
Selecting particular cohorts is expressed as a size range instead, which
is both well defined and what size-selective removal needs.

Events are instantaneous *to the solver*: patch time does not advance
across one. An action is still free to reach its answer by integrating
its own fast sub-model over a nominal duration — `climate_extreme` does
— with demography frozen. The solver sees one jump either way.

Events sharing a time are applied in a fixed order: the stochastic
solver's own death check first (it settles the interval just ended),
then environment events, then demographic ones, then node introductions
— so a node introduced at that instant starts life in the post-event
environment.

The stochastic solver (`run(method = "stochastic")`) takes the same
harvests, pulses and climate extremes, drawing each individual's removal
by chance, so that each matches the deterministic event in expectation.
Its arrivals are drawn from the birth rates; introductions named in its
events replace them, one arrival per time.

Because an event is also a stop time for the integrator, adding one
changes the adaptive step sequence. A run with events legitimately
differs from one without, at solver tolerance, even away from the events
themselves.

What each event actually did — as against what was asked of it — is
recorded, and readable afterwards as `solver$event_log`. The two differ
routinely: a pulse is capped at what the pool can hold, and harvesting a
size class removes whatever was in it. A removal reports the fraction
applied, then, in the deterministic solver, the cohorts touched and the
sum of their point densities removed (per unit size), and in the
stochastic one the individuals drawn for and those removed per unit
area. Only the fraction compares across the two.

`events_default(p)` is the schedule a run gets when no events are
supplied: the node introductions from `p$node_schedule_times` and
nothing else. Pass it on its own to reproduce the default run exactly.
An events list that names no introduction takes `p`'s, so
`events(harvest(...))` is the default run plus a harvest, in both
solvers; one that names any introduction replaces `p`'s, so
`events(events_default(p), harvest(...))` is the same run
deterministically.

`harvest` covers removal generally, not only the forestry sense: leave
the size band at its defaults and it is an across-the-board knock-down;
set `size_min` and it takes everything above a size; set both and it
thins one size class. They are one action, differing only in which
individuals are selected.

A harvest or a climate extreme kills part of a cohort standing at it and
spares one born just after, so a cohort's lifetime seed output jumps at
that birth date; after a removal of almost everything the first cohorts
grow up in the open, as a new patch's do. So the deterministic solver
introduces each species whose introductions span a removal just before
it (by `1e-6` years), at it, and then as the default schedule introduces
it from a patch's birth, for as long as that is finer than the species'
own schedule there. Without them seed arriving before the removal was
scored as if it had arrived after. A run's schedule, and its parameters'
`node_schedule_times`, therefore hold more introductions than were asked
for; running them again adds none.

On the height coordinate, FF16's and K93's default, a heavy removal is
resolved less well. FF16's error from the cohort spacing is larger on
that coordinate than on birth date even without one, and removing most
of the understorey roughly doubled it. With 99.9% of stems below 2 m
harvested at age 22, the default schedule's seed output was 4% off on
the height coordinate and 0.4% off on birth date, against birth date on
a schedule eight times as fine; tighter ODE tolerances moved neither.
For such runs set `control(node_density_coordinate = "birth_date")`.

`census` changes nothing: it is a time the run lands on, so the run's
recorded steps hold the stand there, which
[`node_census`](https://traitecoevo.github.io/plant/reference/node_census.md)
and its gradients read at that age. It reads the stand as the run
reaches the time, before anything else scheduled then. A run lands on
its introductions and its end already.

## Examples

``` r
p <- default_parameters("FF16", quiet = TRUE)
p <- add_strategies(p, trait_matrix(1, "lma"))
ev <- events(
  events_default(p),
  harvest(time = 20, fraction = 0.3)
)
## The same run plus a harvest, in either solver; the stochastic one draws
## its arrivals from the birth rates:
ev_harvest <- events(harvest(time = 20, fraction = 0.3))
```
