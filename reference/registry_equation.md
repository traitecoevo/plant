# One equation's LaTeX, from the model registry

The display a document renders for an equation, so that the page's LaTeX
is the registry's. Write it into a page as a display, for example in a
chunk with `results = "asis"`: `cat("$$", registry_equation(id), "$$")`.

## Usage

``` r
registry_equation(id, registry = plant_registry())
```

## Arguments

- id:

  The equation's id, or a link (`"phylloptim:carbon"`) to an equation in
  a linked package's registry, whose LaTeX is returned.

- registry:

  A registry from
  [`plant_registry`](https://traitecoevo.github.io/plant/reference/plant_registry.md).

## Value

The LaTeX, a single string without surrounding `$$`.
