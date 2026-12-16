# Setup an a model system with default or specified parameters

Setup an a model system with default or specified parameters. This
function enables you initialize a model system. Use the model name to
start different models.

## Usage

``` r
FF16_Parameters(...)

K93_Parameters()
```

## Arguments

- ...:

  Arguments to be passed to the model constructor. These include

  \*\`max_patch_lifetime\`: The maximum time in years we want to
  simulate \*\`strategies\`: A list of strategies to simulate. The
  default is an empty list. \*\`strategy_default\`: Values for the
  default strategy. The default values are those specified in the C++
  code for the model. \*\`node_schedule_times_default\`: Default vector
  of times at which to introduce nodes. The default is chosen to have
  close spacing at the start of the simulation.
  \*\`node_schedule_times\`: A list with each element containing the
  vector of times we want to introduce nodes for each strategy. The
  default is an empty list. \*\`ode_times\`: A vector of patch ages we
  want the ode solver to stop at
