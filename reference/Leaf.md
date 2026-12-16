# Leaf model

Argument names match phylloptim's own \`Leaf()\` binding exactly (#634):
the arguments are positional in C++, so a name here that disagrees with
the slot it lands in is a silent error rather than a compile one.

## Usage

``` r
Leaf(
  vcmax_25,
  stem_c,
  stem_P50,
  root_c,
  root_P50,
  TF24_beta2,
  jmax_25,
  phi_J,
  curv_fact_elec_trans,
  curv_fact_colim,
  GSS_tol_abs,
  vulnerability_curve_ncontrol,
  ci_abs_tol,
  ci_niter,
  TF24_cost_scale
)
```

## Arguments

- vcmax_25:

  maximum carboxylation rate at 25 C (umol m^-2 s^-1)

- stem_c:

  shape parameter of the STEM hydraulic vulnerability curve (unitless)

- stem_P50:

  STEM potential at 50 positive magnitude). phylloptim derives
  \`stem_b\` and \`psi_crit\` from it – do not pass the scale.

- root_c:

  shape parameter of the ROOT hydraulic vulnerability curve (unitless)

- root_P50:

  ROOT potential at 50 positive magnitude)

- TF24_beta2:

  exponent for the effect of hydraulic risk (unitless)

- jmax_25:

  maximum rate of electron transport at 25 C (umol m^-2 s^-1)

- phi_J:

  quantum yield of electron transport per ABSORBED photon (mol mol^-1);
  J reads phi_J \* alpha_PAR\_ \* PPFD. Was \`a\` (incident basis)
  before phylloptim 0.13.0: phi_J = a / alpha_PAR\_.

- curv_fact_elec_trans:

  curvature factor for the light response curve (unitless)

- curv_fact_colim:

  curvature factor for the colimited photosynthesis equation

- GSS_tol_abs:

  tolerance parameter for golden section search

- vulnerability_curve_ncontrol:

  number of points for pre-calculating vulnerability curve

- ci_abs_tol:

  absolute tolerance value for root-solving ci

- ci_niter:

  maximum number of iterations for root-solving ci

- TF24_cost_scale:

  cost parameter for the TF24 profit model (umol m^-2 s^-1)
