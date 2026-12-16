# The frozen TF24 trade-offs plant tests against

The trade-off function TF24's defaults were tuned with, frozen when the
recommended trade-offs moved to the fieldtrial package. Reached through
[`default_hyperpar`](https://traitecoevo.github.io/plant/reference/default_parameters.md)`("TF24", ...)`,
and shared by TF24f, TF24t and TF24w; not for direct use. It derives
`k_l` from `lma`; `d_I`, `TF24_cost_scale`, `k_s`, `r_s` and `r_b` from
`rho`; `a_f3` from `omega`; `stem_P50`, `stem_c`, `stem_b` and
`psi_crit` from `K_s`; and `r_l` from `lma`, `vcmax_25` and `jmax_25`,
through leaf nitrogen (Dong et al. 2022): twelve parameters. TF24's C++
default `stem_P50` is this function's value at the default `K_s`, so a
strategy built from traits and the bare default share one curve.

## Usage

``` r
frozen_TF24_hyperpar(
  lma_0 = 0.1978791,
  B_kl1 = 0.4565855,
  B_kl2 = 1.71,
  rho_0 = 608,
  B_dI1 = 0.01,
  B_dI2 = 0,
  B_hks1 = 7.5,
  B_hks2 = 0,
  B_ks1 = 0.2,
  B_ks2 = 0,
  B_rs1 = 4012,
  B_rb1 = 2 * 4012,
  B_f1 = 3,
  a_lf1 = 0.535,
  B_lf1 = 0.009,
  B_lf2 = 0.004,
  B_lf3 = 8e-04,
  B_lf4 = 21000,
  B_lf5 = 40000,
  latitude = 0,
  B_Hv1 = 0.365915653419241,
  B_Hv2 = -0.2,
  B_c1 = 2.04,
  B_c2 = 0
)
```

## Arguments

- lma_0:

  Central (mean) value for leaf mass per area \[kg /m2\]

- B_kl1:

  Rate of leaf turnover at lma_0 \[/yr\]

- B_kl2:

  Scaling slope for phi in leaf turnover \[dimensionless\]

- rho_0:

  Central (mean) value for wood density \[kg /m3\]

- B_dI1:

  Rate of instantaneous mortality at rho_0 \[/yr\]

- B_dI2:

  Scaling slope for wood density in intrinsic mortality
  \[dimensionless\]

- B_hks1:

  Intercept for the TF24_cost_scale ~ rho relationship at rho_0
  \[dimensionless\]

- B_hks2:

  Scaling slope for rho in the TF24_cost_scale relationship
  \[dimensionless\]

- B_ks1:

  Rate of sapwood turnover at rho_0 \[/yr\]

- B_ks2:

  Scaling slope for rho in sapwood turnover \[dimensionless\]

- B_rs1:

  CO_2 respiration per unit sapwood volume \[mol / yr / m3 \]

- B_rb1:

  CO_2 respiration per unit sapwood volume \[mol / yr / m3 \]

- B_f1:

  Cost of seed accessories per unit seed mass \[dimensionless\]

- a_lf1:

  intercept for empirical relationship between narea and vcmax, lma
  (Dong et al. 2022)

- B_lf1:

  Beta coefficient for empirical relationship between narea_ls ~ lma
  \[g/m2\] (Dong et al. 2022)

- B_lf2:

  Beta coefficient for empirical relationship between narea_lp ~ vcmax
  \[g/m2\] (Dong et al. 2022)

- B_lf3:

  Beta coefficient for empirical relationship between narea_lp ~ jmax
  \[umol / m2 / s\] (Dong et al. 2022)

- B_lf4:

  CO_2 respiration per unit structural leaf nitrogen \[mol / yr / kg\]

- B_lf5:

  CO_2 respiration per unit photosynthetic leaf nitrogen \[mol / yr /
  kg\]

- latitude:

  degrees from equator (0-90), used in solar model \[deg\]

- B_Hv1:

  p50 at terminal-segment K_s = 1 \[-MPa\]. The relation is keyed on a
  tip conductivity rather than a whole-stem one, so the intercept
  describes a different physical quantity than it did before the stem
  path integral existed; it was re-anchored to hold stem_P50 fixed at
  the default parameters. Whether the Ks-p50 relation should be keyed on
  tip conductivity at all is open – twig segments are what people
  usually measure.

- B_Hv2:

  Scaling slope for K_s in p50 \[dimensionless\]

- B_c1:

  Shape parameter stem_c of the vulnerability curve at stem_P50 = 0
  \[dimensionless\]

- B_c2:

  Scaling slope for stem_P50 in the vulnerability-curve shape parameter
  stem_c \[dimensionless\]

## Value

A trade-off closure `f(m, s, filter = TRUE)`.
