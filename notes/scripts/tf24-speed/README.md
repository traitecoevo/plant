# TF24 speed harness

These scripts count what TF24 runs on fieldtrial's parameter sets cost in solver attempts, and what accuracy they give, under the root profile, odelia version and soil tolerance being weighed for the TF24 re-bless batch (traitecoevo/plant#920, #923). An attempt is an accepted step or a rejected one, and each costs a step's rate evaluations, so a run attempts `length(res$solver$ode_times) - 1 + res$solver$ode_rejections` steps (see `?run`).

## Two library stacks

Build two scratch libraries, each holding odelia, phylloptim, plant and fieldtrial, and install nothing into the site library. They differ only in odelia: one has v0.12.7 and the other 0.12.9 (traitecoevo/odelia#115). plant pins odelia exactly in `LinkingTo`, so build each stack from a plant whose `DESCRIPTION` names that odelia, editing a scratch copy for the version it does not name. phylloptim and plant compile odelia's headers, so build them again against each odelia, after deleting `src/*.o` and `src/*.so`:

```sh
: "${LIB:?set LIB to the scratch library}"  # an empty --library installs into the site library
for pkg in odelia phylloptim plant fieldtrial; do
  R_LIBS=$LIB MAKEFLAGS=-j4 R CMD INSTALL --preclean --library=$LIB <source of $pkg>
done
```

Then point the scripts at them: `export TF24_LIB_0127=<lib with odelia 0.12.7> TF24_LIB_0129=<lib with 0.12.9>`.

## Running

`Rscript run_one.R <arm> <set> <years> <out.rds> [threads]` runs one arm on one set to one horizon and saves the counts, the result and what was in effect (eta, soil layer widths, control fields, package versions and commits, load average before and after). The arms are listed at the top of the script; each requires an odelia version and loads the matching library, and the script stops if the eta or control in effect is not the arm's. REF is the reference, at `ode_tol_rel = ode_tol_abs = 1e-7`.

`Rscript make_table.R <dir of rds> [out.md]` tabulates every saved run with its error in offspring and tallest height against REF at the same set and horizon.

`Rscript ff16_check.R run <lib> <out.rds>`, once per stack, then `Rscript ff16_check.R compare <a.rds> <b.rds>`, checks that FF16, which has no substepped subsystem, is bit-identical between the two stacks.

A run takes about 300 MB. Steps and attempts are exact, but wall times are indicative only while other work shares the machine.
