# Measurements — plant

Where plant's baselines live, what may re-bless them, how a build is validated, and how a speed claim is measured. [hazards.md](hazards.md) holds the invariants; [agents.md](../agents.md) the standing guide.

## Baselines

Each of these is compared bit for bit or at a stated tolerance by a test. None moves without a deliberate re-bless, in its own commit, with the before-and-after in the PR and, where the science changed, a `scientific_version` bump (agents.md §7). The tolerances follow the family's [accuracy contract](https://github.com/traitecoevo/plant-meta/blob/main/governance/accuracy-contract.md): a regression snapshot of anything a stand run produced is held to 1e-4 on every platform, and a test that has to be re-blessed is loosened to the contract in the same PR.

| Baseline | What it pins | Read by | Re-blessed by |
|---|---|---|---|
| `tests/testthat/test_data/default_baseline.tsv` | the offspring, net reproduction ratios, tallest cohort and competition at the ground of six runs that use no opt-in feature (FF16, K93, FF16 with a harvest, an invasion, a resume, TF24), held to a relative 1e-4 on every platform | `test-default-baseline.R`, through `default_baseline_cases()` in `helper-default-baseline.R` | `Rscript scripts/capture-default-baseline.R` against an installed build, only when a value moves by more than the tolerance |
| `tests/testthat/reference/reference-gradient.tsv`, `reference-kinds.tsv` | the differenced reference the analytic leaf rows are refereed against, every step's reading, and which operating-point kinds each regime reached | `test-gradient-ladder-whole-run-difference.R` | `scripts/capture-reference-gradient.R`; read its header first, because the differenced implementation it used is gone |
| `tests/testthat/FF16_reference/` | FF16 against Daniel's original R implementation of the growth model | `test-model-ff16-reference-comparison.R` | not re-blessed: it is an independent implementation |
| `tests/testthat/_snaps/model-version.md` | each model's default `pars`, `control` and top-level science fields, against its `scientific_version` | `test-model-version.R` | `testthat::snapshot_accept("model-version")`, with the version bump |

Two of these skip on CRAN (the default baseline, and the drift guard, which is a snapshot), so a run with `NOT_CRAN` unset has no live gate on a version bump: check they ran before believing one.

The default baseline is a tolerance, so it does not show that a change moved no number. For that claim, run `Rscript scripts/capture-default-baseline.R --states <out.rds>` against a build of the base and a build of the head on one machine, and compare the two files with `identical()`: they hold each case's final ODE state and steps as well. CI keeps the values each platform produced as an artifact of every R-CMD-check run, `default-baseline-<os>`.

## Validating a build

Run the suite against an installed plant, not the checkout: `R_LIBS=<lib> make test-installed`, and read the "loaded from" line it prints. agents.md §8 explains each setting it makes. Build against odelia and phylloptim at the shas pinned in `DESCRIPTION`'s `Remotes:`, and `rm -f src/*.o` first whenever a `LinkingTo` dependency changed (agents.md §6). Compare the pass count with a control run of the same invocation on a reference build, never with a remembered number.

For C++ memory safety, `R-CMD-check.yaml` enables container bounds checking on every build and `sanitizers.yaml` runs monthly ASan + UBSan inside `rocker/r-devel-ubsan-clang`. See [plant-meta's memory-safety guide](https://github.com/traitecoevo/plant-meta/blob/main/governance/cpp-memory-safety.md) for the family's rules and local macOS `DYLD_INSERT_LIBRARIES` recipe (note `ASAN_OPTIONS=detect_leaks=0:detect_container_overflow=0` across uninstrumented `Rcpp`/`odelia` `.so` boundaries).

## Measuring speed

Wall-clock on a Mac swings by up to 20% between rounds of the same binary, so a speed claim needs evidence that does not rest on it:

- **The compiled objects** of base and head, built the same way without `-g`: byte-identical objects (`cmp`) prove a comment-only or dead-code change; where bytes differ, hashes of each function's normalised disassembly say which functions moved. Always with a positive control: change one constant a translation unit reads, and confirm the comparison reports it.
- **Instructions retired** for a fixed script, from `/usr/bin/time -l`, which repeats to within about 0.3% where wall-clock drifts.
- **Interleaved medians**, base and head alternated in one session, each build in its own library and one `Rscript` per build, since two builds of plant cannot load into one R session.

The `profile-plant` skill has the profiling workflow. `scripts/bench_run.R` times a stand run and `scripts/bench_gradient.R` a reverse sweep, each for FF16 or TF24; `run_plant_benchmarks()` times only FF16's run and schedule refinement. A change to TF24, to the reverse sweep or to anything phylloptim reaches needs those paths timed as well as FF16's.

## Cohorts on threads

`run(threads = )` must change no number, so its evidence is identity, not tolerance, and a time on its own is not evidence that the threads ran.

- **Identity.** `test-cohort-workers.R` compares a run on worker copies with the plain run by `identical()`, first with the cohorts dealt over three copies on one thread in reverse order (a negative `threads` on the runner), then on two threads. A run reports `cohorts_rated_on_workers`, and each comparison checks it is above zero: a run that quietly rated every cohort in the plain loop passes every other check.
- **Speed.** Time a long TF24 stand at 1, 2, 4 and 6 threads in alternating rounds, and report the step count and a digest of the final state beside each time. `threads = 1` is compared with `develop` by instructions retired, as any other change is.
- **Races.** ThreadSanitizer cannot see TBB's joins, and reports every write a worker made as racing with what the caller reads afterwards. Build plant with `-fsanitize=thread -DPLANT_PARALLEL_STD_THREADS`, which swaps the threads in `src/parallel.cpp` for `std::thread`s the sanitizer follows and leaves everything that reads and writes the model's state as it is. On macOS the sanitizer's runtime has to be loaded into R at start: `R CMD /usr/bin/env DYLD_INSERT_LIBRARIES=<libclang_rt.tsan_osx_dynamic.dylib> <R_HOME>/bin/exec/R --no-save -f <script>`.

## Solver agreement

`scripts/stochastic_expectation.R` measures how far the stochastic solver's mean stand sits from the deterministic stand as the patch area grows, for FF16, K93 and TF24, against an installed plant; its results are on #601. With competition the two need not agree on a finite patch, so it reports the gap in standard errors of the stochastic mean. Without competition they must agree exactly, which `test-stochastic-expectation.R` checks.

## Evaluation records kept in `notes/`

Each is a measured result, with the script that produced it. None runs on current code unless it says so.

| Record | What it decided |
|---|---|
| `notes/penman-monteith/step5-fick-vs-pm-evaluation.md` | the Penman-Monteith leaf energy balance changes leaf outputs enough, in the predicted places, to keep; re-run in October 2026 on plant `bd09645d` with `step5_fick_vs_pm.R` (its `Leaf(a = ...)` is now `phi_J`) |
| `notes/penman-monteith/sensitivity-results.md` | Penman-Monteith's answer depends on the boundary-layer resistance, net radiation and stand inputs nobody has calibrated: keep the core, default off; scripts `sensitivity_leaf.R`, `sensitivity_scm.R` |
| `notes/atls/gate-atls-vs-pm-evaluation.md` | the ATLS thermal-damage layer changes carbon gain materially and where predicted (July code); the method is `gate_atls_vs_pm.R` |
| `notes/atls/results-2026-07/` | the July viability runs, with `atls_demo_helpers-july.R` (July code) |
| `notes/scripts/soil_cascade/` | a standalone R replica of the soil cascade, needing no plant build, used for hazards 9 to 12 |
| `notes/scripts/continuous-patch-519/` at [`39319c5e`](https://github.com/traitecoevo/plant/tree/39319c5e/notes/scripts/continuous-patch-519) (removed since) | the continuous-patch pilot's fixed-point and long-patch runs; their results are in the #519 plan, in the history before #734, and the TF24 constant-rainfall stand was re-measured on #667 |
