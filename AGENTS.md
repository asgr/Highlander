# Highlander package guide

## Package structure

- `R/` contains the package functions. `Highlander()` coordinates CMA-ES and
  LaplacesDemon; `Lowlander()` performs an initial Latin-hypercube search;
  `Lowlander_Z.R` contains helpers for reusing Lowlander results; and
  `Specs_help()` builds algorithm-specific LaplacesDemon settings.
- `man/` contains the package reference documentation, and `vignettes/` contains
  longer usage examples.
- `inst/benchmarks/` contains the slow benchmark scripts behind the
  *Choosing the Initial Optimiser* vignette (see below).
- `tests/testthat/` contains the package's unit tests. Testthat edition 3 is
  configured in `DESCRIPTION`.

## Defaults (since v0.5.0)

- The MCMC `Algorithm` default is **DRAM**, not CHARM (both in `Highlander()`
  and `Specs_help()`). Benchmarks showed 40-85x more effective samples per
  likelihood evaluation on correlated ProSpect/ProFuse posteriors. CHARM
  remains supported via `Algorithm = 'CHARM'`.
- `Specs_help()` sets `Adaptive = min(1000, floor(Iterations/2))` for the
  adaptive Metropolis family (AM/AMM/DRAM/INCA). Do not hardcode a fixed
  `Adaptive`: LaplacesDemon silently disables adaptation when
  `Adaptive > Iterations`, which froze DRAM at the default
  `Niters = c(100, 100)`. Pass `Iterations` through to `Specs_help()`;
  `Highlander()` rebuilds auto-generated Specs for the final `NfinalMCMC`
  pass (user-supplied Specs are never rewritten).
- The initial-phase `Optimizer` default is `'CMA'` (legacy behaviour);
  `'CMA+BOBYQA'` is the recommended setting for SED/structural fitting.
  The polish is accepted only on strict improvement. BOBYQA variants need
  the suggested `nloptr` package.

## Benchmark scripts (`inst/benchmarks/`)

- `prospect-optimizer-grid.R`, `artificial-optimizer-grid.R`,
  `profuse-optimizer-grid.R` — optimiser comparisons;
  `sampler-shootout.R` (ProSpect MCMC shootout, one algorithm tag per
  invocation) and `profuse-sampler-confirmation.R` (CHARM vs DRAM, tags
  `pf_charm`/`pf_dram`/`pf_dram_s2`) — sampler comparisons.
- All are slow (minutes to hours per cell), cache results per cell, and are
  restartable. Run them detached (`nohup Rscript ... &`), never under
  testthat. Cache dirs are configurable via `HIGHLANDER_*_DIR` env vars.
- ProFuse/ProFit scripts need `KMP_DUPLICATE_LIB_OK=TRUE OMP_NUM_THREADS=1`
  on machines with dual libomp installs (Homebrew + R bundled), otherwise
  they segfault.
- The vignette builds from `vignettes/optimizer-benchmark-data.rds`, a
  compact bundle of these caches; update the bundle when adding results
  rather than re-running grids at build time.

## Tests and checks

- Run the unit tests from the repository root with
  `Rscript -e 'testthat::test_local()'`.
- ProSpect integration tests (`test-prospect-optimizer.R`) are skipped
  unless `HIGHLANDER_PROSPECT_TESTS=1` is set; they need ProSpect,
  ProSpectData, nloptr, and celestial.
- Run the full package check with `R CMD build .` followed by
  `R CMD check --no-manual --as-cran Highlander_*.tar.gz`. Caution:
  `R CMD build` copies the whole directory before applying
  `.Rbuildignore`, and `.Rproj.user/` can hold huge orphaned RStudio
  session caches (100s of GB). If so, rsync the tree to a scratch dir
  excluding `.Rproj.user`/`.git` and build there.
- Keep unit tests deterministic and fast. Prefer supplied Latin-hypercube
  matrices and small function inputs over random designs or full sampler runs.
- The `R-CMD-check` GitHub Actions workflow runs `R CMD check`, which includes
  the testthat suite. Add separate CI test steps only if they provide coverage
  that the package check does not.

## Change guidance

- Keep user-facing function behavior and argument defaults aligned with the
  reference documentation and README examples.
- When changing exported functions, update their reference documentation and
  add or adjust focused testthat coverage.
- Avoid tests that require a long MCMC/CMA optimization run when the same
  behavior can be checked with a small deterministic unit test.
