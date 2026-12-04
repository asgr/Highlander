# Highlander 0.5.0

## Breaking changes

* The default MCMC `Algorithm` is now **DRAM** (Delayed Rejection Adaptive
  Metropolis), replacing CHARM. On correlated SED (ProSpect, 8 parameters)
  and joint structural+SED (ProFuse, 16 parameters) posteriors, DRAM produced
  ~83x and ~41-66x more effective samples per likelihood evaluation than
  CHARM respectively (minimum parameter ESS per 1000 evaluations); on
  ProFuse it reached 5-8x higher minimum ESS in ~8x fewer evaluations.
  CHARM remains fully supported via `Algorithm = 'CHARM'`.
  See the *Choosing the Initial Optimiser* vignette for the benchmarks.
  `Specs_help()`'s default `Algorithm` likewise changed to `'DRAM'`.

## Bug fixes

* `Specs_help()` previously hardcoded `Adaptive = 1000` for the adaptive
  Metropolis family (AM, AMM, DRAM, INCA). LaplacesDemon clamps `Adaptive`
  to `Iterations + 1` whenever it exceeds the run length, which silently
  disables adaptation: at the default `Niters = c(100, 100)` these samplers
  never adapted and could freeze entirely (acceptance ~0.05, ESS ~0 on
  correlated targets). `Adaptive` now defaults to
  `min(1000, floor(Iterations/2))`: short runs adapt halfway through, long
  runs keep the historical start at 1000. Pass `Iterations` to `Specs_help()`
  (Highlander does this automatically) or override `Adaptive` explicitly.
* Auto-generated `Specs` are now rebuilt when the final MCMC pass length
  (`NfinalMCMC`) differs from `Niters[2]`, also without a Lowlander object,
  so run-length-dependent Specs (DEMC's `Z`, the adaptive family's
  `Adaptive`) always match the pass they run in. User-supplied Specs are
  still never rewritten.

## New features

* New `Optimizer` argument selecting the initial-phase optimisation strategy:
  `'CMA'` (default, unchanged legacy behaviour), `'CMA+BOBYQA'` /
  `'CMA+L-BFGS-B'` (CMA-ES global pass plus a local polish), `'BOBYQA'` /
  `'L-BFGS-B'` (local only, for trusted starts), or `'none'`. The polish is
  only accepted when it strictly improves the objective, so it can never
  make a fit worse. Recommended for SED/structural fitting:
  `Optimizer = 'CMA+BOBYQA'`. Requires the suggested `nloptr` package for
  the BOBYQA variants. Polish controls via `POLISHargs`.
* New vignette *Choosing the Initial Optimiser: CMA-ES, Local Polish, and
  BOBYQA* with the optimiser and sampler benchmarks behind these defaults.
* Benchmark scripts for the optimiser grids, sampler shootout, and ProFuse
  sampler confirmation ship in `inst/benchmarks/`.

# Highlander 0.4.0

* `Lowlander()` Latin-hypercube pre-pass and `Lowlander` argument to
  `Highlander()`, seeding Specs and starting values from plausible samples.
* `Specs_help()` builds algorithm-specific LaplacesDemon settings.
* Multicore support via `cores` (independent multi-start chains).
* Generic `prior` argument propagated through CMA and MCMC phases.