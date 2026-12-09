# Highlander (development)

## Bug fixes

* `Lowlander()`'s `liketype` now defaults to `NULL` (auto-detect) instead
  of `'min'`. The old default silently kept the *worst* samples whenever
  users followed the documented pattern of wrapping an LD-style function
  to return `$LP`: LP is a log-posterior to maximise, but `'min'` kept the
  smallest values (measured: best-sample LP of -1.5e9 instead of -106 on
  an 8-parameter ProSpect mock). With `NULL`, Lowlander infers the
  convention from the sample values — any finite value below -2 implies a
  log-likelihood (Chi^2-style costs are bounded below by ~0) — and
  messages which convention it assumed. Explicit `'min'`/`'max'` behave
  exactly as before. The *MCMC Algorithms in LaplacesDemon* vignette's
  seeding example now uses `'max'` for the `$LP` wrapper.
* `Lowlander()`'s "too few plausible points kept" error now computes the
  design that would work: it names `ceiling((Npar + 2) / pcut)` as the
  minimum `Nsamp` and shows what `'auto'` would draw. A fixed `Nsamp`
  that works at 8 parameters can fail at 16 (keeps ~`pcut * Nsamp`
  points but needs `Npar + 2`), and the old message ("Try increasing
  Nsamp or pcut") did not say by how much.
* Fixed a duplicated `likefunc`/`Data` argument in the `Lowlander()`
  help-page example, which errored if run as written.
* `Specs_help()` no longer leaves `Z = NULL` for AIES/DEMC when a
  supplied Lowlander object has no usable kept samples (e.g. every kept
  output non-finite). Previously LaplacesDemon then fell back to its
  `GIV()` generator, which probes Normals with means in [-100, 100],
  gives up on restricted likelihoods, and aborts with the opaque "NAs
  are not allowed in subscripted assignments". The fallback now spreads
  distinct walkers evenly through the Lowlander plausible box (with a
  message noting these points are in-bounds but not likelihood-
  verified). A usable Lowlander still seeds from the kept samples, and
  no Lowlander at all still leaves `Z = NULL` as before.

## Dependency cleanup

* Removed the unused `ParmOff` dependency from `Imports:` and
  `NAMESPACE`. Nothing in the package calls it: it was added in a
  NAMESPACE-only commit after the code that used it had gone.
  `ProSpectSEDlike` still needs ParmOff, but that is ProSpect's
  dependency to declare, not Highlander's, and the Quick-Fit vignette
  no longer loads it explicitly.

## New features

* `Specs_help()` supports the new **Barker** (Barker proposal) and
  **gHMC** (generalized HMC with ChEES step-size adaptation) samplers
  added in LaplacesDemon 17.0.0, returning their full default Specs
  (`epsilon = NULL` enables step-size adaptation). Both are
  gradient-based; Barker is robust to heterogeneous parameter scales,
  gHMC is a nearly tuning-free alternative to NUTS.
* `Specs_help()`'s RJ template now includes `birth = NULL` (the default
  unit-ball birth distribution). Pass
  `birth = list(dist = 'norm', sd = s)` for full-support N(0, s^2)
  births, which is more efficient when the target has substantial mass
  outside (-1, 1) (LaplacesDemon >= 17.0.0).
* The *MCMC Algorithms in LaplacesDemon* vignette documents Barker,
  gHMC, and the RJ `birth` option.

## Bug fixes

* `Specs_help()` no longer lets R's partial argument matching swallow
  Specs overrides: `A = 5000` was bound to the `Algorithm` formal (and
  `L = 20` to `Lowlander`), shifting every positional argument and
  crashing with "$ operator is invalid for atomic vectors". This
  affected every algorithm with an `A` spec (AFSS, HMCDA, MALA, NUTS,
  OHSS, UESS, and the new Barker/gHMC) or `L` spec (HMC, AHMC, THMC).
  The signature is now `Specs_help(..., Algorithm, Data, ...)` with
  positional compatibility preserved; named arguments must use exact
  names.
* `Specs_help()` now passes a user-supplied `alpha.star` through for CHARM
  and HARM instead of replacing it with a hardcoded 0.234. Previously
  `Specs_help('CHARM', alpha.star = 0.44)` silently ran adaptive CHARM at
  0.234. For HARM, supplying only `B` (blocks) no longer silently enables
  adaptation: `alpha.star` stays `NA` (the non-adaptive branch) unless
  explicitly given. With no arguments both still return `NULL`.
* `Specs_help()`'s RJ template is now sized to the parameter count (from
  `Data` or a Lowlander object): `parm.p`, `selectable` and `selected` are
  vectors of the right length and `bin.n` equals the parameter count.
  The old scalar/`NULL` template hit LaplacesDemon's length rewrites and
  its `bin.n = 1` cap made the setup degenerate. Note that in corrected
  LaplacesDemon (>= 16.1.8 with the sampler fixes), `bin.n` caps the number
  of selected *selectable* parameters; non-selectable parameters do not
  count against it.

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