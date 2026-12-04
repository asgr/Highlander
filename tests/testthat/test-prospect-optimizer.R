# Integration tests: Optimizer variants on realistic noisy ProSpect SED fits.
# These are SLOW (each fit ~1-3 min) and need ProSpect + ProSpectData + nloptr,
# so they are skipped unless HIGHLANDER_PROSPECT_TESTS=1 is set. Run with:
#   HIGHLANDER_PROSPECT_TESTS=1 Rscript -e 'testthat::test_local()'
# The full starting-point x noise-realisation grid lives in
# inst/benchmarks/prospect-optimizer-grid.R (run detached, not under testthat).

skip_if_not(Sys.getenv("HIGHLANDER_PROSPECT_TESTS") == "1",
            "set HIGHLANDER_PROSPECT_TESTS=1 to run ProSpect integration tests")
skip_if_not_installed("ProSpect")
skip_if_not_installed("ProSpectData")
skip_if_not_installed("nloptr")
skip_if_not_installed("celestial")

prospect_fixture <- function(noise_seed = 9127) {
  suppressMessages({
    library(ProSpect); library(ProSpectData); library(celestial)
  })
  data("BC03lr", package = "ProSpectData", envir = environment())
  data("Dale_NormTot", package = "ProSpectData", envir = environment())
  data("pivwave", package = "ProSpect", envir = environment())
  BC03lr <- get("BC03lr", envir = environment())
  Dale_NormTot <- get("Dale_NormTot", envir = environment())
  pivwave <- get("pivwave", envir = environment())

  redshift <- 0.1
  filters <- c("u_SDSS", "g_SDSS", "r_SDSS", "i_SDSS", "Z_VISTA", "Y_VISTA",
               "J_VISTA", "H_VISTA", "K_VISTA", "W1_WISE", "W2_WISE")
  filtout <- lapply(filters, function(i) approxfun(ProSpect::getfilt(i)))
  temppiv <- pivwave[pivwave$filter %in% filters, ]
  agemax <- 13.3e9 - cosdistTravelTime(z = redshift, H0 = 67.8, OmegaM = 0.308) * 1e9
  LumDist_Mpc <- cosdistLumDist(z = redshift, H0 = 67.8, OmegaM = 0.308)

  inpar <- c(mSFR = 0.3, mpeak = 0.7, mperiod = 0.3, mskew = 0.3,
             tau_birth = 0, tau_screen = -0.5,
             alpha_SF_birth = 1, alpha_SF_screen = 3)
  genSED <- ProSpectSED(massfunc = massfunc_snorm_trunc,
                        mSFR = 10^inpar[1], mpeak = 10^inpar[2],
                        mperiod = 10^inpar[3], mskew = inpar[4],
                        tau_birth = 10^inpar[5], tau_screen = 10^inpar[6],
                        alpha_SF_birth = inpar[7], alpha_SF_screen = inpar[8],
                        z = redshift, Z = Zfunc_massmap_lin, filtout = filtout,
                        Dale = Dale_NormTot, speclib = BC03lr, agemax = agemax,
                        magemax = agemax / 1e9, sparse = 1, waveout = NULL)
  set.seed(noise_seed)
  fluxerr <- genSED$Photom * 0.1
  flux <- genSED$Photom + rnorm(length(filters), sd = fluxerr)
  flux_input <- data.frame(filter = temppiv$filter, pivwave = temppiv$pivwave,
                           flux = flux, fluxerr = fluxerr)

  lower <- c(-4, -2, -1, -0.5, -2.5, -2.5, 0, 0)
  upper <- c(3, 1, 1, 1, 1.5, 1, 4, 4)
  Data <- list(flux = flux_input,
               arglist = list(z = redshift, massfunc = massfunc_snorm_trunc,
                              agemax = agemax, magemax = agemax / 1e9,
                              Z = Zfunc_massmap_lin, LumDist_Mpc = LumDist_Mpc,
                              sparse = 1, waveout = NULL),
               speclib = BC03lr, Dale = Dale_NormTot, filtout = filtout,
               SFH = SFHfunc, parm.names = names(inpar),
               logged = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE),
               intervals = list(lo = lower, hi = upper), fit = "LD",
               mon.names = "LP", N = length(filters), like = "norm",
               verbose = FALSE)
  list(Data = Data, inpar = inpar, lower = lower, upper = upper)
}

test_that("CMA+BOBYQA beats plain CMA on a noisy ProSpect fit from the midpoint", {
  fx <- prospect_fixture()
  badpar <- (fx$lower + fx$upper) / 2
  names(badpar) <- names(fx$inpar)

  plain <- Highlander(badpar, Data = fx$Data, likefunc = ProSpect::ProSpectSEDlike,
                      Niters = c(100, 0), optim_iters = 1, seed = 666,
                      parm.names = names(fx$inpar))
  polished <- Highlander(badpar, Data = fx$Data, likefunc = ProSpect::ProSpectSEDlike,
                         Niters = c(100, 0), optim_iters = 1, seed = 666,
                         parm.names = names(fx$inpar), Optimizer = "CMA+BOBYQA")

  # Polish must not hurt, and should recover chi2 ground: with 11 noisy bands
  # the optimum sits near chi2 ~ 0-3; plain CMA(100) typically leaves > 3.
  expect_gte(polished$LP, plain$LP - 1e-6)
  expect_gt(polished$LP, plain$LP + 0.1)
  expect_true(is.finite(polished$LP))
  # alpha_SF_screen is the classic CMA straggler: polish should move it toward
  # the well-fit region (truth 3, but noisy optimum can differ; assert the
  # polished LP dominates, which is the operational requirement).
  expect_equal(polished$best, "CMA+BOBYQA")
  expect_gt(polished$CMA_last$polish$neval, 0)
})

test_that("CMA+BOBYQA never does worse than plain CMA from diverse starts", {
  # The full noisy surface is mildly multimodal (SFH shape degeneracies), so
  # different starts can legitimately land in different basins ~1-3 nats
  # apart. The operational guarantee we test here is the per-start one:
  # polishing must never degrade the CMA result, and must strictly help on
  # at least one start. Basin convergence across starts is studied in the
  # slow grid (inst/benchmarks/prospect-optimizer-grid.R), not asserted here.
  fx <- prospect_fixture(noise_seed = 4523)
  set.seed(8017)
  starts <- rbind(
    mid = (fx$lower + fx$upper) / 2,
    truth = fx$inpar,
    lhs::randomLHS(2, 8) %*% diag(fx$upper - fx$lower) +
      matrix(fx$lower, 2, 8, byrow = TRUE)
  )
  gains <- vapply(seq_len(nrow(starts)), function(i) {
    plain <- Highlander(starts[i, ], Data = fx$Data,
                        likefunc = ProSpect::ProSpectSEDlike,
                        Niters = c(100, 0), optim_iters = 1, seed = 666,
                        parm.names = names(fx$inpar))
    polished <- Highlander(starts[i, ], Data = fx$Data,
                           likefunc = ProSpect::ProSpectSEDlike,
                           Niters = c(100, 0), optim_iters = 1, seed = 666,
                           parm.names = names(fx$inpar), Optimizer = "CMA+BOBYQA")
    expect_gte(polished$LP, plain$LP - 1e-6)
    polished$LP - plain$LP
  }, numeric(1))
  expect_gt(max(gains), 0.1)
})