test_that("Specs_help provides algorithm defaults and seeds ensemble samplers", {
  data <- list(parm.names = c("first", "second"))
  lowlander <- lowlander_fixture()

  expect_null(Specs_help("CHARM", data))

  aies <- Specs_help("AIES", data, Lowlander = lowlander, Nc = 5, CPUs = 2)
  expect_equal(aies$Nc, 6L)
  expect_equal(dim(aies$Z), c(6, 2))
  expect_true(all(aies$Z[, 1] >= lowlander$lower[1] &
                  aies$Z[, 1] <= lowlander$upper[1]))

  demc <- Specs_help("DEMC", data, Lowlander = lowlander,
                     Iterations = 12, Thinning = 2)
  expect_equal(dim(demc$Z), c(7, 2, 4))
  expect_true(all(demc$Z[, 1, ] >= lowlander$lower[1] &
                  demc$Z[, 1, ] <= lowlander$upper[1]))
})

test_that("Specs_help caps the adaptive-Metropolis start at half the run length", {
  data <- list(parm.names = c("first", "second"))

  # LaplacesDemon disables adaptation when Adaptive > Iterations, so a fixed
  # Adaptive = 1000 froze these samplers at short default budgets. The start
  # is min(1000, floor(Iterations/2)): scaled down for short runs, historical
  # 1000 kept for long ones (late adaptation wastes isotropic-proposal iters).
  for (alg in c("AM", "AMM", "DRAM", "INCA")) {
    expect_equal(Specs_help(alg, data, Iterations = 100)$Adaptive, 50, info = alg)
    expect_equal(Specs_help(alg, data, Iterations = 1000)$Adaptive, 500, info = alg)
    expect_equal(Specs_help(alg, data, Iterations = 10000)$Adaptive, 1000, info = alg)
    # Unknown run length falls back to the historical fixed start.
    expect_equal(Specs_help(alg, data)$Adaptive, 1000, info = alg)
  }

  # User override still wins.
  expect_equal(Specs_help("DRAM", data, Iterations = 100, Adaptive = 20)$Adaptive, 20)
})

test_that("Specs_help passes user alpha.star through for CHARM and HARM", {
  data <- list(parm.names = c("first", "second"))

  # No dots: NULL keeps LaplacesDemon's non-adaptive default.
  expect_null(Specs_help("CHARM", data))
  expect_null(Specs_help("HARM", data))

  # User value must survive (previously hardcoded to 0.234).
  expect_equal(Specs_help("CHARM", data, alpha.star = 0.44),
               list(alpha.star = 0.44))
  expect_equal(Specs_help("HARM", data, alpha.star = 0.3)$alpha.star, 0.3)

  # NA explicitly requests the non-adaptive branch.
  expect_true(is.na(Specs_help("CHARM", data, alpha.star = NA)$alpha.star))

  # HARM: B alone must not silently enable adaptation; B passes through.
  b <- list(1, 2)
  harm <- Specs_help("HARM", data, B = b)
  expect_true(is.na(harm$alpha.star))
  expect_equal(harm$B, b)
  harm <- Specs_help("HARM", data, alpha.star = 0.3, B = b)
  expect_equal(harm$alpha.star, 0.3)
  expect_equal(harm$B, b)
})

test_that("Specs_help spreads walkers through the box when kept samples are unusable", {
  data <- list(parm.names = c("first", "second"))
  # A Lowlander object whose kept outputs are all non-finite: Lowlander_Z
  # returns NULL. Previously Z stayed NULL and LaplacesDemon fell back to
  # GIV(), which aborts on restricted likelihoods ("NAs are not allowed in
  # subscripted assignments"). The fallback must give in-bounds, distinct
  # walkers instead.
  dead <- lowlander_fixture()
  dead$output[] <- Inf

  aies <- suppressWarnings(suppressMessages(
    Specs_help("AIES", data, Lowlander = dead)))
  expect_false(is.null(aies$Z))
  expect_equal(dim(aies$Z), c(aies$Nc, 2))
  expect_true(all(aies$Z[, 1] >= dead$lower[1] & aies$Z[, 1] <= dead$upper[1]))
  expect_true(all(aies$Z[, 2] >= dead$lower[2] & aies$Z[, 2] <= dead$upper[2]))
  expect_equal(anyDuplicated(as.data.frame(aies$Z)), 0L)
  expect_message(
    suppressWarnings(Specs_help("AIES", data, Lowlander = dead)),
    "uniform spread through the Lowlander box"
  )

  demc <- suppressWarnings(suppressMessages(
    Specs_help("DEMC", data, Lowlander = dead, Iterations = 20, Thinning = 1)))
  expect_false(is.null(demc$Z))
  expect_equal(dim(demc$Z), c(21, 2, demc$Nc))
  expect_true(all(demc$Z[, 1, ] >= dead$lower[1] &
                  demc$Z[, 1, ] <= dead$upper[1]))

  # A usable Lowlander still seeds from the kept samples, not the fallback.
  good <- Specs_help("AIES", data, Lowlander = lowlander_fixture())
  expect_true(all(good$Z[, 1] %in% lowlander_fixture()$latin_mod[, 1]))

  # No Lowlander at all: unchanged behaviour (NULL, LaplacesDemon decides).
  expect_null(Specs_help("AIES", data)$Z)
})

test_that("Specs_help sizes the RJ template to the parameter count", {
  data <- list(parm.names = c("first", "second", "third"))
  specs <- suppressMessages(Specs_help("RJ", data))
  expect_equal(specs$bin.n, 3)
  expect_length(specs$parm.p, 3)
  expect_equal(specs$selectable, c(1, 1, 1))
  expect_equal(specs$selected, c(1, 0, 0))

  # Without Data the template falls back to one parameter.
  specs <- suppressMessages(Specs_help("RJ"))
  expect_equal(specs$bin.n, 1)
  expect_length(specs$parm.p, 1)

  # User overrides still win.
  specs <- suppressMessages(Specs_help("RJ", data, bin.n = 2,
                                       selectable = c(1, 0, 1)))
  expect_equal(specs$bin.n, 2)
  expect_equal(specs$selectable, c(1, 0, 1))
})

test_that("Specs_help scales Griddy-Gibbs grids to plausible bounds", {
  data <- list(parm.names = c("first", "second"))
  specs <- Specs_help("AGG", data, Lowlander = lowlander_fixture())

  expect_length(specs$Grid, 2)
  expect_equal(specs$Grid[[1]][1], -0.75)
  expect_equal(specs$Grid[[1]][length(specs$Grid[[1]])], 0.75)
  expect_null(specs$dparm)
})

test_that("Specs_help supports Barker and gHMC defaults and overrides", {
  data <- list(parm.names = c("first", "second"))

  barker <- Specs_help("Barker", data)
  expect_equal(barker, list(A = 1e7, alpha.star = 0.574, delta = 1,
                            epsilon = NULL))

  ghmc <- Specs_help("gHMC", data)
  expect_equal(ghmc, list(epsilon = NULL, Lmax = 10, alpha = 0.9, A = 1e7))

  # NULL epsilon survives the dots-merge (list assignment must not delete it).
  expect_null(Specs_help("Barker", data, epsilon = NULL)$epsilon)
  expect_null(Specs_help("gHMC", data, epsilon = NULL)$epsilon)

  # Overrides pass through.
  b <- Specs_help("Barker", data, A = 5000, epsilon = 0.5)
  expect_equal(b$A, 5000)
  expect_equal(b$epsilon, 0.5)
  g <- Specs_help("gHMC", data, Lmax = 20, alpha = 0)
  expect_equal(g$Lmax, 20)
  expect_equal(g$alpha, 0)

  # Typos warn rather than silently dropping.
  expect_warning(Specs_help("gHMC", data, LMax = 20), "unknown argument")

  # The returned Specs must be accepted by LaplacesDemon itself (>= 17.0.0).
  skip_if_not_installed("LaplacesDemon", minimum_version = "17.0.0")
  Model <- function(parm, Data) {
    LP <- sum(dnorm(parm, log = TRUE))
    list(LP = LP, Dev = -2 * LP, Monitor = LP, yhat = NULL, parm = parm)
  }
  DataLD <- list(parm.names = c("first", "second"), mon.names = "LP", N = 2)
  for (alg in c("Barker", "gHMC")) {
    fit <- LaplacesDemon::LaplacesDemon(Model, DataLD, c(0, 0),
             Iterations = 50, Thinning = 1, Algorithm = alg,
             Specs = Specs_help(alg, DataLD), Status = 1000,
             LogFile = tempfile())
    expect_true(all(is.finite(fit$Dev)))
  }
})

test_that("Specs_help does not partial-match Specs overrides onto formals", {
  data <- list(parm.names = c("first", "second"))

  # A= used to bind to Algorithm, L= to Lowlander, shifting positional args.
  expect_equal(Specs_help("NUTS", data, A = 100)$A, 100)
  expect_equal(Specs_help("HMC", data, L = 20)$L, 20)
  expect_equal(Specs_help("AFSS", data, A = 50)$A, 50)

  # Positional compatibility: Algorithm and Data still work unnamed,
  # including after an exact-named formal.
  expect_equal(Specs_help("DRAM", data, Adaptive = 20)$Adaptive, 20)
  expect_equal(Specs_help(Algorithm = "DRAM", data, Adaptive = 20)$Adaptive, 20)
  expect_equal(Specs_help("DEMC", data, Iterations = 12, Thinning = 2,
                          Nc = 4)$Nc, 4)
  expect_error(Specs_help("DRAM", data, NULL, NULL, NULL, NULL),
               "Too many positional")
})

test_that("Specs_help RJ template exposes the birth option", {
  data <- list(parm.names = c("first", "second"))
  specs <- suppressMessages(Specs_help("RJ", data))
  expect_true("birth" %in% names(specs))
  expect_null(specs$birth)

  b <- list(dist = "norm", sd = 3)
  specs <- suppressMessages(Specs_help("RJ", data, birth = b))
  expect_equal(specs$birth, b)
})
