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
