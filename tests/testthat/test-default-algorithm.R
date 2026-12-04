# The v0.5.0 default MCMC algorithm is DRAM, with Adaptive scaled to the run
# length (a fixed Adaptive > Iterations silently disables adaptation).

bowl <- function(parm, Data) sum((parm - c(2, -1))^2)
bowl_data <- list(N = 1)

test_that("Highlander and Specs_help default to DRAM", {
  expect_equal(formals(Highlander)$Algorithm, "DRAM")
  expect_equal(formals(Specs_help)$Algorithm, "DRAM")
})

test_that("default run uses DRAM with Adaptive scaled to Niters[2]", {
  fit <- Highlander(parm = c(1.5, -0.5), Data = bowl_data, likefunc = bowl,
                    liketype = "min", lower = c(-5, -5), upper = c(5, 5),
                    Niters = c(20, 100), optim_iters = 1, seed = 4127)
  expect_match(fit$LD_last$Algorithm, "Delayed Rejection")
  expect_equal(fit$LD_last$Specs$Adaptive, 50)
})

test_that("auto Specs are rebuilt for a longer NfinalMCMC pass", {
  fit <- Highlander(parm = c(1.5, -0.5), Data = bowl_data, likefunc = bowl,
                    liketype = "min", lower = c(-5, -5), upper = c(5, 5),
                    Niters = c(20, 50), NfinalMCMC = 200,
                    optim_iters = 2, seed = 4127)
  expect_equal(fit$LD_last$Iterations, 200)
  # min(1000, floor(200/2)) = 100, not the pre-loop min(1000, 25) = 25
  expect_equal(fit$LD_last$Specs$Adaptive, 100)
})

test_that("user-supplied Specs are never rewritten by the rebuild", {
  fit <- Highlander(parm = c(1.5, -0.5), Data = bowl_data, likefunc = bowl,
                    liketype = "min", lower = c(-5, -5), upper = c(5, 5),
                    Niters = c(20, 50), NfinalMCMC = 200,
                    optim_iters = 2, seed = 4127,
                    Specs = list(Adaptive = 10, Periodicity = 1))
  expect_equal(fit$LD_last$Specs$Adaptive, 10)
})

test_that("CHARM remains available and takes no Specs by default", {
  fit <- Highlander(parm = c(1.5, -0.5), Data = bowl_data, likefunc = bowl,
                    liketype = "min", lower = c(-5, -5), upper = c(5, 5),
                    Niters = c(20, 100), optim_iters = 1, seed = 4127,
                    Algorithm = "CHARM")
  expect_match(fit$LD_last$Algorithm, "Componentwise")
})

test_that("Lowlander Specs follow the effective LDargs algorithm", {
  fit <- Highlander(
    parm = c(1.5, -0.5), Data = bowl_data, likefunc = bowl,
    liketype = "min", lower = c(-5, -5), upper = c(5, 5),
    parm.names = c("x", "y"), Lowlander = lowlander_fixture(),
    Niters = c(0, 30), NfinalMCMC = 60, optim_iters = 2,
    LDargs = list(Algorithm = "CHARM", Iterations = 30, Thinning = 1),
    Optimizer = "none", seed = 4127
  )

  expect_match(fit$LD_last$Algorithm, "Componentwise")
  expect_null(fit$LD_last$Specs$Adaptive)
})
