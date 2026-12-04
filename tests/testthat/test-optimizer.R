# Fast deterministic tests for the Optimizer argument and .polish_optim.
# Quadratic bowl: unique minimum at (2, -1), value 0. CMA at tiny budgets
# gets close but not exact; the polish should finish the job.

bowl <- function(parm, Data) sum((parm - c(2, -1))^2)
bowl_data <- list(N = 1)
bowl_lo <- c(-5, -5)
bowl_hi <- c(5, 5)

test_that(".polish_optim BOBYQA finds the exact quadratic minimum", {
  skip_if_not_installed("nloptr")
  out <- Highlander:::.polish_optim(
    c(0, 0), function(x, D) bowl(x, D), bowl_data, bowl_lo, bowl_hi,
    type = "BOBYQA"
  )
  expect_type(out, "list")
  expect_equal(out$par, c(2, -1), tolerance = 1e-6)
  expect_lt(out$value, 1e-10)
  expect_equal(out$type, "BOBYQA")
  expect_gt(out$neval, 0)
})

test_that(".polish_optim L-BFGS-B finds the exact quadratic minimum", {
  out <- Highlander:::.polish_optim(
    c(0, 0), function(x, D) bowl(x, D), bowl_data, bowl_lo, bowl_hi,
    type = "L-BFGS-B"
  )
  expect_type(out, "list")
  expect_equal(out$par, c(2, -1), tolerance = 1e-4)
  expect_lt(out$value, 1e-8)
  expect_equal(out$type, "L-BFGS-B")
})

test_that(".polish_optim handles non-finite objectives via penalty", {
  skip_if_not_installed("nloptr")
  # Undefined (NA) outside a narrow region around the optimum
  f <- function(x, D) {
    if (any(abs(x - c(2, -1)) > 1.5)) return(NA_real_)
    sum((x - c(2, -1))^2)
  }
  out <- Highlander:::.polish_optim(c(2.1, -0.9), f, bowl_data, bowl_lo, bowl_hi,
                                    type = "BOBYQA")
  expect_type(out, "list")
  expect_equal(out$par, c(2, -1), tolerance = 1e-4)
})

test_that(".polish_optim accepts valid objectives above the penalty scale", {
  f <- function(x, D) 2e12 + 1e6 * sum((x - c(2, -1))^2)
  out <- Highlander:::.polish_optim(c(0, 0), f, bowl_data, bowl_lo, bowl_hi,
                                    type = "L-BFGS-B")
  expect_type(out, "list")
  expect_equal(out$par, c(2, -1), tolerance = 1e-4)
  expect_equal(out$value, 2e12, tolerance = 1e-3)
})

test_that(".polish_optim BOBYQA accepts valid objectives above the penalty scale", {
  skip_if_not_installed("nloptr")
  f <- function(x, D) 2e12 + 1e6 * sum((x - c(2, -1))^2)
  out <- Highlander:::.polish_optim(c(0, 0), f, bowl_data, bowl_lo, bowl_hi,
                                    type = "BOBYQA")
  expect_type(out, "list")
  expect_equal(out$par, c(2, -1), tolerance = 1e-4)
  expect_equal(out$value, 2e12, tolerance = 1e-3)
})

test_that(".polish_optim preserves parameter names for callbacks and results", {
  seen_names <- character()
  f <- function(x, D) {
    seen_names <<- c(seen_names, names(x))
    (x["mu"] - 2)^2
  }
  out <- Highlander:::.polish_optim(
    c(mu = 0), f, bowl_data, c(mu = -5), c(mu = 5), type = "L-BFGS-B"
  )
  expect_true(length(seen_names) > 0)
  expect_true(all(seen_names == "mu"))
  expect_named(out$par, "mu")
  expect_equal(unname(out$par), 2, tolerance = 1e-4)
})

test_that(".polish_optim returns NULL when the objective errors everywhere", {
  skip_if_not_installed("nloptr")
  f <- function(x, D) stop("broken")
  out <- Highlander:::.polish_optim(c(0, 0), f, bowl_data, bowl_lo, bowl_hi,
                                    type = "BOBYQA")
  expect_null(out)
})

test_that(".polish_optim rejects unknown types", {
  expect_error(
    Highlander:::.polish_optim(c(0, 0), function(x, D) bowl(x, D), bowl_data,
                               bowl_lo, bowl_hi, type = "nope"),
    "Unknown polish type"
  )
})

test_that(".polish_optim respects POLISHargs control overrides", {
  skip_if_not_installed("nloptr")
  out <- Highlander:::.polish_optim(
    c(0, 0), function(x, D) bowl(x, D), bowl_data, bowl_lo, bowl_hi,
    type = "BOBYQA", POLISHargs = list(control = list(maxeval = 30))
  )
  expect_lte(out$neval, 35)  # small budget honoured (allow a few final evals)
})

test_that("Optimizer validation rejects unknown values", {
  expect_error(
    Highlander(parm = c(0, 0), Data = bowl_data, likefunc = bowl,
               liketype = "min", lower = bowl_lo, upper = bowl_hi,
               Optimizer = "nope"),
    "arg"
  )
})

test_that("Optimizer = 'CMA' reproduces legacy behaviour (no polish fields)", {
  fit <- Highlander(parm = c(0, 0), Data = bowl_data, likefunc = bowl,
                    liketype = "min", lower = bowl_lo, upper = bowl_hi,
                    Niters = c(50, 0), optim_iters = 1, seed = 4127)
  expect_equal(fit$best, "CMA")
  expect_null(fit$CMA_last$polish)
  expect_null(fit$CMA_last$par_unpolished)
})

test_that("Optimizer = 'CMA+BOBYQA' improves on plain CMA at the same budget", {
  skip_if_not_installed("nloptr")
  plain <- Highlander(parm = c(0, 0), Data = bowl_data, likefunc = bowl,
                      liketype = "min", lower = bowl_lo, upper = bowl_hi,
                      Niters = c(30, 0), optim_iters = 1, seed = 4127)
  polished <- Highlander(parm = c(0, 0), Data = bowl_data, likefunc = bowl,
                         liketype = "min", lower = bowl_lo, upper = bowl_hi,
                         Niters = c(30, 0), optim_iters = 1, seed = 4127,
                         Optimizer = "CMA+BOBYQA")
  expect_gt(polished$LP, plain$LP)
  expect_equal(polished$parm, c(2, -1), tolerance = 1e-5)
  expect_equal(polished$best, "CMA+BOBYQA")
  expect_equal(polished$CMA_last$par_unpolished, plain$CMA_last$par, tolerance = 1e-8)
  expect_equal(polished$CMA_last$value_unpolished, plain$CMA_last$value, tolerance = 1e-8)
})

test_that("Optimizer = 'BOBYQA' runs without CMA and finds the optimum", {
  skip_if_not_installed("nloptr")
  fit <- Highlander(parm = c(0, 0), Data = bowl_data, likefunc = bowl,
                    liketype = "min", lower = bowl_lo, upper = bowl_hi,
                    Niters = c(0, 0), optim_iters = 1, seed = 4127,
                    Optimizer = "BOBYQA")
  expect_equal(fit$parm, c(2, -1), tolerance = 1e-5)
  expect_equal(fit$best, "BOBYQA")
})

test_that("Optimizer = 'L-BFGS-B' local-only mode works", {
  fit <- Highlander(parm = c(0, 0), Data = bowl_data, likefunc = bowl,
                    liketype = "min", lower = bowl_lo, upper = bowl_hi,
                    Niters = c(0, 0), optim_iters = 1, seed = 4127,
                    Optimizer = "L-BFGS-B")
  expect_equal(fit$parm, c(2, -1), tolerance = 1e-4)
  expect_equal(fit$best, "L-BFGS-B")
})

test_that("local-only optimization evaluates the clamped start", {
  f <- function(x, D) (x - 2)^2
  fit <- Highlander(parm = 2, Data = bowl_data, likefunc = f,
                    liketype = "min", lower = 0, upper = 1,
                    Niters = c(0, 0), optim_iters = 1, seed = 4127,
                    Optimizer = "L-BFGS-B")
  expect_equal(fit$parm, 1)
  expect_equal(fit$LP, -1)
})

test_that("local-only optimization safely handles invalid baselines", {
  f <- function(x, D) {
    if (x == 0) return(NA_real_)
    (x - 0.5)^2
  }
  fit <- Highlander(parm = 0, Data = bowl_data, likefunc = f,
                    likefunctype = "CMA", liketype = "min",
                    lower = -1, upper = 1, Niters = c(0, 0),
                    optim_iters = 1, seed = 4127, Optimizer = "L-BFGS-B")
  expect_true(is.finite(fit$LP))
  expect_equal(fit$parm, 0.5, tolerance = 1e-4)
})

test_that("local-only optimization safely handles failed fallback evaluations", {
  f <- function(x, D) stop("broken")
  fit <- Highlander(parm = 0, Data = bowl_data, likefunc = f,
                    likefunctype = "CMA", liketype = "min",
                    lower = -1, upper = 1, Niters = c(0, 0),
                    optim_iters = 1, seed = 4127, Optimizer = "L-BFGS-B")
  expect_equal(fit$LP, -Inf)
})

test_that("Optimizer = 'none' skips the optim phase entirely", {
  fit <- Highlander(parm = c(0.5, 0.5), Data = bowl_data, likefunc = bowl,
                    liketype = "min", lower = bowl_lo, upper = bowl_hi,
                    Niters = c(100, 0), optim_iters = 1, seed = 4127,
                    Optimizer = "none")
  expect_null(fit$CMA_last)
  expect_equal(fit$LP, -Inf)
})

test_that("polish never accepts a worse point than CMA found", {
  skip_if_not_installed("nloptr")
  # Objective with a flat plateau far from the optimum: CMA lands on the
  # plateau; a local polish from there cannot improve, so must be rejected.
  plateau <- function(parm, Data) {
    if (parm[1] < 0) 10 else sum((parm - c(2, -1))^2)
  }
  fit <- Highlander(parm = c(-3, 3), Data = bowl_data, likefunc = plateau,
                    liketype = "min", lower = bowl_lo, upper = bowl_hi,
                    Niters = c(20, 0), optim_iters = 1, seed = 4127,
                    Optimizer = "CMA+BOBYQA",
                    POLISHargs = list(control = list(maxeval = 100)))
  expect_gte(fit$LP, -10 - 1e-8)  # never worse than the plateau value
})

test_that("Optimizer works with LD-style likefunc and prior", {
  skip_if_not_installed("nloptr")
  ld_bowl <- function(parm, Data) {
    LP <- -sum((parm - c(2, -1))^2)
    list(LP = LP, Dev = -2 * LP, Monitor = LP, yhat = 1, parm = parm)
  }
  prior <- function(parm, Data) 0
  fit <- Highlander(parm = c(0, 0), Data = bowl_data, likefunc = ld_bowl,
                    likefunctype = "LD", prior = prior,
                    lower = bowl_lo, upper = bowl_hi,
                    Niters = c(30, 0), optim_iters = 1, seed = 4127,
                    Optimizer = "CMA+BOBYQA")
  expect_equal(fit$parm, c(2, -1), tolerance = 1e-5)
})

test_that("Optimizer and POLISHargs are forwarded in multicore mode", {
  skip_if_not_installed("nloptr")
  skip_on_os("windows")  # PSOCK path needs installed package; fork path tested here
  fit <- Highlander(parm = c(0, 0), Data = bowl_data, likefunc = bowl,
                    liketype = "min", lower = bowl_lo, upper = bowl_hi,
                    Niters = c(30, 0), optim_iters = 1, seed = 4127,
                    Optimizer = "CMA+BOBYQA", cores = 2L)
  expect_equal(fit$parm, c(2, -1), tolerance = 1e-5)
  expect_equal(fit$best, "CMA+BOBYQA")
})