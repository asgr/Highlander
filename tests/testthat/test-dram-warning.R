# DRAM's delayed rejection computes log(1 - exp(LP1 - LP2)), which is NaN
# whenever the second proposal is worse. LaplacesDemon handles the NaN
# (rejects the proposal) but the warning condition still fires and knitr
# prints it on every occurrence. Highlander muffles exactly that warning.

test_that("Highlander muffles DRAM's benign delayed-rejection NaN warning", {
  bowl <- function(parm, Data) {
    LP <- -sum((parm - c(2, -1))^2)
    list(LP = LP, Dev = -2 * LP, Monitor = LP, yhat = 1, parm = parm)
  }
  warned <- character()
  invisible(capture.output(
    withCallingHandlers(
      fit <- Highlander(parm = c(0, 0), Data = list(N = 1), likefunc = bowl,
                        likefunctype = "LD", lower = c(-5, -5), upper = c(5, 5),
                        Niters = c(0, 300), optim_iters = 1, seed = 4127,
                        Algorithm = "DRAM",
                        Specs = list(Adaptive = 50, Periodicity = 1)),
      warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  ))
  expect_false(any(warned == "NaNs produced"))
  expect_match(fit$LD_last$Algorithm, "Delayed Rejection")
})

test_that("Highlander does not muffle unrelated warnings from likefunc", {
  noisy <- function(parm, Data) {
    warning("custom model warning")
    LP <- -sum(parm^2)
    list(LP = LP, Dev = -2 * LP, Monitor = LP, yhat = 1, parm = parm)
  }
  warned <- character()
  invisible(capture.output(
    withCallingHandlers(
      Highlander(parm = c(0.5, 0.5), Data = list(N = 1), likefunc = noisy,
                 likefunctype = "LD", lower = c(-5, -5), upper = c(5, 5),
                 Niters = c(0, 30), optim_iters = 1, seed = 4127,
                 Algorithm = "DRAM", Specs = list(Adaptive = 15, Periodicity = 1)),
      warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  ))
  expect_true(any(warned == "custom model warning"))
})