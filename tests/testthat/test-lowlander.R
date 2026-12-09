test_that("Lowlander maps design points to bounds and selects the best sample", {
  latin <- cbind(seq(0, 1, length.out = 6), seq(0, 1, length.out = 6))
  colnames(latin) <- c("x", "y")
  result <- Lowlander(
    lower = c(0, 0),
    upper = c(1, 1),
    Data = list(),
    likefunc = function(parm, Data) sum((parm - c(0.2, 0.2))^2),
    Nsamp = nrow(latin),
    pcut = 0.75,
    latin = latin,
    parm.names = c("x", "y")
  )

  expect_equal(result$latin_mod, latin)
  expect_equal(result$best, c(x = 0.2, y = 0.2))
  expect_equal(result$keep, 1:4)
  expect_equal(result$lower, c(x = 0, y = 0))
  expect_equal(result$upper, c(x = 0.6, y = 0.6))
  expect_equal(result$frac_keep, 4 / 6)
  expect_equal(result$bad, integer())
})

test_that("Lowlander supports maximization and excludes non-finite samples", {
  latin <- cbind(seq(0, 1, length.out = 6), seq(0, 1, length.out = 6))
  result <- Lowlander(
    lower = c(0, 0),
    upper = c(1, 1),
    Data = list(),
    likefunc = function(parm, Data) {
      if (all(parm == 0.4)) return(NA_real_)
      sum(parm)
    },
    Nsamp = nrow(latin),
    pcut = 0.8,
    liketype = "max",
    latin = latin
  )

  expect_equal(result$liketype, "max")
  expect_equal(result$bad, 3L)
  expect_equal(result$best, c(1, 1))
  expect_true(all(result$keep %in% setdiff(seq_len(nrow(latin)), result$bad)))
})

test_that("Lowlander infers liketype from sample values when left NULL", {
  latin <- cbind(seq(0, 1, length.out = 6), seq(0, 1, length.out = 6))
  # Log-posterior-shaped values (deeply negative): must maximise, or the
  # worst samples would be kept. The old default 'min' got this backwards.
  lp_fun <- function(parm, Data) -100 * sum((parm - c(0.2, 0.2))^2)
  res <- suppressMessages(Lowlander(
    lower = c(0, 0), upper = c(1, 1), Data = list(), likefunc = lp_fun,
    Nsamp = nrow(latin), pcut = 0.75, latin = latin
  ))
  expect_equal(res$liketype, "max")
  expect_equal(res$best, c(0.2, 0.2))
  expect_message(
    Lowlander(lower = c(0, 0), upper = c(1, 1), Data = list(), likefunc = lp_fun,
              Nsamp = nrow(latin), pcut = 0.75, latin = latin),
    "liketype = 'max' was assumed"
  )

  # Cost-shaped values (bounded below by 0): minimise, and say so.
  cost_fun <- function(parm, Data) sum((parm - c(0.2, 0.2))^2)
  res_min <- suppressMessages(Lowlander(
    lower = c(0, 0), upper = c(1, 1), Data = list(), likefunc = cost_fun,
    Nsamp = nrow(latin), pcut = 0.75, latin = latin
  ))
  expect_equal(res_min$liketype, "min")
  expect_equal(res_min$best, c(0.2, 0.2))
  expect_message(
    Lowlander(lower = c(0, 0), upper = c(1, 1), Data = list(), likefunc = cost_fun,
              Nsamp = nrow(latin), pcut = 0.75, latin = latin),
    "liketype = 'min' assumed"
  )

  # An explicit liketype is never overridden or messaged about.
  expect_silent(Lowlander(
    lower = c(0, 0), upper = c(1, 1), Data = list(), likefunc = lp_fun,
    Nsamp = nrow(latin), pcut = 0.75, latin = latin, liketype = "max"
  ))
  expect_error(
    Lowlander(lower = c(0, 0), upper = c(1, 1), Data = list(), likefunc = lp_fun,
              Nsamp = nrow(latin), pcut = 0.75, latin = latin, liketype = "sideways"),
    "'liketype' must be 'min' or 'max'"
  )
})

test_that("Lowlander's too-few-kept error names a workable Nsamp", {
  latin <- matrix(seq(0, 1, length.out = 40), ncol = 4)
  # 10 samples x pcut 0.5 keeps ~5, but Npar = 4 needs Npar + 2 = 6.
  latin <- latin[1:10, ]
  expect_error(
    Lowlander(lower = rep(0, 4), upper = rep(1, 4), Data = list(),
              likefunc = function(parm, Data) sum(parm),
              Nsamp = 10, pcut = 0.5, latin = latin),
    "Nsamp = 12 or larger"
  )
  expect_error(
    Lowlander(lower = rep(0, 4), upper = rep(1, 4), Data = list(),
              likefunc = function(parm, Data) sum(parm),
              Nsamp = 10, pcut = 0.5, latin = latin),
    "Nsamp = 'auto' \\(200 for Npar = 4\\)"
  )
})

test_that("Lowlander validates its design and scalar likelihood output", {
  latin <- matrix(seq(0, 1, length.out = 8), ncol = 2)
  args <- list(
    lower = c(0, 0),
    upper = c(1, 1),
    Data = list(),
    likefunc = function(parm, Data) sum(parm),
    Nsamp = nrow(latin),
    pcut = 0.5,
    latin = latin
  )

  expect_error(
    do.call(Lowlander, utils::modifyList(args, list(upper = 1))),
    "'lower' and 'upper'"
  )
  expect_error(
    do.call(Lowlander, utils::modifyList(args, list(pcut = 1))),
    "'pcut'"
  )
  expect_error(
    do.call(Lowlander, utils::modifyList(args, list(Nsamp = 0))),
    "Nsamp must be a positive integer"
  )
  expect_error(
    do.call(Lowlander, utils::modifyList(args, list(Nsamp = 1.5))),
    "Nsamp must be a positive integer"
  )
  expect_error(
    do.call(Lowlander, utils::modifyList(
      args, list(latin = matrix(2, nrow = nrow(latin), ncol = 2))
    )),
    "values in 'latin'"
  )
  expect_error(
    do.call(Lowlander, utils::modifyList(
      args, list(likefunc = function(parm, Data) list(LP = 1, Dev = 2))
    )),
    "single numeric value"
  )
  expect_error(
    do.call(Lowlander, utils::modifyList(
      args, list(likefunc = function(parm, Data) "not numeric")
    )),
    "must return numeric values"
  )
})
