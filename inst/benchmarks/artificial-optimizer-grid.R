# Artificial-problem Optimizer grid: known-optimum test functions chosen to
# mirror pathologies of real physics/astronomy model fitting.
#
# Problems (all minimisation; known global optimum value 0 unless noted):
#  ridge8   : ill-conditioned quadratic, condition ~1e6, rotated (ProSpect
#             SFH/dust degeneracy analogue; linearised SED near optimum)
#  banana8  : Rosenbrock chain in 8D (curved parameter degeneracies)
#  gaussfit : 3 blended Gaussian emission lines + continuum on a wavelength
#             grid, noisy (line flux/width/centre trade-offs; local minima
#             from line confusion)
#  sinfit   : sinusoid amplitude/phase/frequency + offset + slope, noisy
#             (period-search aliasing: strongly multimodal in frequency)
#  twomode  : two well-separated Gaussian basins of DIFFERENT depth
#             (global vs local mode discrimination)
#  eggbox   : highly multimodal cos^2 lattice, equal peaks (mode counting)
#  plateau  : flat plateau with a narrow Gaussian well (undefined/flat
#             regions far from optimum, like out-of-support SEDs)
#  stepfit  : piecewise-constant model with breakpoint (non-differentiable;
#             derivative-free vs gradient methods)
#
# Metrics: gap to known optimum, success fraction (gap < tol), evals, wall.
# Run detached: nohup Rscript artificial-optimizer-grid.R > art-grid.log 2>&1 &

suppressMessages({library(Highlander); library(lhs)})

grid_dir <- Sys.getenv("HIGHLANDER_ART_DIR",
                       file.path(tools::R_user_dir("Highlander", "data"),
                                 "highlander-art-grid"))
dir.create(grid_dir, recursive = TRUE, showWarnings = FALSE)
cat("grid dir:", grid_dir, "\n")

## ---------------- problem definitions ----------------
set.seed(6172)
d <- 8
Q <- qr.Q(qr(matrix(rnorm(d*d), d)))
eigs <- 10^seq(0, 6, length.out = d)   # condition 1e6
A <- t(Q) %*% diag(eigs) %*% Q
ridge_center <- seq(-1, 1, length.out = d)

problems <- list(
  ridge8 = list(
    f = function(p, D) as.numeric(t(p - ridge_center) %*% A %*% (p - ridge_center)),
    lower = rep(-5, d), upper = rep(5, d), opt = 0, tol = 1e-3,
    start_box = TRUE),
  banana8 = list(
    f = function(p, D) sum(100 * (p[-1] - p[-d]^2)^2 + (1 - p[-d])^2),
    lower = rep(-3, d), upper = rep(3, d), opt = 0, tol = 1e-2,
    start_box = TRUE),
  twomode = list(
    # deeper basin at (3,3), shallower at (-3,-3); separable-ish but the
    # shallow basin is wider, tempting volume-based samplers
    f = function(p, D) min(sum((p - c(3, 3))^2) / 0.05,
                           2 + sum((p + c(3, 3))^2) / 0.5),
    lower = c(-6, -6), upper = c(6, 6), opt = 0, tol = 1e-2,
    start_box = TRUE),
  eggbox = list(
    f = function(p, D) {
      t <- 5 * pi * p
      -(2 + cos(t[1]) * cos(t[2]))^2 + 9   # min 0 at cos*cos = 1 lattice
    },
    lower = c(0, 0), upper = c(1, 1), opt = 0, tol = 1e-2,
    start_box = TRUE),
  plateau = list(
    f = function(p, D) {
      r2 <- sum((p - c(1.23, -0.87, 0.45))^2)
      if (r2 > 4) 50 else 50 * (1 - exp(-r2 / 0.02))
    },
    lower = rep(-5, 3), upper = rep(5, 3), opt = 0, tol = 1e-2,
    start_box = TRUE),
  stepfit = list(
    f = function(p, D) {
      # piecewise-constant with fitted breakpoint p[1], levels p[2], p[3]
      x <- seq(0, 1, length.out = 100)
      truth <- ifelse(x < 0.37, 2.5, -1.2)
      model <- ifelse(x < p[1], p[2], p[3])
      sum((model - truth)^2)
    },
    lower = c(0.05, -5, -5), upper = c(0.95, 5, 5), opt = 0, tol = 1e-3,
    start_box = TRUE)
)

## noisy blended Gaussian lines (3 lines + continuum)
local({
  x <- seq(4800, 5200, length.out = 200)
  truth <- c(amp1 = 5, cen1 = 4900, wid1 = 8,
             amp2 = 3, cen2 = 5000, wid2 = 12,
             amp3 = 4, cen3 = 5100, wid3 = 6, cont = 1)
  model_fn <- function(p, x) {
    p[1] * exp(-0.5 * ((x - p[2]) / p[3])^2) +
    p[4] * exp(-0.5 * ((x - p[5]) / p[6])^2) +
    p[7] * exp(-0.5 * ((x - p[8]) / p[9])^2) + p[10]
  }
  set.seed(2917)
  y <- model_fn(truth, x) + rnorm(length(x), sd = 0.15)
  problems$gaussfit <<- list(
    f = function(p, D) sum((model_fn(p, x) - y)^2),
    lower = c(0.1, 4820, 2, 0.1, 4930, 2, 0.1, 5030, 2, -2),
    upper = c(10, 4980, 30, 10, 5070, 30, 10, 5170, 30, 4),
    opt = NULL, tol = NULL,   # noisy: optimum unknown; use best-found
    start_box = TRUE)
})

## noisy sinusoid (frequency aliasing)
local({
  x <- seq(0, 10, length.out = 150)
  truth <- c(amp = 2, freq = 1.7, phase = 0.8, off = 0.5, slope = 0.1)
  model_fn <- function(p, x) p[1] * sin(2 * pi * p[2] * x + p[3]) + p[4] + p[5] * x
  set.seed(8353)
  y <- model_fn(truth, x) + rnorm(length(x), sd = 0.2)
  problems$sinfit <<- list(
    f = function(p, D) sum((model_fn(p, x) - y)^2),
    lower = c(0.1, 0.5, -pi, -2, -1),
    upper = c(5, 3.0, pi, 2, 1),
    opt = NULL, tol = NULL,
    start_box = TRUE)
})

## ---------------- grid ----------------
optimizers <- c("CMA", "CMA+BOBYQA", "CMA+L-BFGS-B", "BOBYQA")
n_starts <- 6
# CMA budgets: cheap (100) and generous (1000) to separate budget effects
cma_budgets <- c(100, 1000)

for (pn in names(problems)) {
  pr <- problems[[pn]]
  k <- length(pr$lower)
  set.seed(4451)
  starts <- randomLHS(n_starts, k) %*% diag(pr$upper - pr$lower) +
    matrix(pr$lower, n_starts, k, byrow = TRUE)
  for (si in seq_len(n_starts)) {
    for (opt in optimizers) {
      budgets <- if (opt == "BOBYQA") 100 else cma_budgets
      for (nb in budgets) {
        tag <- paste0(pn, "_s", si, "_", gsub("\\+", "p", opt), "_n", nb)
        fp <- file.path(grid_dir, paste0(tag, ".rds"))
        if (file.exists(fp)) next
        neval <- 0L
        counted <- function(p, D) { neval <<- neval + 1L; pr$f(p, D) }
        t0 <- proc.time()[3]
        fit <- try(Highlander(starts[si, ], Data = list(N = 1), likefunc = counted,
                              liketype = "min", lower = pr$lower, upper = pr$upper,
                              Niters = c(nb, 0), optim_iters = 1, seed = 666,
                              Optimizer = opt), silent = TRUE)
        wall <- (proc.time()[3] - t0) / 60
        if (inherits(fit, "try-error")) {
          res <- list(tag = tag, problem = pn, start = si, opt = opt, cma_n = nb,
                      error = conditionMessage(attr(fit, "condition")), wallmin = wall)
        } else {
          res <- list(tag = tag, problem = pn, start = si, opt = opt, cma_n = nb,
                      value = -fit$LP, parm = fit$parm, neval = neval, wallmin = wall,
                      opt_known = pr$opt, tol = pr$tol)
        }
        saveRDS(res, fp)
        if (is.null(res$error)) {
          cat(sprintf("%-34s value %12.5g neval %7d wall %6.3f min\n",
                      tag, res$value, neval, wall))
        } else cat(tag, ": ERROR", res$error, "\n")
        flush.console()
      }
    }
  }
}

## ---------------- summary ----------------
files <- list.files(grid_dir, pattern = "\\.rds$", full.names = TRUE)
files <- files[basename(files) != "summary.rds"]
rows <- lapply(files, function(f) {
  r <- readRDS(f)
  if (!is.null(r$error)) return(NULL)
  data.frame(problem = r$problem, start = r$start, opt = r$opt, cma_n = r$cma_n,
             value = r$value, neval = r$neval, wallmin = r$wallmin,
             opt_known = if (is.null(r$opt_known)) NA else r$opt_known,
             tol = if (is.null(r$tol)) NA else r$tol)
})
tab <- do.call(rbind, rows)
# gap: to known optimum where available, else to best found per (problem,start)
best <- aggregate(value ~ problem + start, tab, min)
names(best)[3] <- "best_found"
tab <- merge(tab, best)
tab$gap <- ifelse(is.na(tab$opt_known), tab$value - tab$best_found,
                  tab$value - tab$opt_known)
tab$success <- ifelse(is.na(tab$tol), tab$gap < 0.01 * pmax(1, abs(tab$best_found)),
                      tab$gap < tab$tol)
saveRDS(tab, file.path(grid_dir, "summary.rds"))
cat("\n=== Success fraction by problem x optimizer (CMA at n=1000) ===\n")
t2 <- tab[tab$opt == "BOBYQA" | tab$cma_n == 1000, ]
print(xtabs(success ~ problem + opt, t2))
cat("\n=== Mean gap by problem x optimizer ===\n")
print(aggregate(gap ~ problem + opt, t2, function(x) round(mean(x), 4)))
cat("\nDONE art grid\n")