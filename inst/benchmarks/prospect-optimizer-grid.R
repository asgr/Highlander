# Thorough ProSpect Optimizer grid: realistic noisy SED models x starting
# points x Optimizer variants. Slow (~hours); run detached, e.g.:
#   nohup Rscript inst/benchmarks/prospect-optimizer-grid.R > grid.log 2>&1 &
# Results cached per cell in $HIGHLANDER_GRID_DIR (default persistent user data path).
#
# Design:
# - 3 noise realisations (10% flux errors) of the snorm_trunc mock galaxy
#   (z=0.1, 11 bands u..W2, BC03lr + Dale_NormTot + Zfunc_massmap_lin).
# - 6 starting points: midpoint, truth, 4 LHS draws spanning the full box.
# - Optimizers: CMA (legacy), CMA+BOBYQA, CMA+L-BFGS-B, BOBYQA (local only).
# - Optim phase only (Niters=c(100,0), optim_iters=1): isolates the initial
#   optimiser question from MCMC behaviour.
# Metrics per cell: LP, chi2-equivalent gap to the best LP found in that
# (noise, start) cell, wall time, evaluation count, polish diagnostics.

suppressMessages({
  library(Highlander)
  library(ProSpect)
  library(ProSpectData)
  library(celestial)
  library(lhs)
})

grid_dir <- Sys.getenv("HIGHLANDER_GRID_DIR",
                       file.path(tools::R_user_dir("Highlander", "data"),
                                 "highlander-optimizer-grid"))
dir.create(grid_dir, recursive = TRUE, showWarnings = FALSE)
cat("grid dir:", grid_dir, "\n")

data("BC03lr", package = "ProSpectData")
data("Dale_NormTot", package = "ProSpectData")
data("pivwave", package = "ProSpect")

redshift <- 0.1
filters <- c("u_SDSS", "g_SDSS", "r_SDSS", "i_SDSS", "Z_VISTA", "Y_VISTA",
             "J_VISTA", "H_VISTA", "K_VISTA", "W1_WISE", "W2_WISE")
filtout <- lapply(filters, function(i) approxfun(getfilt(i)))
temppiv <- pivwave[pivwave$filter %in% filters, ]
agemax <- 13.3e9 - cosdistTravelTime(z = redshift, H0 = 67.8, OmegaM = 0.308) * 1e9
LumDist_Mpc <- cosdistLumDist(z = redshift, H0 = 67.8, OmegaM = 0.308)

inpar <- c(mSFR = 0.3, mpeak = 0.7, mperiod = 0.3, mskew = 0.3,
           tau_birth = 0, tau_screen = -0.5,
           alpha_SF_birth = 1, alpha_SF_screen = 3)
lower <- c(-4, -2, -1, -0.5, -2.5, -2.5, 0, 0)
upper <- c(3, 1, 1, 1, 1.5, 1, 4, 4)

genSED <- ProSpectSED(massfunc = massfunc_snorm_trunc,
                      mSFR = 10^inpar[1], mpeak = 10^inpar[2],
                      mperiod = 10^inpar[3], mskew = inpar[4],
                      tau_birth = 10^inpar[5], tau_screen = 10^inpar[6],
                      alpha_SF_birth = inpar[7], alpha_SF_screen = inpar[8],
                      z = redshift, Z = Zfunc_massmap_lin, filtout = filtout,
                      Dale = Dale_NormTot, speclib = BC03lr, agemax = agemax,
                      magemax = agemax / 1e9, sparse = 1, waveout = NULL)

make_data <- function(noise_seed) {
  set.seed(noise_seed)
  fluxerr <- genSED$Photom * 0.1
  flux <- genSED$Photom + rnorm(length(filters), sd = fluxerr)
  list(flux = data.frame(filter = temppiv$filter, pivwave = temppiv$pivwave,
                         flux = flux, fluxerr = fluxerr),
       arglist = list(z = redshift, massfunc = massfunc_snorm_trunc,
                      agemax = agemax, magemax = agemax / 1e9,
                      Z = Zfunc_massmap_lin, LumDist_Mpc = LumDist_Mpc,
                      sparse = 1, waveout = NULL),
       speclib = BC03lr, Dale = Dale_NormTot, filtout = filtout, SFH = SFHfunc,
       parm.names = names(inpar),
       logged = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE),
       intervals = list(lo = lower, hi = upper), fit = "LD",
       mon.names = "LP", N = length(filters), like = "norm", verbose = FALSE)
}

noise_seeds <- c(9127, 4523, 7841)
set.seed(3301)
lhs_starts <- randomLHS(4, 8) %*% diag(upper - lower) +
  matrix(lower, 4, 8, byrow = TRUE)
starts <- rbind(mid = (lower + upper) / 2, truth = inpar, lhs_starts)
start_names <- c("mid", "truth", paste0("lhs", 1:4))
optimizers <- c("CMA", "CMA+BOBYQA", "CMA+L-BFGS-B", "BOBYQA")

for (ns in noise_seeds) {
  Data <- make_data(ns)
  lp_truth <- ProSpectSEDlike(inpar, Data)$LP
  for (si in seq_len(nrow(starts))) {
    for (opt in optimizers) {
      tag <- paste0("n", ns, "_", start_names[si], "_", gsub("\\+", "p", opt))
      fp <- file.path(grid_dir, paste0(tag, ".rds"))
      if (file.exists(fp)) { cat(tag, ": cached\n"); next }
      neval <- 0L
      counted <- function(parm, Data) {
        neval <<- neval + 1L
        ProSpectSEDlike(parm, Data)
      }
      t0 <- proc.time()[3]
      fit <- try(Highlander(starts[si, ], Data = Data, likefunc = counted,
                            Niters = c(100, 0), optim_iters = 1, seed = 666,
                            parm.names = names(inpar), Optimizer = opt),
                 silent = TRUE)
      wall <- (proc.time()[3] - t0) / 60
      if (inherits(fit, "try-error")) {
        res <- list(tag = tag, noise = ns, start = start_names[si], opt = opt,
                    error = conditionMessage(attr(fit, "condition")),
                    wallmin = wall)
      } else {
        res <- list(tag = tag, noise = ns, start = start_names[si], opt = opt,
                    LP = fit$LP, parm = fit$parm, best = fit$best,
                    lp_truth = lp_truth, neval = neval, wallmin = wall,
                    polish_neval = fit$CMA_last$polish$neval,
                    LP_unpolished = if (!is.null(fit$CMA_last$value_unpolished))
                      -fit$CMA_last$value_unpolished else NA_real_)
      }
      saveRDS(res, fp)
      if (is.null(res$error)) {
        cat(sprintf("%-28s LP %9.3f (truth %9.3f) neval %6d wall %5.2f min\n",
                    tag, res$LP, lp_truth, neval, wall))
      } else {
        cat(tag, ": ERROR", res$error, "\n")
      }
      flush.console()
    }
  }
}

# Summary
files <- list.files(grid_dir, pattern = "\\.rds$", full.names = TRUE)
files <- files[basename(files) != "summary.rds"]
rows <- lapply(files, function(f) {
  r <- readRDS(f)
  if (!is.null(r$error)) return(NULL)
  data.frame(noise = r$noise, start = r$start, opt = r$opt, LP = r$LP,
             gap_to_truth = r$lp_truth - r$LP, neval = r$neval,
             wallmin = r$wallmin)
})
tab <- do.call(rbind, rows)
saveRDS(tab, file.path(grid_dir, "summary.rds"))
cat("\n=== Mean LP gap to truth (nats; lower = better) by Optimizer ===\n")
print(aggregate(gap_to_truth ~ opt, tab, function(x) round(c(mean = mean(x), max = max(x)), 3)))
cat("\n=== Worst-case gap by Optimizer x start ===\n")
print(aggregate(gap_to_truth ~ opt + start, tab, max))
cat("\nDONE grid\n")