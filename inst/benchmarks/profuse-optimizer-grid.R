# ProFuse Optimizer grid: optimisation phase ONLY (no MCMC), 16-parameter
# joint structural+SED fit. 4 bands (g,r,i,Z), 300x300 cutouts of the ProFound
# MultiBand example galaxy (z=0.0447), following rpubs.com/asgr/806303.
# Run detached with the dual-libomp workaround:
#   KMP_DUPLICATE_LIB_OK=TRUE OMP_NUM_THREADS=1 nohup Rscript profuse-optimizer-grid.R &

suppressMessages({
  library(Highlander); library(ProFuse); library(ProTools); library(ParmOff)
  library(Rfits); library(lhs)
})

grid_dir <- Sys.getenv("HIGHLANDER_PF_DIR",
                       file.path(tools::R_user_dir("Highlander", "data"),
                                 "highlander-pf-grid"))
dir.create(grid_dir, recursive = TRUE, showWarnings = FALSE)
cat("grid dir:", grid_dir, "\n")

data("BC03lr", package = "ProSpectData")
data("Dale_NormTot", package = "ProSpectData")

redshift <- 0.0447
loc <- c(1200, 480)
cut <- -149:150
agemax <- 13.3e9 - cosdistTravelTime(z = redshift, H0 = 67.8, OmegaM = 0.308) * 1e9
filters <- c("g_VST", "r_VST", "i_VST", "Z_VISTA")
filtout <- lapply(filters, function(i) approxfun(getfilt(i)))
bands <- c("g", "r", "i", "Z")
image_list <- lapply(bands, function(b) {
  Rfits_read_image(system.file("extdata", "MultiBand", paste0(b, ".fits"),
                               package = "ProFound"), ext = 2)$imDat[loc[1] + cut, loc[2] + cut]
})
names(image_list) <- bands

MF2F <- profuseMultiBandFound2Fit(
  image_list = image_list, magzero = c(0, 0, 0, 30), tolerance = 20,
  parm_global = c("sersic.xcen1", "sersic.ycen1", "sersic.re1",
                  "sersic.re2", "sersic.ang2", "sersic.axrat2"),
  parm_ProSpect = c(mSFR_1 = 0, mpeak_1 = 10, mperiod_1 = 0.3, mskew_1 = 0, Zfinal_1 = -2,
                    mSFR_2 = 0, mpeak_2 = 1, mperiod_2 = 0.3, mskew_2 = 0, Zfinal_2 = -2),
  logged_ProSpect = c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE),
  intervals_ProSpect = list(lo = c(-4, 0, -0.5, -1, -4, -4, 0, -0.5, -1, -4),
                            hi = c(3, 10, 1, 1, -1.3, 3, 10, 1, 1, -1.3)),
  data_ProSpect = list(massfunc = massfunc_snorm_trunc, speclib = BC03lr,
                       Dale = Dale_NormTot, filtout = filtout, z = redshift,
                       Z = Zfunc_massmap_lin, agemax = agemax))

# Bounds exactly as profuseMultiBandDoFit assembles them
lower_profit <- c(); upper_profit <- c(); logged_profit <- c()
for (i in 1:length(MF2F[[1]]$intervals)) {
  for (j in 1:length(MF2F[[1]]$intervals[[i]])) {
    for (k in 1:length(MF2F[[1]]$intervals[[i]][[1]])) {
      if (isTRUE(MF2F[[1]]$tofit[[i]][[j]][[k]])) {
        lower_profit <- c(lower_profit, MF2F[[1]]$intervals[[i]][[j]][[k]][1])
        upper_profit <- c(upper_profit, MF2F[[1]]$intervals[[i]][[j]][[k]][2])
        logged_profit <- c(logged_profit, MF2F[[1]]$tolog[[i]][[j]][[k]])
      }
    }
  }
}
lower_profit[logged_profit] <- log10(lower_profit[logged_profit])
upper_profit[logged_profit] <- log10(upper_profit[logged_profit])
lower <- c(lower_profit, MF2F$intervals_ProSpect$lo)
upper <- c(upper_profit, MF2F$intervals_ProSpect$hi)
names(lower) <- names(upper) <- MF2F$parm.names
saveRDS(list(MF2F = MF2F, lower = lower, upper = upper),
        file.path(grid_dir, "setup.rds"))

# Starts: Found2Fit init, box midpoint, 4 LHS draws
set.seed(9241)
k <- length(lower)
starts <- rbind(init = MF2F$init, mid = (lower + upper) / 2,
                randomLHS(4, k) %*% diag(upper - lower) +
                  matrix(lower, 4, k, byrow = TRUE))
start_names <- c("init", "mid", paste0("lhs", 1:4))

optimizers <- c("CMA", "CMA+BOBYQA", "CMA+L-BFGS-B", "BOBYQA")
cma_budgets <- c(200, 1000)

only <- Sys.getenv("PF_ONLY", "")  # e.g. "init" or "lhs1" to shard by start
for (si in seq_len(nrow(starts))) {
  if (nzchar(only) && start_names[si] != only) next
  for (opt in optimizers) {
    budgets <- if (opt == "BOBYQA") 200 else cma_budgets
    for (nb in budgets) {
      tag <- paste0(start_names[si], "_", gsub("\\+", "p", opt), "_n", nb)
      fp <- file.path(grid_dir, paste0(tag, ".rds"))
      if (file.exists(fp)) { cat(tag, ": cached\n"); next }
      neval <- 0L
      counted <- function(parm, Data) {
        neval <<- neval + 1L
        ProFit::profitLikeModel(parm, Data)
      }
      t0 <- proc.time()[3]
      fit <- try(Highlander(starts[si, ], Data = MF2F, likefunc = counted,
                            lower = lower, upper = upper,
                            applyintervals = TRUE, applyconstraints = FALSE,
                            Niters = c(nb, 0), optim_iters = 1, seed = 666,
                            parm.names = MF2F$parm.names, Optimizer = opt),
                 silent = TRUE)
      wall <- (proc.time()[3] - t0) / 60
      if (inherits(fit, "try-error")) {
        res <- list(tag = tag, start = start_names[si], opt = opt, cma_n = nb,
                    error = conditionMessage(attr(fit, "condition")), wallmin = wall)
      } else {
        res <- list(tag = tag, start = start_names[si], opt = opt, cma_n = nb,
                    LP = fit$LP, parm = fit$parm, neval = neval, wallmin = wall,
                    polish_neval = fit$CMA_last$polish$neval)
      }
      saveRDS(res, fp)
      if (is.null(res$error)) {
        cat(sprintf("%-30s LP %12.2f neval %7d wall %6.2f min\n",
                    tag, res$LP, neval, wall))
      } else cat(tag, ": ERROR", res$error, "\n")
      flush.console()
    }
  }
}

files <- list.files(grid_dir, pattern = "^(init|mid|lhs).*\\.rds$", full.names = TRUE)
rows <- lapply(files, function(f) {
  r <- readRDS(f)
  if (!is.null(r$error)) return(NULL)
  data.frame(start = r$start, opt = r$opt, cma_n = r$cma_n, LP = r$LP,
             neval = r$neval, wallmin = r$wallmin)
})
tab <- do.call(rbind, rows)
best <- aggregate(LP ~ start, tab, max); names(best)[2] <- "LP_best"
tab <- merge(tab, best)
tab$gap <- tab$LP_best - tab$LP
saveRDS(tab, file.path(grid_dir, "summary.rds"))
cat("\n=== Mean gap to best-in-start (nats) by optimizer (CMA n=1000) ===\n")
t2 <- tab[tab$opt == "BOBYQA" | tab$cma_n == 1000, ]
print(aggregate(gap ~ opt, t2, function(x) round(c(mean = mean(x), max = max(x)), 2)))
cat("\nDONE pf grid\n")