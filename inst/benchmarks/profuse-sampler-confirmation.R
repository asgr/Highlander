# ProFuse sampler confirmation: CHARM vs DRAM (two seeds) on the 16-parameter
# joint structural+SED fit, final MCMC only, all starting from the best-known
# optimum found by the optimizer grid (init start, CMA+L-BFGS-B at 1000 CMA
# iterations). Run detached with the dual-libomp workaround:
#   KMP_DUPLICATE_LIB_OK=TRUE OMP_NUM_THREADS=1 \
#     nohup Rscript inst/benchmarks/profuse-sampler-confirmation.R pf_dram > dram.log 2>&1 &
# Tags: pf_charm, pf_dram, pf_dram_s2. Results cached per cell in
# $HIGHLANDER_PFSAMPLER_DIR (default persistent user data path).

suppressMessages({
  library(Highlander); library(ProFuse); library(ProTools); library(ParmOff)
  library(Rfits)
})

tag <- commandArgs(trailingOnly = TRUE)[1]
variants <- list(pf_charm   = list(alg = "CHARM", seed = 666),
                 pf_dram    = list(alg = "DRAM",  seed = 666),
                 pf_dram_s2 = list(alg = "DRAM",  seed = 9187))
if (is.na(tag) || !tag %in% names(variants)) {
  stop("usage: Rscript profuse-sampler-confirmation.R <tag>, tags: ",
       paste(names(variants), collapse = ", "))
}
v <- variants[[tag]]

res_dir <- Sys.getenv("HIGHLANDER_PFSAMPLER_DIR",
                      file.path(tools::R_user_dir("Highlander", "data"),
                                "highlander-pf-sampler"))
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
fp <- file.path(res_dir, paste0(tag, ".rds"))
if (file.exists(fp)) { cat(tag, ": cached\n"); quit(save = "no") }

# --- Problem setup: 4-band 300x300 ProFound MultiBand example (z=0.0447) ---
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

# --- Shared start: best optimum from the optimizer grid (cached) ---
start_fp <- file.path(res_dir, "start.rds")
if (file.exists(start_fp)) {
  st <- readRDS(start_fp)
} else {
  neval <- 0L
  counted <- function(parm, Data) {
    neval <<- neval + 1L
    ProFit::profitLikeModel(parm, Data)
  }
  t0 <- proc.time()[3]
  fit <- Highlander(MF2F$init, Data = MF2F, likefunc = counted,
                    lower = lower, upper = upper,
                    applyintervals = TRUE, applyconstraints = FALSE,
                    Niters = c(1000, 0), optim_iters = 1, seed = 666,
                    parm.names = MF2F$parm.names, Optimizer = "CMA+L-BFGS-B")
  st <- list(parm = unname(fit$parm), LP = fit$LP, neval = neval,
             wallmin = (proc.time()[3] - t0) / 60)
  saveRDS(st, start_fp)
}
cat("start LP:", round(st$LP, 2), "\n")

NFIN <- 5000
neval <- 0L
counted <- function(parm, Data) {
  neval <<- neval + 1L
  ProFit::profitLikeModel(parm, Data)
}
t0 <- proc.time()[3]
h <- Highlander(st$parm, Data = MF2F, likefunc = counted,
                lower = lower, upper = upper,
                applyintervals = TRUE, applyconstraints = FALSE,
                seed = v$seed, parm.names = MF2F$parm.names,
                Algorithm = v$alg, Niters = c(0, NFIN), optim_iters = 1)
wall <- (proc.time()[3] - t0) / 60

ld <- h$LD_last
ess <- ld$Summary1[rownames(ld$Summary1) %in% MF2F$parm.names, "ESS"]
post <- ld$Posterior1
res <- list(tag = tag, algorithm = ld$Algorithm, seed = v$seed,
            wallmin = wall, neval = neval,
            LP = h$LP, parm = h$parm, best = h$best,
            ESS = ess, accept = ld$Acceptance.Rate,
            niter_final = ld$Iterations, thinning = ld$Thinning,
            summary = ld$Summary1,
            LP_quantiles = quantile(ld$Monitor[, "LP"],
                                    c(0.025, 0.25, 0.5, 0.75, 0.975)),
            post_thin = post[seq(1, nrow(post), length.out = min(2000, nrow(post))), ],
            status = ld$Status)
saveRDS(res, fp)
cat(sprintf("%s (%s): wall %.2f min | neval %d | LP %.2f | minESS %.1f | medESS %.1f | accept %.3f\n",
            tag, ld$Algorithm, wall, neval, h$LP, min(ess), median(ess),
            ld$Acceptance.Rate))