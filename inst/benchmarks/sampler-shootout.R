# Sampler shootout on the ProSpect 8-parameter SED problem: which
# LaplacesDemon algorithm gives the most effective samples per likelihood
# evaluation? All algorithms share an identical warm-up (Highlander defaults:
# 2 x CMA(100) + CHARM(100)) and start the final chain from the same point,
# then run 10000 final iterations. Judge on minimum parameter ESS per 1000
# evaluations, not wall time. Slow (~minutes to hours per cell); run detached:
#   nohup Rscript inst/benchmarks/sampler-shootout.R s_dram > dram.log 2>&1 &
# Results cached per cell in $HIGHLANDER_SAMPLER_DIR (default persistent user
# data path). The DRAM-vs-CHARM tables in the Optimizer-Comparison vignette
# come from these runs.

suppressMessages({
  library(Highlander)
  library(ProSpect)
  library(ProSpectData)
  library(celestial)
})

tag <- commandArgs(trailingOnly = TRUE)[1]
algorithms <- c(s_charm = "CHARM", s_dram = "DRAM", s_dram_n50000 = "DRAM",
                s_ram = "RAM", s_afss = "AFSS", s_twalk = "twalk",
                s_aies = "AIES", s_demc = "DEMC", s_harm = "HARM",
                s_slice = "Slice", s_amwg = "AMWG", s_mtg = "MTM",
                s_refr = "Refractive")
if (is.na(tag) || !tag %in% names(algorithms)) {
  stop("usage: Rscript sampler-shootout.R <tag>, tags: ",
       paste(names(algorithms), collapse = ", "))
}
alg <- algorithms[[tag]]

res_dir <- Sys.getenv("HIGHLANDER_SAMPLER_DIR",
                      file.path(tools::R_user_dir("Highlander", "data"),
                                "highlander-sampler-shootout"))
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
fp <- file.path(res_dir, paste0(tag, ".rds"))
if (file.exists(fp)) { cat(tag, ": cached\n"); quit(save = "no") }

# --- Problem setup: noiseless mock SED, 20 bands (Highlander-Quick-Fit mock) ---
data("BC03lr", package = "ProSpectData")
data("Dale_NormTot", package = "ProSpectData")
data("pivwave", package = "ProSpect")

redshift <- 0.1
filters <- c("FUV_GALEX", "NUV_GALEX", "u_SDSS", "g_SDSS", "r_SDSS", "i_SDSS",
             "Z_VISTA", "Y_VISTA", "J_VISTA", "H_VISTA", "K_VISTA", "W1_WISE",
             "W2_WISE", "W3_WISE", "W4_WISE", "P100_Herschel", "P160_Herschel",
             "S250_Herschel", "S350_Herschel", "S500_Herschel")
filtout <- lapply(filters, function(i) approxfun(getfilt(i)))
temppiv <- pivwave[pivwave$filter %in% filters, ]
agemax <- 13.3e9 - cosdistTravelTime(z = redshift, H0 = 67.8, OmegaM = 0.308) * 1e9
LumDist_Mpc <- cosdistLumDist(z = redshift, H0 = 67.8, OmegaM = 0.308)

inpar <- c(mSFR = 0, mpeak = 0.7, mperiod = 0.3, mskew = 0.3,
           tau_birth = 0, tau_screen = -0.5,
           alpha_SF_birth = 1, alpha_SF_screen = 3)
genSED <- ProSpectSED(massfunc = massfunc_snorm_trunc,
                      mSFR = 10^inpar[1], mpeak = 10^inpar[2],
                      mperiod = 10^inpar[3], mskew = inpar[4],
                      tau_birth = 10^inpar[5], tau_screen = 10^inpar[6],
                      alpha_SF_birth = inpar[7], alpha_SF_screen = inpar[8],
                      z = redshift, Z = Zfunc_massmap_lin, filtout = filtout,
                      Dale = Dale_NormTot, speclib = BC03lr, agemax = agemax,
                      magemax = agemax / 1e9, sparse = 1, waveout = NULL)
flux_input <- data.frame(filter = temppiv$filter, pivwave = temppiv$pivwave,
                         flux = genSED$Photom, fluxerr = genSED$Photom * 0.1)
lower <- c(-4, -2, -1, -0.5, -2.5, -2.5, 0, 0)
upper <- c(3, 1, 1, 1, 1.5, 1, 4, 4)
Data <- list(flux = flux_input,
             arglist = list(z = redshift, massfunc = massfunc_snorm_trunc,
                            agemax = agemax, magemax = agemax / 1e9,
                            Z = Zfunc_massmap_lin, LumDist_Mpc = LumDist_Mpc,
                            sparse = 1, waveout = NULL),
             speclib = BC03lr, Dale = Dale_NormTot, filtout = filtout,
             SFH = SFHfunc, parm.names = names(inpar),
             logged = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE),
             intervals = list(lo = lower, hi = upper), fit = "LD",
             mon.names = "LP", N = length(filters), like = "norm",
             verbose = FALSE)
DataCMA <- Data; DataCMA$fit <- "CMA"

counted <- function() {
  n <- 0L
  list(fn = function(parm, Data) { n <<- n + 1L; ProSpect::ProSpectSEDlike(parm, Data) },
       n = function() n)
}

# --- Shared Lowlander pre-pass and warm-up (cached) ---
ll_fp <- file.path(res_dir, "lowlander.rds")
if (file.exists(ll_fp)) {
  ll <- readRDS(ll_fp)
} else {
  ll <- Lowlander(lower, upper, Data = DataCMA, likefunc = ProSpect::ProSpectSEDlike,
                  liketype = "min", parm.names = names(inpar), seed = 666)
  saveRDS(ll, ll_fp)
}

wu_fp <- file.path(res_dir, "warmup.rds")
if (file.exists(wu_fp)) {
  wu <- readRDS(wu_fp)
} else {
  badpar <- (lower + upper) / 2
  names(badpar) <- names(inpar)
  cw <- counted()
  t0 <- proc.time()[3]
  # Warm-up frozen at CHARM so every algorithm starts from the same point,
  # regardless of the package's current default Algorithm.
  hw <- Highlander(badpar, Data = Data, likefunc = cw$fn, seed = 666,
                   Lowlander = ll, parm.names = names(inpar), Algorithm = "CHARM",
                   Niters = c(1e2, 1e2), optim_iters = 2, NfinalMCMC = 100)
  wu <- list(parm = hw$parm, LP = hw$LP, neval = cw$n(),
             wallmin = (proc.time()[3] - t0) / 60)
  saveRDS(wu, wu_fp)
}
cat("warmup: LP", round(wu$LP, 3), "neval", wu$neval, "\n")

NFIN <- if (tag == "s_dram_n50000") 50000 else 10000
start_parm <- unname(wu$parm)
clf <- counted()
extra <- list()
if (alg == "twalk") {
  # twalk's support check demands identical(x, Model(x)$parm) with x unnamed
  # inside LaplacesDemon, but ProSpectSEDlike names parm; strip output names.
  inner <- clf$fn
  clf$fn <- function(parm, Data) { out <- inner(parm, Data); out$parm <- unname(out$parm); out }
  # SIV must give a finite posterior and differ from Initial.Values: probe
  # small jitter around the warm-up optimum.
  set.seed(4243)
  scale <- (upper - lower) * 0.01
  siv <- NULL
  for (i in 1:100) {
    v <- pmin(pmax(wu$parm + rnorm(length(wu$parm)) * scale, lower), upper)
    if (all(v != wu$parm)) {
      lp <- try(ProSpect::ProSpectSEDlike(v, Data)$LP, silent = TRUE)
      if (!inherits(lp, "try-error") && is.finite(lp)) { siv <- v; break }
    }
  }
  if (is.null(siv)) stop("no usable twalk SIV found")
  extra <- list(LDargs = list(Algorithm = "twalk", Iterations = NFIN, Thinning = 1,
                              Specs = list(SIV = unname(siv), n1 = 4, at = 6, aw = 1.5)))
}
t0 <- proc.time()[3]
h <- do.call(Highlander, c(list(parm = start_parm, Data = Data, likefunc = clf$fn,
             seed = 666, Lowlander = ll, parm.names = names(inpar),
             Algorithm = alg, Niters = c(0, NFIN), optim_iters = 1), extra))
wall <- (proc.time()[3] - t0) / 60

ld <- h$LD_last
ess <- ld$Summary1[rownames(ld$Summary1) %in% Data$parm.names, "ESS"]
post <- ld$Posterior1
res <- list(tag = tag, algorithm = ld$Algorithm, wallmin = wall,
            warm_wallmin = wu$wallmin, warm_neval = wu$neval, neval = clf$n(),
            LP = h$LP, parm = h$parm, best = h$best,
            ESS = ess, accept = ld$Acceptance.Rate,
            niter_final = ld$Iterations, thinning = ld$Thinning,
            summary = ld$Summary1,
            post_thin = post[seq(1, nrow(post), length.out = min(2000, nrow(post))), ],
            status = ld$Status)
saveRDS(res, fp)
cat(sprintf("%s (%s): wall %.2f min | neval %d | LP %.3f | minESS %.1f | medESS %.1f | accept %.3f\n",
            tag, ld$Algorithm, wall, clf$n(), h$LP, min(ess), median(ess),
            ld$Acceptance.Rate))