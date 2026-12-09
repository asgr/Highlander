Lowlander = function(lower, upper, Data, likefunc, Nsamp = 'auto', pcut = 0.1,
                     sigcut = NULL, corcut = 0, liketype = NULL, parm.names = NULL,
                     seed = 666, latin = NULL, ncores = 1L) {

  # Input validation
  lower = as.numeric(lower)
  upper = as.numeric(upper)

  if (length(lower) == 0 || length(lower) != length(upper) ||
      anyNA(lower) || anyNA(upper)) {
    stop("'lower' and 'upper' must be numeric vectors of the same length (> 0) with no NA values.")
  }

  if(is.character(Nsamp)){
    if(Nsamp[1] == 'auto'){
      Nsamp = min(50L * length(lower), 2000L)
    }else{
      stop("Nsamp must be a positive integer (>= 1) or 'auto'.")
    }
  }

  if (length(Nsamp) != 1L || is.na(Nsamp) || !is.finite(Nsamp) ||
      Nsamp < 1 || Nsamp != floor(Nsamp) || Nsamp > .Machine$integer.max) {
    stop("Nsamp must be a positive integer (>= 1) or 'auto'.")
  }
  Nsamp = as.integer(Nsamp)

  if (length(pcut) != 1L || is.na(as.numeric(pcut)) || as.numeric(pcut) <= 0 || as.numeric(pcut) >= 1) {
    stop("'pcut' must be a number strictly between 0 and 1.")
  }
  pcut = as.numeric(pcut)

  ncores = as.integer(ncores)
  if (ncores < 1 ) {
    stop("'ncores' must be integer >= 1.")
  }

  Npar = length(lower)

  # Set seed for reproducibility before generating LHS
  if (!is.null(seed)) {
    set.seed(seed)
  }

  if (!is.null(parm.names) && length(parm.names) != Npar){
    stop("parm.names must be NULL or have length equal to number of parameters.")
  }


  # Generate LHS if not supplied; only require lhs package when needed
  if (is.null(latin)) {
    if (!requireNamespace("lhs", quietly = TRUE)) {
      stop("The 'lhs' package is required to generate LHS designs but is not installed. ",
           "Install it with: install.packages('lhs')")
    }
    latin = lhs::randomLHS(Nsamp, Npar)
  } else {
    # Validate user-supplied latin: must be a numeric matrix of the right shape with values in [0, 1]
    if (!is.matrix(latin) || !is.numeric(latin) || nrow(latin) < Nsamp || ncol(latin) < Npar) {
      stop(paste0("'latin' must be a numeric matrix with at least", Nsamp, " rows (Nsamp) ",
                  "andat least", Npar, " columns (length(lower))."))
    }
    if (anyNA(latin) || any(latin < 0 | latin > 1)) {
      stop("All values in 'latin' must be finite numbers in [0, 1] with no NAs.")
    }
    if(dim(latin)[2] > Npar){
      latin = latin[,1:Npar]
    }
  }

  colnames(latin) = parm.names

  # Map unit-cube LHS samples to physical parameter bounds
  latin_mod = matrix(NA_real_, nrow = Nsamp, ncol = Npar)

  colnames(latin_mod) = parm.names

  for (j in seq_len(Npar)) {
    latin_mod[, j] = lower[j] + latin[, j] * (upper[j] - lower[j])
  }

  # Evaluate likefunc in parallel (Windows-safe). The results are kept as a
  # list rather than unlisted straight away, so the shape of what each
  # evaluation returned can be checked first (below).
  if (.Platform$OS.type == "windows" && ncores > 1L) {
    # PSOCK cluster for Windows multi-core
    cl = parallel::makeCluster(ncores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, varlist = c("latin_mod", "Data", "likefunc"),
                            envir = environment())
    raw = parallel::parLapply(cl, seq_len(Nsamp),
                              function(i) likefunc(latin_mod[i, ], Data))
  } else {
    raw = parallel::mclapply(seq_len(Nsamp),
                             function(i) likefunc(latin_mod[i, ], Data),
                             mc.cores = ncores)
  }

  # `output` has to be one value per row of latin_mod, because `keep` is an
  # index into latin_mod's rows. unlist() quietly breaks that alignment: a
  # length-0 result (NULL) shifts every later sample up a row, and a length-4
  # result (the LaplacesDemon-style list) leaves `output` Nsamp*4 long, which
  # surfaces much later as an opaque subscript error. Reject both here, where
  # the offending sample numbers are still known.
  # Name at most a few offending rows; a likefunc that is wrong for one sample
  # is almost always wrong for all of them, and a full index is just noise.
  .first = function(idx, n = 5L) idx[seq_len(min(n, length(idx)))]
  .samples = function(idx) paste0(if (length(idx) > 1L) "samples " else "sample ",
                                  paste(.first(idx), collapse = ", "))

  len = vapply(raw, length, integer(1))
  badlen = which(len != 1L)
  if (length(badlen) > 0L) {
    stop(paste0(
      "'likefunc' must return a single numeric value for each sample, but it ",
      "returned ", paste(unique(len[badlen]), collapse = "/"), " value(s) for ",
      length(badlen), " of ", Nsamp, " samples (e.g. ", .samples(badlen),
      "). This is usually the LaplacesDemon-style list output (LP, Dev, ",
      "Monitor, ...); Lowlander needs one scalar per sample, so wrap it and ",
      "pick the element you want, e.g. likefunc = function(parm, Data) ",
      "mylikefunc(parm, Data)$LP."))
  }
  badtype = which(!vapply(raw, is.numeric, logical(1)))
  if (length(badtype) > 0L) {
    stop(paste0("'likefunc' must return numeric values, but ", .samples(badtype),
                " returned ", class(raw[[badtype[1]]])[1], "."))
  }
  output = unlist(raw)

  # liketype refers to the scalar likefunc returned. Left NULL it is inferred
  # from the sample values: Chi^2-style costs are bounded below by ~0, while
  # log-likelihood/log-posterior scalars (e.g. the documented $LP wrapper) go
  # deeply negative on out-of-region draws, so any value below -2 means we
  # must maximise. The old hardcoded 'min' default silently kept the WORST
  # samples for exactly that wrapper. Values that never dip below -2 are
  # ambiguous (a near-optimum log-likelihood can be entirely positive), so
  # 'min' is still assumed there but the assumption is stated, not hidden.
  if (is.null(liketype)) {
    finite_out = output[is.finite(output)]
    if (length(finite_out) > 0 && min(finite_out) < -2) {
      liketype = 'max'
      message("Lowlander: likefunc values reach ", round(min(finite_out), 2),
              ", which looks like a log-likelihood/log-posterior rather than a ",
              "Chi^2-style cost, so liketype = 'max' was assumed (keeping the ",
              "largest values). Pass liketype = 'min' explicitly if smaller ",
              "values are better.")
    } else {
      liketype = 'min'
      message("Lowlander: liketype = 'min' assumed (keeping the smallest ",
              "likefunc values, the Chi^2/cost convention). If likefunc ",
              "returns a log-likelihood/log-posterior, pass liketype = 'max' ",
              "instead, or the WORST samples will be kept.")
    }
  }
  if (length(liketype) != 1L || !liketype %in% c('min', 'max')) {
    stop("'liketype' must be 'min' or 'max' (or NULL to auto-detect).")
  }

  # Determine which samples to keep based on quantile cut
  good = is.finite(output)
  output_good = output[good]
  latin_mod_good = latin_mod[good,]

  cor_data = suppressWarnings(
    cor(cbind(latin_mod_good, output_good), use = "pairwise.complete.obs")
  )


  if(!is.null(parm.names)){
    colnames(cor_data) = c(parm.names, 'Out')
    rownames(cor_data) = c(parm.names, 'Out')
  }else{
    colnames(cor_data) = NULL
    rownames(cor_data) = NULL
  }

  if (liketype == 'min') {
    cutval = as.numeric(quantile(output_good, pcut, na.rm = TRUE))
    keep = which(output <= cutval & good) #this is correct since we want IDs rel to original output rowID
    best = latin_mod_good[which.min(output_good),]
  } else {
    cutval = as.numeric(quantile(output_good, 1 - pcut, na.rm = TRUE))
    keep = which(output >= cutval & good) #this is correct since we want IDs rel to original output rowID
    best = latin_mod_good[which.max(output_good),]
  }

  # Ensure enough kept points to shrink the parameter space safely.
  # Need at least Npar + 2 points so that min/max bounds differ from each other
  # across all Npar dimensions and there is room to shrink. The expected keep
  # count is pcut x Nsamp, so name the design that would clear the bar rather
  # than a bare "increase Nsamp or pcut": a fixed Nsamp that works at 8
  # parameters can fail at 16 for exactly this reason.
  need = Npar + 2L
  if (length(keep) < need) {
    nsamp_needed = ceiling(need / pcut)
    stop(paste0("Too few plausible points kept (", length(keep), ") to shrink safely; ",
                "need at least Npar + 2 = ", need, ". ",
                "With pcut = ", pcut, " the design must draw at least ceiling((",
                "Npar + 2) / pcut) = ", nsamp_needed,
                " samples (fewer if many samples are non-finite). Use Nsamp = ",
                nsamp_needed, " or larger, or Nsamp = 'auto' (",
                min(50L * Npar, 2000L), " for Npar = ", Npar,
                "), or raise pcut (current ", pcut, ")."))
  }

  kept_pars = latin_mod[keep, , drop = FALSE]

  if(is.null(sigcut)){
    # Compute new parameter bounds from kept samples
    new_lower = apply(kept_pars, 2, min)
    new_upper = apply(kept_pars, 2, max)
  }else{
    sigcut_pval = pnorm(-sigcut)
    new_lower = apply(kept_pars, 2, quantile, sigcut_pval)
    new_upper = apply(kept_pars, 2, quantile, 1 - sigcut_pval)
  }

  if(corcut > 0){
    cor_sel = is.finite(cor_data[1:Npar, Npar + 1L]) & (abs(cor_data[1:Npar, (Npar + 1L)]) < corcut)
    new_lower[cor_sel] = lower[cor_sel]
    new_upper[cor_sel] = upper[cor_sel]
  }

  vol_red = prod(new_upper - new_lower) / prod(upper - lower)

  frac_keep = as.numeric(length(keep) / Nsamp)

  return(invisible(list(
    lower     = new_lower,
    upper     = new_upper,
    best      = best,
    output    = output,
    keep      = keep,
    bad       = which(!good),
    vol_red   = vol_red,
    frac_keep = frac_keep,
    cutval    = cutval,
    cor_data  = cor_data,
    latin     = latin,
    latin_mod = latin_mod,
    liketype  = liketype
  )))
}
