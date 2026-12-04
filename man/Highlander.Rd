\name{Highlander}
\alias{Highlander}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Highlander
}
\description{
There Can be Only One! Finds the highest points in log-likelihood space by switching between CMA and MCMC phases. Defaults should work pretty well.
}
\usage{
Highlander(parm = NULL, Data, likefunc, likefunctype = NULL, liketype = NULL,
  prior = NULL, Algorithm = "DRAM", seed = 666, lower = NULL, upper = NULL,
  Lowlander = NULL,
  applyintervals = TRUE, updateintervals = FALSE, applyconstraints = TRUE,
  dynlim = 2, ablim = 0, optim_iters = 2, Niters = c(100,100), NfinalMCMC = Niters[2],
  walltime = Inf, Specs = Specs_help(Algorithm, Data, Iterations = Niters[2]),
  CMAargs = list(control=list(maxit=Niters[1])),
  LDargs = list(control = list(abstol = 0.1), Iterations = Niters[2],
    Algorithm = Algorithm, Thinning = 1, Specs = Specs),
  parm.names = NULL, keepall = FALSE, cores = 1L,
  Optimizer = c("CMA", "CMA+BOBYQA", "BOBYQA", "CMA+L-BFGS-B", "L-BFGS-B", "none"),
  POLISHargs = list(control = list(maxeval = 5000, xtol_rel = 1e-8))
  )
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{parm}{
Numeric vector; usual parameter vector- input to \option{likefunc}. May be left as \option{NULL} if either \option{lower} and \option{upper} are given (the midpoint is used) or a \option{Lowlander} object is supplied (\code{Lowlander$best} is used).
}
  \item{Data}{
List; usual data input to \option{likefunc} This is where you should put all additional arguments needs since \code{\link[LaplacesDemon]{LaplacesDemon}} cannot be passed additional likelihood function arguments.
}
  \item{likefunc}{
Function; takes arguments \option{parm} and \option{Data}; can output CMA scalar or LD list classes of outputs (this needs to be communicated by setting \option{likefunctype} as appropriate.
}
  \item{likefunctype}{
Character scalar; if \option{likefunc} outputs just the \code{abs(LP)} then 'CMA', if the list for LD then 'LD' (see \code{\link[LaplacesDemon]{LaplacesDemon}}). If left as NULL then it will attempt to guess the format based on the length of the \option{likefunc} output: if it is length 1 then it assumes \option{likefunctype} = 'CMA', otherwise it will assume 'LD'. This is usually correct.
}
  \item{liketype}{
Character scalar; is the likelihood output by \option{likefunc} defined in a way that means we want to minimise ('min'; Chi^2 type) or maximise ('max'; log-likelihood type) the function? If left as NULL the default assumes the standard minimisation setup of CMA (so 'min'), and maximisation setup of LD (so 'max').
}
  \item{prior}{
Function; optional generic interface for adding a prior. If provided, it must take arguments \option{parm} and \option{Data} (in that order, matching the typical interface of \option{likefunc} when using \code{\link[LaplacesDemon]{LaplacesDemon}} and return a numeric scalar equal to the log-likelihood (i.e. log-density) of the prior evaluated at \option{parm}. This value is added directly to the log-posterior (LP) computed from \option{likefunc}, correctly propagated through both the CMA (where it appropriately modifies the minimised/maximised scalar) and LD (where it is added to \code{LP}, and consistently offsets \code{Dev}) stages, so the reported \option{LP} in the output (and used to pick the \option{best} solution) is always \code{likefunc} log-likelihood + \option{prior} log-density. If left as the default of NULL then no prior contribution is added (equivalent to a flat/uninformative prior), which reproduces previous \code{Highlander} behaviour exactly. Note if \option{Data$prior} is present and \option{prior} is NULL then \option{Data$prior} will be copied into \option{prior} and a replacement function made that always returns 0. This is a safety feature in case the user \option{likefunc} also operates on the \option{Data$prior} and we want to avoid accidentally applying it twice.
}
  \item{Algorithm}{
Character scalar; the short algorithm name recognised by
\code{\link[LaplacesDemon]{LaplacesDemon}}, e.g. \option{DRAM},
\option{CHARM}, \option{AIES}, \option{MWG}. Defaults to \option{DRAM}
(Delayed Rejection Adaptive Metropolis) since version 0.5.0: on correlated
SED and structural-fitting posteriors it produced roughly 40-85x more
effective samples per likelihood evaluation than the previous default
\option{CHARM} (see the \emph{Choosing the Initial Optimiser} vignette).
\option{CHARM} remains available and is a reasonable choice when a
componentwise sampler is preferred. Supported values
are: ADMG, AFSS, AGG, AHMC, AIES, AM, AMM, AMWG, CHARM, DEMC, DRAM, DRM,
ESS, GG, Gibbs, HARM, HMC, HMCDA, IM, INCA, MALA, MCMCMC, MTM, MWG, NUTS,
OHSS, pCN, RAM, RDMH, Refractive, RJ, RSS, RWM, SAMWG, SGLD, Slice, SMWG,
THMC, twalk, UESS, USAMWG, USMWG.
}
  \item{seed}{
Integer scalar/vector; random seed to start the \code{Highlander} function with. If using multiple cores and the length of \option{seed} equals the number of cores, then those values will be used, else the seeds will become \option{seed} + 0:(\option{cores} - 1), i.e. the first job will use the \option{seed} provided, and the second job becomes \option{seed} + 1 etc.
}
  \item{lower}{
Numeric vector; lower limit allowed for \option{parm}; if \option{lower} = NULL and a \option{Lowlander} object is supplied then \code{Lowlander$lower} is used; else if Data$intervals$lo = NULL it becomes the minimum of \option{parm}*(1/\option{dynlim})  - \option{ablim} or \option{parm}*\option{dynlim} - \option{ablim}; else if Data$intervals$lo is not NULL then this will be used instead.
}
  \item{upper}{
Numeric vector; upper limit allowed for \option{parm}; if \option{upper} = NULL and a \option{Lowlander} object is supplied then \code{Lowlander$upper} is used; else if \option{upper} = NULL and Data$intervals$hi = NULL it becomes the maximum of \option{parm}*(1/\option{dynlim})  + \option{ablim} or \option{parm}*\option{dynlim} + \option{ablim}; else if Data$intervals$hi is not NULL then this will be used instead.
}
  \item{Lowlander}{
List; optional return value of a \code{\link{Lowlander}} call, used to seed the parts of \option{Specs} that \code{\link[LaplacesDemon]{LaplacesDemon}} would otherwise guess blind. When supplied, and only when \option{Specs} (and \option{LDargs$Specs}) have been left at their defaults, they are built with \code{Specs_help(Algorithm, Data, Lowlander = Lowlander, Iterations = ..., Thinning = ...)} so that ensemble and grid-based algorithms (\option{AIES}, \option{DEMC}, \option{twalk}, \option{IM}, \option{GG}, \option{AGG}) start from Lowlander's kept in-bounds samples rather than from \code{LaplacesDemon}'s \code{GIV()} generator, which probes from very wide Normal distributions and typically returns \code{NA} for likelihoods that are undefined outside a narrow region. \option{Lowlander} additionally supplies \option{parm}, \option{lower} and \option{upper}, but only where each has been left as \option{NULL}; anything passed explicitly is used as-is, so the object never overrides a user decision. For \option{parm} this means \code{Lowlander$best} is used as the starting point, which is generally what you want: \code{LaplacesDemon} evaluates the model at \option{parm} before it looks at \option{Specs$Z} at all, and for \option{AIES} \code{Z[1,]} is ignored in favour of \option{parm} (the reported thinned chain is walker 1's trajectory). If \option{parm} is outside the finite region the run can abort no matter how good the seeded \option{Z} is. Supplying \option{parm} explicitly from outside the Lowlander region produces a message rather than an override. Anything the user passes as \option{Specs} or embedded in their own \option{LDargs} is never rewritten, so a hand-built \option{Z} remains exactly that (and for \option{DEMC} must be sized for the run length itself; see \code{\link{Specs_help}}). Note the Lowlander object is validated before any parallel dispatch, so a malformed one fails with a single clear error rather than once per worker. Also note that a Lowlander run selects its samples from \option{likefunc} alone; if a \option{prior} is in play it is not reflected in the seeded region unless \option{likefunc} already incorporates it, so treat the seeded values as in-bounds starting points rather than as draws from the posterior.
}
  \item{applyintervals}{
Logical; should the lower and upper intervals be applied by \code{Highlander} directly? This means it will create the list items Data$intervals$lo = lower and Data$intervals$hi = upper. You might want to set this to FALSE when your likelihood function deals with intervals itself using a different structure to the Data$intervals and creating such structures will break functionality inside \option{likefunc} (e.g. this is the case when running with \code{ProFit}).
}
  \item{updateintervals}{
Logical; can intervals be updated based on results of computing the Hessian after each CMA fit? You might never want the \option{lower} and \option{upper} intervals (and the related intervals structure inside \option{data}) to be modified, in which case leave as the default of FALSE. If you do want to update then the marginalised standard deviation is computed from the Hessian matrix, and x3 each value become the new limit if it sits inside the old limit (otherwise the old limit is used instead). When this is TRUE, a matrix of relevant update metrics is printed to screen so users can check it is behaving reasonably.
}
  \item{applyconstraints}{
Logical; should constraints be applied by \code{Highlander} directly? This means it will pass the current \option{parm} through Data$contraints. You might want to set this to FALSE when your likelihood function deals with constraints itself and applying such structures will break functionality inside \option{likefunc} (e.g. this is the case when running with \code{ProFit}).
}
  \item{dynlim}{
Numeric vector; dynamic limit range for automatically defined limits (effectively ignored if \option{dynlim} = 1). See \option{lower} and \option{upper} to see examples of how \option{dynlim} is used in practice.
}
  \item{ablim}{
Numeric vector; absolute limit range for automatically defined limits (effectively ignored if \option{ablim} = 0). See \option{lower} and \option{upper} to see examples of how \option{dynlim} is used in practice.
}
  \item{optim_iters}{
Integer scalar; number of CMA / LD loops.
}
  \item{Niters}{
Integer vector; number of iterations per CMA and LD respectively (must be length 2).
}
  \item{NfinalMCMC}{
Integer scalar; number of iterations to run for the final MCMC run. You might want to make this large if the idea is you are using the previous optimisation steps to find a good starting point, but you want to the final MCMC run using \code{\link[LaplacesDemon]{LaplacesDemon}} to provide detailed posterior inference.
}
  \item{walltime}{
Numeric scalar; the maximum allowed CPU time for \code{Highlander} in minutes. The function will stop with the best solution to date once the walltime has been exceeded (although it does not stop mid CMA or MCMC, so the \option{walltime} will usually be exceeded a bit).
}
  \item{Specs}{
List; \option{Specs} to be passed into \option{LDargs} as a convenience. \option{Specs} is by default populated with the settings obtained from \code{\link{Specs_help}}, if non-defaults are desired then extra arguments can be passed into \code{\link{Specs_help}} via \dots or a fully user-defined list can be constructed obeying the requirements of \code{\link[LaplacesDemon]{LaplacesDemon}} for the \option{Algorithm} being used. For algorithms that need several plausible starting points (\option{AIES}, \option{DEMC}, \option{twalk}, \option{IM}, \option{GG}, \option{AGG}), pass a \code{\link{Lowlander}} result to \code{\link{Specs_help}} so these are seeded from its kept in-bounds samples rather than left for \code{LaplacesDemon} to guess; see \code{\link{Specs_help}}. If the \option{Lowlander} argument is supplied and \option{Specs} is left at its default, this seeding happens automatically and \option{Specs} need not be built by hand at all. Supplying \option{Specs} explicitly always wins: \code{Highlander} then leaves it untouched, even when a \option{Lowlander} object is present.
}
  \item{CMAargs}{
List; arguments to be passed into \code{\link[cmaeshpc]{cmaeshpc}}.
}
  \item{LDargs}{
List; arguments to be passed into \code{\link[LaplacesDemon]{LaplacesDemon}}. Note that \option{Algorithm} and \option{Specs} are passed into the \option{LDargs} by default. Elements the user omits fall back to \code{Niters[2]} for \option{Iterations} and 1 for \option{Thinning}. If a \option{Lowlander} object is supplied and \option{LDargs} itself is provided, any \option{Specs} already embedded in it counts as user-supplied and is likewise never overwritten. Because \option{Iterations} can differ between the CMA/MCMC passes (the final pass uses \option{NfinalMCMC}), auto-seeded \option{Specs} are rebuilt at the true length of each pass; a hand-built \option{DEMC} \code{Z} does not get that treatment and must be sized by the user for the pass it runs in.
}
  \item{parm.names}{
Character vector; optional vector of parameter names. This will over-write the current names in \option{parm} if these also exist. If provided it ensures the \option{parm} and \option{CMA_last$par} outputs are named.
}
  \item{keepall}{
Logical; if FALSE (default) then does nothing extra. If TRUE then: in serial mode (\option{cores} = 1) output objects \option{CMA_all} and \option{LD_all} will be concatenated lists of all CMA and LD iterations respectively; in parallel mode (\option{cores} > 1) the full list of all chain outputs is also returned as \option{High_jobs}, making it easy to inspect or compare individual chains.
}
  \item{cores}{
Positive integer scalar; number of CPU cores to use (default 1). When \option{cores} > 1, \code{Highlander} runs \option{cores} independent optimisation chains in parallel, each starting from a different random seed (\option{seed}, \option{seed}+1, ..., \option{seed}+\option{cores}-1), and returns the chain that achieved the highest LP. On Windows a PSOCK cluster is used (requires the \pkg{Highlander} package to be installed); on Unix-like systems (Linux, macOS) \code{parallel::mclapply} is used. Setting \option{cores} = 1 (the default) gives identical serial behaviour to previous versions and requires no special setup.
}
  \item{Optimizer}{
Character scalar; selects the initial-phase optimisation strategy. One of \option{CMA} (default; legacy CMA-ES behaviour, unchanged), \option{CMA+BOBYQA} (CMA-ES global pass followed by a derivative-free local polish via \code{\link[nloptr]{bobyqa}}), \option{CMA+L-BFGS-B} (CMA-ES then a finite-difference quasi-Newton polish via \code{\link[stats]{optim}}), \option{BOBYQA} or \option{L-BFGS-B} (local optimiser only, no global pass; appropriate when the problem is known to be unimodal or a \code{\link{Lowlander}} pre-pass has removed distant basins), or \option{none} (skip the optimisation phase entirely and go straight to MCMC). CMA-ES converges slowly along ill-conditioned likelihood ridges near the optimum; on such problems a short local polish typically recovers the remaining few chi-squared units (and poorly determined parameters) at a fraction of the cost of longer CMA runs. The polish is only accepted when it strictly improves on the CMA objective; the unpolished point is retained in \code{CMA_last$par_unpolished} / \code{CMA_last$value_unpolished}, and polish details (evaluation count, convergence code) in \code{CMA_last$polish}. The \option{BOBYQA} variants require the suggested \pkg{nloptr} package. \option{Optimizer} and \option{POLISHargs} are forwarded to every chain in multicore mode.
}
  \item{POLISHargs}{
List; control settings for the local polish. \code{control} is passed to \code{\link[nloptr]{bobyqa}} for the BOBYQA variants (default \code{list(maxeval = 5000, xtol_rel = 1e-8)}); for the L-BFGS-B variants \code{maxeval} is translated to \code{maxit} and \code{xtol_rel} dropped, with \code{factr = 1e-3} the default. Ignored when \option{Optimizer} is \option{CMA} or \option{none}.
}
}
\details{
\code{Highlander} is designed to find good global solutions to highly multi-modal likelihood problems. It does this by oscillating between genetic algorithm stages, and classical MCMC stages.

\subsection{Running with a Lowlander object}{
\code{\link{Lowlander}} explores the parameter space with a Latin hypercube design and keeps the samples with the most plausible likelihood, returning shrunk bounds, the best point, and the kept samples themselves. Handing that result to \code{Highlander} via \option{Lowlander} does two things: it seeds \option{Specs} (when you have not supplied your own) so algorithms that need several starting points begin inside the plausible region, and it fills \option{parm}, \option{lower} and \option{upper} where they were left \option{NULL}.

The reason this matters is that when \code{Specs$Z} (or \code{SIV}, \code{mu}, \code{Grid}) is left \code{NULL}, \code{LaplacesDemon} falls back to \code{GIV()}, which searches for usable initial values by evaluating the model at random Normal draws with means in \code{[-100, 100]} and standard deviations in \code{[0.1, 1000]}. On likelihoods that are undefined outside a much narrower region -- the usual case for physical models -- \code{GIV} gives up and returns \code{NA}, leaving walkers stacked at \code{NA} so the chain aborts or never approaches the mode.

The interaction with \option{parm} is worth noting explicitly. \code{LaplacesDemon} evaluates the model at \option{parm} before it looks at \option{Specs$Z}, and stops outright with \code{"The posterior is infinite!"} if that is not finite. Worse, for \option{AIES} the reported thinned chain is walker 1's trajectory and \code{Z[1,]} is ignored, so a good \option{Z} cannot rescue a \option{parm} that sits outside the finite region. Defaulting \option{parm} to \code{Lowlander$best} avoids that trap; passing a \option{parm} from outside the region warns rather than overriding.

All other behaviour is unchanged: with \option{Lowlander} = \code{NULL} (the default) nothing here is different from previous versions.
}
}
\value{
A list output containing:

\item{parm}{Numeric vector; best \option{parm} of all iterations.}
\item{LP}{Numeric scalar; best log-posterior of all iterations.}
\item{diff}{Numeric scalar; LP difference between current best LP and last best LP (if large, might need more \option{optim_iters} and/or \option{Niters}).}
\item{best}{Character scalar; optimisation type of the best solution found: 'CMA', 'CMA+BOBYQA', 'CMA+L-BFGS-B', 'BOBYQA', 'L-BFGS-B', 'LD_Mode', 'LD_Median' or 'LD_Mean'.}
\item{iteration}{Integer scalar; iteration number of best solution.}
\item{CMA_last}{List; output of last initial-phase optimisation (see \code{\link[cmaeshpc]{cmaeshpc}}). When a local polish was accepted it additionally contains \code{polish} (list with \code{par}, \code{value}, \code{neval}, \code{type}, \code{convergence}), \code{par_unpolished} and \code{value_unpolished} (the CMA point before polishing).}
\item{LD_last}{List; output of last MCMC optimisation (see \code{\link[LaplacesDemon]{LaplacesDemon}}).}
\item{N}{Integer scalar; number of observations (approximately the degrees of freedom).}
\item{RedChi2}{Numeric scalar; the approximate reduced Chi^2 of the fit (more for reference than use).}
\item{call}{List; the full call made to \code{Highlander}.}
\item{date}{Date item; the date and time of the call.}
\item{time}{Numeric scalar; run time in minutes.}
\item{CMA_all}{If \option{keepall} is TRUE then a list of all the CMA runs.}
\item{LD_all}{If \option{keepall} is TRUE then a list of all the LD runs.}
\item{LD_last_comb}{List; present when \option{cores} > 1 and \option{keepall} = TRUE. The combined outputs of all \option{LD_last} outputs from the various Highlander jobs run. This is probably what you want to use for exploring combined posteriors etc.}
\item{best_job}{Integer scalar; present when \option{cores} > 1 and \option{keepall} = TRUE. Index (1-based) of the parallel chain that achieved the highest LP.}
\item{High_jobs}{List; present when \option{cores} > 1 and \option{keepall} = TRUE. Contains the full \code{Highlander} output list for every parallel chain, in chain order. Use \option{best_job} to select the winning chain: \code{High_out$High_jobs[[High_out$best_job]]}.}

When run in multicore mode \option{parm} through to \option{LD_all} inclusive are the results of the 'best' run. \option{LD_last_comb}, \option{best_job} and \option{High_jobs} are only present when \option{cores} > 1 and \option{keepall} = TRUE.
}
\author{
Aaron Robotham
}
\seealso{
\code{\link[cmaeshpc]{cmaeshpc}}, \code{\link[LaplacesDemon]{LaplacesDemon}}, \code{\link{Lowlander}}, \code{\link{Specs_help}}, \code{\link{Lowlander_helpers}}
}
\examples{
# Create some fake data (note it needs to be a list, but data need not be called 'x'):

mock = list(x=rnorm(1e3, mean=20, sd=100))

# Make a likelihood evaluator (this is the CMA style simple likelihood):

likefunc = function(parm, Data){
 sum(dnorm(Data$x, parm[1], parm[2], log=TRUE), na.rm=TRUE)
}

# Fit it!

highfit = Highlander(parm=c(-1,2), Data=mock, likefunc=likefunc, liketype='max',
  lower=c(-1e3,1), upper=c(1e3,1e3), parm.names=c('Mean', 'SD'))

# Should be near to 20 (mean) 100 (SD):

highfit$parm

# And we can see the impact of tighter intervals:

highfit = Highlander(parm=c(-1,2), Data=mock, likefunc=likefunc, liketype='max',
  lower=c(19.9,99), upper=c(20.1,101), parm.names=c('Mean', 'SD'))

highfit$CMA_last$par

highfit$LD_last$Summary1

# We can also add a generic prior. The prior function takes parm (and Data) and must
# return the scalar log-likelihood of the prior, which Highlander adds to the LP
# computed from likefunc (correctly propagated through both the CMA and LD stages):

priorfunc = function(parm, Data){
 dnorm(parm[1], mean=0, sd=10, log=TRUE) + dunif(parm[2], min=1, max=1e3, log=TRUE)
}

highfit_prior = Highlander(parm=c(-1,2), Data=mock, likefunc=likefunc, liketype='max',
  prior=priorfunc, lower=c(-1e3,1), upper=c(1e3,1e3), parm.names=c('Mean', 'SD'))

highfit_prior$parm

# CMA-ES can converge slowly along ill-conditioned ridges. A local BOBYQA
# polish after the CMA pass usually recovers the last few chi^2 units cheaply
# (requires the suggested nloptr package):

if(requireNamespace("nloptr", quietly=TRUE)){
  highfit_polish = Highlander(parm=c(-1,2), Data=mock, likefunc=likefunc, liketype='max',
    lower=c(-1e3,1), upper=c(1e3,1e3), parm.names=c('Mean', 'SD'),
    Optimizer='CMA+BOBYQA')

  highfit_polish$CMA_last$polish$neval
}

\dontrun{
# A Lowlander pre-pass finds in-bounds, plausible samples, and handing it to
# Highlander seeds Specs from those samples and fills parm/lower/upper where
# left NULL. This matters for algorithms that need several plausible starting
# points (AIES, DEMC, twalk, IM, GG, AGG), where LaplacesDemon otherwise guesses
# via GIV() and usually fails on likelihoods that are undefined out of a narrow
# region:

intervals = Lowlander(c(-1e3, 1), c(1e3, 1e3), Data = mock, likefunc = likefunc,
                      liketype = 'max', parm.names = c('Mean', 'SD'))

highfit_ll = Highlander(Data = mock, likefunc = likefunc, liketype = 'max',
                        Lowlander = intervals, Algorithm = 'AIES',
                        parm.names = c('Mean', 'SD'))

highfit_ll$parm

# Passing parm, lower or upper explicitly is never overridden by the Lowlander
# object, and neither is a Specs list you build yourself:

highfit_ll2 = Highlander(parm = c(20, 100), Data = mock, likefunc = likefunc,
                         liketype = 'max', Lowlander = intervals,
                         Algorithm = 'AIES', parm.names = c('Mean', 'SD'),
                         lower = c(-1e3, 1), upper = c(1e3, 1e3))
}
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\concept{ optimisation }% use one of  RShowDoc("KEYWORDS")

