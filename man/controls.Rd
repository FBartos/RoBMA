\name{controls}
\alias{set_selection_likelihood_control}
\alias{set_autofit_control}
\title{Validate fitting and integration controls}
\description{These constructors describe extension and integration settings. Autofit can extend retained samples under time and iteration limits. Grouped selection uses the same integration controls in the sampled graph and posterior replay. The maximum node budget bounds numerical refinement. An unresolved block is reported as an error.}
\usage{
set_selection_likelihood_control(points_per_scramble = 512L, max_points_per_scramble = 8192L, scrambles = 8L,
    relative_tolerance = 0.005, seed = 1L)

set_autofit_control(max_Rhat = 1.05, min_ESS = 500, max_error = NULL, max_SD_error = NULL,
    max_time = list(time = 60, unit = "mins"), sample_extend = "auto", restarts = 10,
    max_extend = 10, check_indicators = FALSE, monitor = NULL, burnin_max_Rhat = "auto",
    burnin_extend = 500, burnin_max_extend = 10)
}
\arguments{
\item{points_per_scramble, max_points_per_scramble, scrambles}{Positive integer integration budgets.}
\item{relative_tolerance}{Positive relative error tolerance.}
\item{seed}{Random seed.}
\item{max_Rhat, min_ESS, max_error, max_SD_error}{Convergence thresholds.}
\item{max_time, sample_extend, restarts, max_extend}{Limit time across initial sampling and extensions. The limit is checked between blocks. Specify the number of draws per extension, maximum number of restarts after a failed initialization and maximum extensions. With \code{sample_extend = "auto"}, growth is estimated from ESS, Monte Carlo errors and R-hat. The requested increase includes a 10 percent margin, rounded up to hundreds and capped at twice the retained chain length rounded down to hundreds. A minimum of 1000 draws takes precedence over that cap.}
\item{check_indicators, monitor}{Indicators and selected monitors.}
\item{burnin_max_Rhat, burnin_extend, burnin_max_extend}{Warm-up R-hat threshold, block size and maximum additional blocks. Use NULL for the threshold to disable screening. A screened block is discarded before sampling continues from its terminal state. Each rebuilt sampler uses the requested adaptation count.}
}
\value{A list of controls.}
