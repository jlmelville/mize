#' @details
#' Supply an objective function and its gradient to [mize()] to run a
#' complete optimization. For a worked example, including how to check the
#' gradient with [check_mize_gradient()], see
#' `vignette("mize", package = "mize")`.
#'
#' To control the iterations yourself, pass `par` and `fg` to [make_mize()]
#' or initialize the optimizer later with [mize_init()]. Use [mize_step()]
#' to advance one iteration. Keep the updated optimizer and parameters
#' together between steps. See
#' `vignette("stateful", package = "mize")` for the full loop.
#'
#' See `vignette("methods", package = "mize")` for help choosing a method
#' and line search. For more on step sizes and search directions, see
#' `vignette("spectral", package = "mize")` and
#' `vignette("preconditioning", package = "mize")`.
#'
#' If the optimizer stops at a poor fit, the
#' [troubleshooting guide](https://jlmelville.github.io/mize/dev/articles/troubleshooting.html)
#' shows how to check convergence and scale the parameters and objective.
"_PACKAGE"
