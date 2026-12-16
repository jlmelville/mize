#' One Step of Optimization
#'
#' Performs one iteration of optimization using a specified optimizer.
#'
#' This function returns both the (hopefully) optimized vector of parameters, and
#' an updated version of the optimizer itself. This is intended to be used when
#' you want more control over the optimization process compared to the more black
#' box approach of the [mize()] function. In return for having to
#' manually call this function every time you want the next iteration of
#' optimization, you gain the ability to do your own checks for convergence,
#' logging and so on, as well as take other action between iterations, e.g.
#' visualization.
#'
#' Each call attempts one complete update, including any momentum and
#' correction. A momentum restart restores the starting parameters and resets
#' momentum. Callback counts include the work spent on the rejected proposal.
#' Stepping an already terminated optimizer returns it and the parameters
#' unchanged without evaluating callbacks. Use [mize_init()] to start a new run.
#'
#' A stateful optimization loop divides stopping work across three calls.
#' [mize_step()] can stop immediately when a hard callback budget is exhausted
#' or an optimization method fails. Ordinary numerical tolerances and
#' `max_iter` are applied by [check_mize_convergence()]. After each active step,
#' call [mize_step_summary()], retain its returned `opt`, and then call
#' [check_mize_convergence()] if the summary did not terminate the optimizer.
#' The examples below show this sequence.
#' A candidate parameter vector containing `Inf`, `NaN`, or `NA` terminates the
#' optimizer with `opt$terminate$what = "par_inf"`; the returned `par` is
#' rolled back to its value at the start of the step.
#'
#' Normally calling this function should return a more optimized vector of
#' parameters than the input, or at least leave the parameters unchanged if no
#' improvement was found, although this is determined by how the optimizer was
#' configured by [make_mize()]. It is very possible to create an
#' optimizer that can cause a solution to diverge. It is the responsibility of
#' the caller to check that the result of the optimization step has actually
#' reduced the value returned from the function being optimized.
#'
#' Details of the `fg` list can be found in the 'Details' section of
#' [mize()].
#'
#' @section Supplying a direction:
#' Use unpreconditioned CG or unnormalized SD with a Wolfe line search
#' (`"HZ"`, `"More-Thuente"`, `"Rasmussen"` or `"Schmidt"`) and no momentum
#' or restart rule. The search tries points of the form
#' `par + alpha * direction`. It keeps its usual initial step estimates,
#' callback budgets and diagnostics. An ordinary CG step after this call
#' uses the supplied vector as its previous direction.
#'
#' Unsupported configurations and malformed vectors raise an error before
#' any callbacks. The slope at `par` must be finite and strictly negative.
#' Otherwise the optimizer stops before the search with
#' `opt$terminate$what = "invalid_direction"` and the slope in
#' `opt$terminate$val`. The result keeps `par` and counts any gradient
#' evaluation needed to check the slope.
#'
#' @param opt Optimizer, created by [make_mize()].
#' @param par Current parameter vector with the dimension supplied to
#'   [mize_init()]. Use the returned `par` with its matching `opt` on the
#'   next call.
#' @param fg Function and gradient list. See the documentation of
#'  [mize()].
#' @param direction Optional finite numeric vector the same length as `par`.
#'   Supply a descent direction for this step only. The default `NULL` lets
#'   the optimizer choose the direction.
#' @return Result of the current optimization step, a list with components:
#'
#' * `opt`: Updated version of the optimizer passed to the `opt`
#'  argument. Should be passed as the `opt` argument in the next iteration.
#' * `par`: Updated version of the parameters passed to the
#'  `par` argument. Should be passed as the `par` argument in the next
#'  iteration.
#' * `nf`: Total number of function evaluations over the optimizer's lifetime.
#'  This count persists across [mize_init()] calls.
#' * `ng`: Total number of gradient evaluations over the optimizer's lifetime.
#'  This count persists across [mize_init()] calls.
#' * `nh`: Total number of accepted Hessian callback evaluations over the
#'  optimizer's lifetime. This count persists across [mize_init()] calls.
#' * `nhi`: Lifetime count of accepted calls to `fg$hi` or a directly
#'  supplied preconditioner, excluding applications of a returned operator.
#' * `nhvp`: Total number of accepted Hessian-vector product callback
#'  evaluations over the optimizer's lifetime, including earlier runs.
#' * `f`: Optional. The new value of the function, evaluated at the
#'  returned value of `par`. Only present if calculated as part of the
#'  optimization step (e.g. during a line search calculation).
#' * `g`: Optional. The gradient vector, evaluated at the returned
#'  value of `par`. Only present if the gradient was calculated as part of
#'  the optimization step (e.g. during a line search calculation.)
#'
#' @seealso [make_mize()] to create a value to pass to `opt`,
#'  [mize_init()] to initialize `opt` before passing it to this
#'  function for the first time. [mize()] creates an optimizer and
#'  carries out a full optimization with it.
#' @examples
#' rosenbrock_fg <- list(
#'   fn = function(x) {
#'     100 * (x[2] - x[1] * x[1])^2 + (1 - x[1])^2
#'   },
#'   gr = function(x) {
#'     c(
#'       -400 * x[1] * (x[2] - x[1] * x[1]) - 2 * (1 - x[1]),
#'       200 * (x[2] - x[1] * x[1])
#'     )
#'   }
#' )
#' rb0 <- c(-1.2, 1)
#'
#' opt <- make_mize(
#'   method = "SD", line_search = "const", step0 = 0.0001,
#'   par = rb0, fg = rosenbrock_fg, max_iter = 3
#' )
#' par <- rb0
#' while (!opt$is_terminated) {
#'   par_old <- par
#'   step_result <- mize_step(opt, par, rosenbrock_fg)
#'   opt <- step_result$opt
#'   par <- step_result$par
#'   if (opt$is_terminated) {
#'     break
#'   }
#'
#'   step_info <- mize_step_summary(opt, par, rosenbrock_fg, par_old)
#'   opt <- step_info$opt
#'   if (opt$is_terminated) {
#'     break
#'   }
#'   opt <- check_mize_convergence(step_info)
#' }
#'
#' # Search along the first coordinate, then let CG choose the next direction.
#' fg <- list(fn = function(x) sum(x^2) / 2, gr = function(x) x)
#' x <- c(2, 1)
#' cg <- make_mize("CG", cg_update = "FR", step0 = 0.5, par = x, fg = fg)
#' first <- mize_step(cg, x, fg, direction = c(-4, 0))
#' second <- mize_step(first$opt, first$par, fg)
#' second$par
#' @export
mize_step <- function(opt, par, fg, direction = NULL) {
  check_optimizer_state(opt, par, "mize_step")
  if (!opt$is_terminated) {
    opt <- terminate_on_budget(opt)
  }
  if (opt$is_terminated) {
    return(step_result(opt, par))
  }

  if (!is.null(direction)) {
    if (!isTRUE(opt$allow_direction)) {
      stop(
        "direction requires unpreconditioned CG or unnormalized SD ",
        "with a Wolfe search and no momentum or restart",
        call. = FALSE
      )
    }
    if (
      !is.numeric(direction) ||
        !is.null(dim(direction)) ||
        length(direction) != length(par) ||
        any(!is.finite(direction))
    ) {
      stop(
        "direction must be a finite numeric vector matching par",
        call. = FALSE
      )
    }
    direction <- as.double(direction)
  }
  trial <- propose_step(opt, par, fg, direction)
  if (!identical(trial$state, "stopped")) {
    trial <- decide_step(trial, fg)
  }
  finish_step(trial, fg)
}

#' Initialize the Optimizer.
#'
#' Prepares the optimizer for use with a specific function and starting point.
#'
#' Should be called after creating an optimizer with [make_mize()] and
#' before beginning any optimization with [mize_step()]. Alternatively,
#' if `fg` and `par` are available when calling
#' [make_mize()], they can be passed to that function and the returned
#' optimizer will already be initialized. [mize_step()] requires an
#' initialized optimizer and does not carry out initialization itself.
#' Reinitialization resets the iteration counter and transient algorithm state,
#' but preserves accumulated function, gradient, Hessian, and inverse-Hessian
#' evaluation counts. Initialization can increase the curvature counts.
#' PHESS requests `fg$hs`, while BFGS and SR1 request a supplied `fg$hi`.
#' Initialization does not guarantee that the objective or gradient has been
#' evaluated at `par`. If caller-owned records need a starting observation,
#' request it with [mize_step_summary()] using `calc_fn = TRUE` or
#' `calc_gr = TRUE`, and retain the `opt` returned by that call. Any requested
#' callback still honors the configured hard budgets.
#'
#' Optional convergence parameters may also be passed here, for use with
#' [check_mize_convergence()]. They are optional if you do your own
#' convergence checking.
#'
#' Details of the `fg` list can be found in the 'Details' section of
#' [mize()].
#'
#' @param opt Optimizer, created by [make_mize()].
#' @param par Vector of initial values for the function to be optimized over.
#' @param fg Function and gradient list. See the documentation of
#'   [mize()].
#' @param max_iter (Optional). Maximum number of iterations. See the
#'   'Convergence' section of [mize()] for details.
#' @param max_fn (Optional). Maximum number of function evaluations. See the
#'   'Convergence' section of [mize()] for details.
#' @param max_gr (Optional). Maximum number of gradient evaluations. See the
#'   'Convergence' section of [mize()] for details.
#' @param max_fg (Optional). Maximum number of function or gradient evaluations.
#'   See the 'Convergence' section of [mize()] for details.
#' @param abs_tol (Optional). Absolute tolerance for comparing two function
#'   evaluations. See the 'Convergence' section of [mize()] for
#'   details.
#' @param rel_tol (Optional). Relative tolerance for comparing two function
#'   evaluations. See the 'Convergence' section of [mize()] for
#'   details.
#' @param grad_tol (Optional). Absolute tolerance for the length (l2-norm) of
#'   the gradient vector. See the 'Convergence' section of [mize()]
#'   for details.
#' @param ginf_tol (Optional). Absolute tolerance for the infinity norm (maximum
#'   absolute component) of the gradient vector. See the 'Convergence' section
#'   of [mize()] for details.
#' @param step_tol (Optional). Absolute tolerance for the size of the parameter
#'   update. See the 'Convergence' section of [mize()] for details.
#' @return Initialized optimizer.
#' @export
#' @examples
#'
#' # Create an optimizer
#' opt <- make_mize(method = "L-BFGS")
#'
#' # Function to optimize and starting point defined after creating optimizer
#' rosenbrock_fg <- list(
#'   fn = function(x) {
#'     100 * (x[2] - x[1] * x[1])^2 + (1 - x[1])^2
#'   },
#'   gr = function(x) {
#'     c(
#'       -400 * x[1] * (x[2] - x[1] * x[1]) - 2 * (1 - x[1]),
#'       200 * (x[2] - x[1] * x[1])
#'     )
#'   }
#' )
#' rb0 <- c(-1.2, 1)
#'
#' # Initialize with function and starting point before commencing optimization
#' opt <- mize_init(opt, rb0, rosenbrock_fg, max_iter = 3)
#'
#' # Finally, commence a terminal-aware optimization loop
#' par <- rb0
#' while (!opt$is_terminated) {
#'   par_old <- par
#'   step_result <- mize_step(opt, par, rosenbrock_fg)
#'   opt <- step_result$opt
#'   par <- step_result$par
#'   if (opt$is_terminated) {
#'     break
#'   }
#'
#'   step_info <- mize_step_summary(opt, par, rosenbrock_fg, par_old)
#'   opt <- step_info$opt
#'   if (opt$is_terminated) {
#'     break
#'   }
#'   opt <- check_mize_convergence(step_info)
#' }
mize_init <- function(
  opt,
  par,
  fg,
  max_iter = Inf,
  max_fn = Inf,
  max_gr = Inf,
  max_fg = Inf,
  abs_tol = NULL,
  rel_tol = abs_tol,
  grad_tol = NULL,
  ginf_tol = NULL,
  step_tol = NULL
) {
  mize_validate_initial_par(par)

  supplied <- list(
    max_iter = !missing(max_iter),
    max_fn = !missing(max_fn),
    max_gr = !missing(max_gr),
    max_fg = !missing(max_fg),
    abs_tol = !missing(abs_tol),
    rel_tol = !missing(rel_tol) || !missing(abs_tol),
    grad_tol = !missing(grad_tol),
    ginf_tol = !missing(ginf_tol),
    step_tol = !missing(step_tol)
  )
  values <- list(
    max_iter = max_iter,
    max_fn = max_fn,
    max_gr = max_gr,
    max_fg = max_fg,
    abs_tol = abs_tol,
    rel_tol = rel_tol,
    grad_tol = grad_tol,
    ginf_tol = ginf_tol,
    step_tol = step_tol
  )

  check_stages(opt)
  opt$n_par <- length(par)
  opt$iter <- 0
  opt$is_initialized <- FALSE
  opt$terminate <- NULL
  opt$is_terminated <- FALSE
  opt$converged <- NULL
  opt$status <- NULL
  opt$message <- NULL
  opt$ok <- NULL
  opt$restart_at <- NULL
  opt$cache <- list()
  opt$last_check <- NULL

  if (is.null(opt$convergence)) {
    opt$convergence <- list()
  }
  for (name in names(values)) {
    if (supplied[[name]] || !(name %in% names(opt$convergence))) {
      opt$convergence[name] <- values[name]
    }
  }
  mize_validate_convergence_controls(opt$convergence)

  opt <- initialize_stages(opt, par, fg)
  opt$last_step <- step_diagnostics(opt$stages$gradient_descent$step_size)
  opt$last_step$mu <- opt$stages$momentum$step_size$value
  opt$is_initialized <- TRUE
  terminate_on_budget(opt)
}
