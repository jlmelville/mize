#' Mize Step Summary
#'
#' Produces a result summary for an optimization iteration. Information such as
#' function value, gradient norm and step size may be returned.
#'
#' By default, the summary returns the cached function value, or calculates
#' it if an absolute or relative tolerance requires it. Gradient tolerances
#' request the corresponding norms. Set `calc_gr = TRUE` to get the gradient
#' vector and both norms, for example to record the gradient before the first
#' call to [mize_step()].
#'
#' The summary reuses observations cached at `par`. When both values are
#' needed and both fit the budget, it calls `fg$fg` if supplied. This counts
#' as one function and one gradient evaluation. With only one combined
#' evaluation left, the function takes priority. Keep the returned `opt` so
#' the next step can reuse the observations when applicable.
#'
#' Requested objective and gradient calculations honor the optimizer's hard
#' callback budgets. If a request would exceed a budget, the corresponding
#' field is omitted and the returned `opt` records the termination. Always
#' retain this updated optimizer before continuing. This summary does not apply
#' ordinary numerical tolerances or `max_iter`; pass it to
#' [check_mize_convergence()] for those checks. Non-finite observations are
#' likewise interpreted there.
#'
#' @param opt Initialized optimizer, including one returned by [mize_step()].
#' @param par Current parameter vector corresponding to `opt`. Use the initial
#'   parameters before the first step and the returned parameters afterwards.
#' @param fg Function and gradient list. See the documentation of
#'  [mize()].
#' @param par_old (Optional). Vector of parameters at the end of the previous
#'  iteration. Supply this to measure the step for `step_tol`. Without it,
#'  the displacement is omitted unless [mize_step()] recorded it to classify
#'  a line search that selected no step.
#' @param calc_fn (Optional). If `TRUE`, force calculation of function if
#'  not already cached in `opt`, even if it would not be needed for
#'  convergence checking.
#' @param calc_gr (Optional). Set to `TRUE` to return the gradient and both
#'   norms, evaluating the gradient if needed. The default `NULL` lets the
#'   gradient tolerances determine whether to evaluate it. `FALSE` prevents
#'   a new gradient evaluation.
#' @return A list containing the available items below. Items whose owning
#' method or calculation did not supply a value are omitted.
#'
#' * `opt`: Optimizer with updated state (e.g. function and gradient
#'  counts).
#' * `iter`: Iteration number.
#' * `f`: Function value at `par`.
#' * `g`: Gradient vector at `par`, only when `calc_gr = TRUE`.
#' * `g2n`: 2-norm of the gradient at `par`.
#' * `ginfn`: Infinity-norm of the gradient at `par`.
#' * `nf`: Number of function evaluations so far.
#' * `ng`: Number of gradient evaluations so far.
#' * `nh`: Number of accepted Hessian callback evaluations so far.
#' * `nhi`: Number of accepted calls to `fg$hi` or a directly supplied
#'  preconditioner so far, excluding applications of a returned operator.
#' * `nhvp`: Number of accepted Hessian-vector product callbacks so far.
#' * `step`: Size of the step between `par_old` and `par`,
#'  when known. An unmeasured displacement cannot satisfy `step_tol`.
#' * `alpha`: Step length selected for the completed gradient descent sub-step.
#'   Zero means that sub-step selected no movement; a later momentum stage can
#'   still produce a nonzero complete `step`. Before the first step, this is the
#'   initialized step length, if available.
#' * `mu`: Momentum coefficient for this iteration.
#' * `alpha_init`: Initial line-search step length after safeguards.
#' * `slope_init`: Directional derivative at the start of the line search.
#' * `ls_reason`: Reason the line search stopped.
#' * `ls_outcome`: Kind of point selected by the line search.
#' * `ls_nf`, `ls_ng`: Function and gradient callbacks owned by the line search.
#' * `direction_reason`: Exact-Newton direction provenance.
#'
#' See the 'Progress' section of [mize()] for diagnostic value meanings.
#' @export
#' @examples
#' rb_fg <- list(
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
#' opt <- make_mize(method = "BFGS", par = rb0, fg = rb_fg, max_iter = 30)
#' mize_res <- mize_step(opt = opt, par = rb0, fg = rb_fg)
#' # Get info about first step, use rb0 to compare new par with initial value
#' step_info <- mize_step_summary(mize_res$opt, mize_res$par, rb_fg, rb0)
#' opt <- step_info$opt
#' if (!opt$is_terminated) {
#'   opt <- check_mize_convergence(step_info)
#' }
mize_step_summary <- function(
  opt,
  par,
  fg,
  par_old = NULL,
  calc_fn = NULL,
  calc_gr = NULL
) {
  check_optimizer_state(opt, par, "mize_step_summary")
  if (
    !is.null(par_old) &&
      (!is.numeric(par_old) ||
        !is.null(dim(par_old)) ||
        length(par_old) != opt$n_par)
  ) {
    stop(
      "par_old must be a numeric vector of length ",
      opt$n_par,
      call. = FALSE
    )
  }
  if (!is.null(calc_fn)) {
    mize_validate_flag(calc_fn, "calc_fn")
  }
  if (!is.null(calc_gr)) {
    mize_validate_flag(calc_gr, "calc_gr")
  }

  iter <- opt$iter
  # An internal flag useful for unit tests: if FALSE, doesn't count any
  # fn/gr calculations towards their counts. Can still get back fn/gr values
  # without confusing the issue of the expected number of fn/gr evaluations
  if (!is.null(opt$count_res_fg)) {
    count_fg <- opt$count_res_fg
  } else {
    count_fg <- TRUE
  }

  # Whether and what convergence info to calculate if fn/gr calculation not
  # explicitly asked for
  if (is.null(calc_fn)) {
    calc_fn <- is_finite_numeric(opt$convergence$abs_tol) ||
      is_finite_numeric(opt$convergence$rel_tol)
  }

  gr_norms <- c()
  if (is_finite_numeric(opt$convergence$grad_tol)) {
    gr_norms <- c(gr_norms, 2)
  }
  if (is_finite_numeric(opt$convergence$ginf_tol)) {
    gr_norms <- c(gr_norms, Inf)
  }
  return_gr <- isTRUE(calc_gr)
  if (return_gr) {
    gr_norms <- c(2, Inf)
  }
  if (is.null(calc_gr)) {
    calc_gr <- length(gr_norms) > 0
  }

  f <- if (has_fn_curr(opt, iter + 1)) opt$cache$fn_curr
  g <- if (has_gr_curr(opt, iter + 1)) opt$cache$gr_curr
  need_fn <- calc_fn && is.null(f)
  need_gr <- calc_gr && is.null(g)
  joint <- if (count_fg && need_fn && need_gr) observe_joint(opt, par, fg)
  if (!is.null(joint)) {
    opt <- joint$opt
    f <- joint$value[["fn"]]
    g <- joint$value[["gr"]]
  } else if (count_fg) {
    if (need_fn) {
      obs <- observe_point(opt, par, fg, "fn")
      opt <- obs$opt
      f <- obs$value
    }
    if (need_gr) {
      obs <- observe_point(opt, par, fg, "gr")
      opt <- obs$opt
      g <- obs$value
    }
  } else {
    if (need_fn) {
      f <- evaluate_fn(fg, par)
    }
    if (need_gr) g <- evaluate_gr(fg, par)
  }

  if (count_fg && need_fn && !is.null(f)) {
    opt <- set_fn_curr(opt, f, iter + 1)
  }
  if (count_fg && need_gr && !is.null(g) && grad_is_first_stage(opt)) {
    opt <- set_gr_curr(opt, g, iter + 1)
  }
  g2n <- if (!is.null(g) && 2 %in% gr_norms) norm2(g)
  ginfn <- if (!is.null(g) && Inf %in% gr_norms) norm_inf(g)

  if (iter > 0 && !is.null(par_old)) {
    step_size <- norm2(par - par_old)
  } else {
    step_size <- opt$last_step$displacement
  }

  facts <- opt$last_step
  res <- list(
    opt = opt,
    f = f,
    g2n = g2n,
    ginfn = ginfn,
    nf = opt$counts$fn,
    ng = opt$counts$gr,
    nh = opt$counts$hs,
    nhi = opt$counts$hi,
    nhvp = opt$counts$hvp,
    step = step_size,
    alpha = if (is.null(facts$alpha)) 0 else facts$alpha,
    iter = iter
  )

  facts[c("alpha", "state", "displacement")] <- NULL
  if ("momentum" %in% names(opt$stages) && is.null(facts$mu)) {
    facts$mu <- 0
  }
  res <- c(res, facts)
  if (return_gr) {
    res$g <- g
  }
  Filter(Negate(is.null), res)
}

line_search_no_step_termination <- function(mize_step_info) {
  if (
    !identical(mize_step_info$ls_outcome, "no_step") ||
      !isTRUE(mize_step_info$step == 0)
  ) {
    return(NULL)
  }

  opt <- mize_step_info$opt
  if (
    !is.null(opt$terminate) &&
      opt$terminate$what %in% c("max_fn", "max_gr", "max_fg")
  ) {
    return(opt$terminate)
  }

  convergence <- opt$convergence
  terminate <- check_counts(
    opt,
    convergence$max_fn,
    convergence$max_gr,
    convergence$max_fg
  )
  if (!is.null(terminate)) {
    return(terminate)
  }

  list(
    what = "line_search_failed",
    val = mize_step_info$ls_reason
  )
}


#' Check Optimization Convergence
#'
#' Updates the optimizer with information about convergence or termination,
#' signaling if the optimization process should stop.
#'
#' On returning from this function, the updated value of `opt` will
#' contain:
#'
#' * A boolean value `is_terminated` which is `TRUE` if
#' termination has been indicated, and `FALSE` otherwise.
#' * A boolean value `converged` which is `TRUE` only if
#' termination was caused by a convergence tolerance.
#' * A string `status` classifying the termination as `"converged"`,
#' `"budget_exhausted"`, `"failed"`, or `"terminated"`.
#' * A string `message` describing the termination.
#' * A list `terminate` if `is_terminated` is `TRUE`. This
#' contains two items: `what`, a short string describing what caused the
#' termination, and `val`, the value of the termination criterion that
#' caused termination. This list will not be present if `is_terminated` is
#' `FALSE`.
#'
#' Convergence criteria are checked here after [mize_step_summary()] has gathered
#' the observations they require. To set these criteria, use [make_mize()] or
#' [mize_init()]. In a stateful loop, first retain `mize_step_info$opt`; it may
#' already be terminal because a requested observation exhausted a hard callback
#' budget. Call this function only while that optimizer remains active.
#'
#' Objective change is measured between distinct checked iterations with
#' objective values. To compare the first update with the starting point,
#' check an initial summary and keep the returned optimizer. Repeating the
#' check at the same iteration cannot establish zero objective change.
#'
#' @param mize_step_info Step info for this iteration, created by
#'   [mize_step_summary()]
#' @return `opt` updated with convergence and termination data. See
#'   'Details'.
#' @export
#' @examples
#' rb_fg <- list(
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
#' opt <- make_mize(method = "BFGS", par = rb0, fg = rb_fg, max_iter = 30)
#' mize_res <- mize_step(opt = opt, par = rb0, fg = rb_fg)
#' step_info <- mize_step_summary(mize_res$opt, mize_res$par, rb_fg, rb0)
#' opt <- step_info$opt
#' if (!opt$is_terminated) {
#'   opt <- check_mize_convergence(step_info)
#' }
check_mize_convergence <- function(mize_step_info) {
  if (
    !is.list(mize_step_info) ||
      !is.list(mize_step_info$opt) ||
      !isTRUE(mize_step_info$opt$is_initialized) ||
      !identical(mize_step_info$iter, mize_step_info$opt$iter)
  ) {
    stop(
      "check_mize_convergence() requires a matching mize_step_summary() result",
      call. = FALSE
    )
  }
  if (mize_step_info$opt$is_terminated) {
    return(mize_step_info$opt)
  }
  classify_transition(mize_step_info)
}

classify_transition <- function(
  mize_step_info,
  check_tolerances = TRUE,
  check_gradient = TRUE
) {
  opt <- mize_step_info$opt
  convergence <- opt$convergence
  # A rolled back hard stop is not a completed zero-change iteration.
  if (identical(opt$last_step$state, "stopped")) {
    return(opt)
  }
  terminate <- line_search_no_step_termination(mize_step_info)
  if (!is.null(terminate)) {
    return(set_mize_termination(opt, terminate))
  }
  if (has_fn_curr(opt, opt$iter + 1) && !is.finite(opt$cache$fn_curr)) {
    return(set_mize_termination(
      opt,
      list(what = "fn_inf", val = opt$cache$fn_curr)
    ))
  }
  terminate <- check_gr_conv(
    opt,
    opt$iter + 1,
    if (check_gradient) convergence$grad_tol,
    if (check_gradient) convergence$ginf_tol
  )
  if (!is.null(terminate)) {
    return(set_mize_termination(opt, terminate))
  }
  # The starting observation seeds the comparison. Rechecking a summary
  # must not count as a second, unchanged iterate.
  previous <- opt$last_check
  if (
    (check_tolerances || opt$iter == 0) &&
      has_fn_curr(opt, opt$iter + 1) &&
      !identical(previous$iter, opt$iter)
  ) {
    fn_new <- opt$cache$fn_curr
    opt$last_check <- list(iter = opt$iter, value = fn_new)
    terminate <- check_fn_conv(
      opt,
      opt$iter,
      previous$value,
      fn_new,
      convergence$abs_tol,
      convergence$rel_tol
    )
    if (!is.null(terminate)) {
      return(set_mize_termination(opt, terminate))
    }
  }

  if (!check_tolerances) {
    return(terminate_on_budget(opt))
  }
  terminate <- check_counts(
    opt,
    convergence$max_fn,
    convergence$max_gr,
    convergence$max_fg
  )
  if (!is.null(terminate)) {
    return(set_mize_termination(opt, terminate))
  }

  terminate <- check_step_conv(
    opt,
    opt$iter,
    mize_step_info$step,
    convergence$step_tol
  )
  if (!is.null(terminate)) {
    return(set_mize_termination(opt, terminate))
  }

  if (
    !is.null(convergence$max_iter) &&
      opt$iter >= convergence$max_iter
  ) {
    opt <- set_mize_termination(
      opt,
      list(what = "max_iter", val = convergence$max_iter)
    )
  }

  opt
}
