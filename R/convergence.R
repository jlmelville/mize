# Returns a termination list if step falls below step_tol
# A zero step is allowed if this is a restart step
check_step_conv <- function(opt, iter, step = NULL, step_tol = NULL) {
  if (
    is.null(step) ||
      is.null(step_tol) ||
      is_restart_iter(opt, iter) ||
      step >= step_tol
  ) {
    return()
  }
  list(what = "step_tol", val = step)
}

# Return a termination list if maximum number of function and/or gradient
# calls has been exceeded
check_counts <- function(opt, max_fn, max_gr, max_fg) {
  terminate <- NULL
  if (!is.null(max_fn) && opt$counts$fn >= max_fn) {
    terminate <- list(
      what = "max_fn",
      val = opt$counts$fn
    )
  } else if (!is.null(max_gr) && opt$counts$gr >= max_gr) {
    terminate <- list(
      what = "max_gr",
      val = opt$counts$gr
    )
  } else if (!is.null(max_fg) && opt$counts$fn + opt$counts$gr >= max_fg) {
    terminate <- list(
      what = "max_fg",
      val = opt$counts$fn + opt$counts$gr
    )
  }
  terminate
}

# Stop optimizer work once any global evaluation budget is exhausted.
terminate_on_budget <- function(opt) {
  convergence <- opt$convergence
  terminate <- check_counts(
    opt,
    convergence$max_fn,
    convergence$max_gr,
    convergence$max_fg
  )
  if (!is.null(terminate)) {
    opt <- set_mize_termination(opt, terminate)
  }
  opt
}

# Stop before a non-finite candidate parameter vector can be observed by a
# later stage or callback.
terminate_on_nonfinite_parameters <- function(opt, par) {
  if (is.null(opt$terminate) && any(!is.finite(par))) {
    opt <- set_mize_termination(
      opt,
      list(what = "par_inf", val = Inf)
    )
  }
  opt
}

# Return the budget termination that would prevent a callback, if any.
callback_budget_termination <- function(opt, callback) {
  if (
    !is.null(opt$terminate) &&
      opt$terminate$what %in% c("max_fn", "max_gr", "max_fg")
  ) {
    return(opt$terminate)
  }

  convergence <- opt$convergence
  count <- opt$counts[[callback]]
  limit <- convergence[[paste0("max_", callback)]]

  if (!is.null(limit) && count >= limit) {
    if (!is.null(opt$terminate)) {
      return(opt$terminate)
    }
    return(list(what = paste0("max_", callback), val = count))
  }

  total <- opt$counts$fn + opt$counts$gr
  if (!is.null(convergence$max_fg) && total >= convergence$max_fg) {
    if (!is.null(opt$terminate)) {
      return(opt$terminate)
    }
    return(list(what = "max_fg", val = total))
  }
}

# Return a termination list if the gradient 2 norm tolerance (grad_tol) or
# infinity norm tolerance is reached. Termination is also indicated if
# any element of the gradient vector is not finite. Requires the gradient
# have already been calculated - this routine does NOT calculate it if it's
# not present
check_gr_conv <- function(opt, iter, grad_tol, ginf_tol) {
  if (!has_gr_curr(opt, iter)) {
    return()
  }

  if (any(!is.finite(opt$cache$gr_curr))) {
    return(list(what = "gr_inf", val = Inf))
  }

  if (!is.null(grad_tol)) {
    gtol <- norm2(opt$cache$gr_curr)
    if (gtol <= grad_tol) {
      return(list(what = "grad_tol", val = gtol))
    }
  }

  if (!is.null(ginf_tol)) {
    gitol <- norm_inf(opt$cache$gr_curr)
    if (gitol <= ginf_tol) {
      return(list(what = "ginf_tol", val = gitol))
    }
  }
}

# Zero is an enabled tolerance. Progress alone cannot stop a run.
has_objective_tolerance <- function(convergence) {
  !is.null(convergence$abs_tol) || !is.null(convergence$rel_tol)
}

# classify_transition() checks for non-finite values before any tolerance.
check_fn_conv <- function(opt, fn_old, fn_new) {
  convergence <- opt$convergence
  if (
    is.null(fn_old) ||
      !has_objective_tolerance(convergence) ||
      is_restart_iter(opt, opt$iter)
  ) {
    return()
  }

  fdelta <- abs(fn_old - fn_new)
  progress_tol <- convergence$progress_tol
  if (!is.null(progress_tol)) {
    progress <- opt$last_check$start - fn_new
    if (
      !is.finite(progress) || progress <= 0 || fdelta / progress >= progress_tol
    ) {
      return()
    }
  }

  if (!is.null(convergence$abs_tol) && fdelta < convergence$abs_tol) {
    return(list(what = "abs_tol", val = fdelta))
  }

  if (!is.null(convergence$rel_tol)) {
    fdenom <- min(abs(fn_new), abs(fn_old))
    rtol <- if (fdenom == 0) {
      if (fdelta == 0) {
        0
      } else {
        Inf
      }
    } else {
      fdelta / fdenom
    }
    if (rtol < convergence$rel_tol) {
      return(list(what = "rel_tol", val = rtol))
    }
  }
}

# True if this iteration was marked as a restart
# Zero step size and function difference is allowed under these circumstances.
is_restart_iter <- function(opt, iter) {
  !is.null(opt$restart_at) && opt$restart_at == iter
}

# A small change can coincide with an incomplete search. Describe the
# terminal search without inferring a global limit from its local result.
fallback_note <- function(what, step) {
  if (
    what %in%
      c("abs_tol", "rel_tol", "step_tol") &&
      identical(step$ls_outcome, "improving_fallback")
  ) {
    return(paste0(
      " (line search used an improving fallback, ",
      step$ls_reason,
      ")"
    ))
  }
  ""
}

mize_termination_summary <- function(terminate, opt) {
  what <- terminate[["what"]]
  criteria <- c(
    abs_tol = "Absolute objective change",
    rel_tol = "Relative objective change",
    grad_tol = "Gradient 2-norm",
    ginf_tol = "Gradient infinity norm",
    step_tol = "Parameter displacement"
  )
  budget_whats <- c("max_iter", "max_fn", "max_gr", "max_fg")
  failure_whats <- c("par_inf", "fn_inf", "gr_inf", "line_search_failed")

  if (what %in% names(criteria)) {
    status <- "converged"
    converged <- TRUE
    message <- paste0(
      criteria[[what]],
      " met ",
      what,
      fallback_note(what, opt$last_step),
      "."
    )
  } else if (what %in% budget_whats) {
    status <- "budget_exhausted"
    converged <- FALSE
    message <- if (what == "max_fg" && terminate$val < opt$convergence$max_fg) {
      "Budget exhausted: max_fg leaves one evaluation. The next trial needs two."
    } else {
      paste0("Budget exhausted: ", what, " reached.")
    }
  } else if (what == "invalid_direction") {
    status <- "failed"
    converged <- FALSE
    message <- "Failed: supplied direction needs a finite negative slope."
  } else if (what == "line_search_failed") {
    status <- "failed"
    converged <- FALSE
    message <- paste0(
      "Failed: line search ended with ",
      terminate[["val"]],
      " and selected no step."
    )
  } else if (what %in% failure_whats) {
    status <- "failed"
    converged <- FALSE
    message <- paste0("Failed: ", what, " encountered.")
  } else {
    status <- "terminated"
    converged <- FALSE
    message <- paste0("Terminated: ", what, ".")
  }

  list(
    converged = converged,
    status = status,
    message = message
  )
}

set_mize_termination <- function(opt, terminate) {
  summary <- mize_termination_summary(terminate, opt)
  opt$terminate <- terminate
  opt$is_terminated <- TRUE
  opt$converged <- summary$converged
  opt$status <- summary$status
  opt$message <- summary$message
  opt
}
