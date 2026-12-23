# Optimizer ---------------------------------------------------------------

mize_validate_loop_cadence <- function(
  check_conv_every,
  log_every,
  verbose,
  store_progress
) {
  mize_validate_flag(verbose, "verbose")
  mize_validate_flag(store_progress, "store_progress")
  if (!is.null(check_conv_every)) {
    mize_validate_count(check_conv_every, "check_conv_every", minimum = 1)
  }
  if (store_progress && is.null(check_conv_every)) {
    stop(
      "check_conv_every must be non-NULL if store_progress is TRUE",
      call. = FALSE
    )
  }
  if (verbose && is.null(check_conv_every)) {
    stop(
      "check_conv_every must be non-NULL if verbose is TRUE",
      call. = FALSE
    )
  }
  if ((verbose || store_progress) && !is.null(check_conv_every)) {
    mize_validate_count(log_every, "log_every", minimum = 1)
  }

  invisible(NULL)
}

# Repeatedly minimizes par using opt until one of the termination conditions
# is met
opt_loop <- function(
  opt,
  par,
  fg,
  max_iter = 10,
  verbose = FALSE,
  store_progress = FALSE,
  invalidate_cache = FALSE,
  max_fn = Inf,
  max_gr = Inf,
  max_fg = Inf,
  abs_tol = sqrt(.Machine$double.eps),
  rel_tol = abs_tol,
  grad_tol = NULL,
  ginf_tol = NULL,
  step_tol = .Machine$double.eps,
  check_conv_every = 1,
  log_every = check_conv_every,
  ret_opt = FALSE,
  scaling = NULL
) {
  mize_validate_count(max_iter, "max_iter")
  mize_validate_loop_cadence(
    check_conv_every,
    log_every,
    verbose,
    store_progress
  )

  # log_every must be an integer multiple of check_conv_every
  if (
    (verbose || store_progress) &&
      log_every %% check_conv_every != 0
  ) {
    log_every <- check_conv_every
  }

  if (!opt$is_initialized) {
    opt <- mize_init(
      opt,
      par,
      fg,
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
  }

  if (verbose && !is.null(scaling)) {
    message(scaling$units)
  }
  progress <- if (store_progress) make_progress() else NULL
  best <- NULL
  par0 <- NULL
  iter <- 0
  repeat {
    if (iter > 0) {
      if (invalidate_cache) {
        opt <- opt_clear_cache(opt)
      }
      par0 <- par
      step <- mize_step(opt, par, fg)
      par <- step$par
      opt <- step$opt
      if (is.null(opt$terminate)) {
        opt <- terminate_on_budget(opt)
      }
    }

    # Always finish the actual transition, including a partial check interval.
    # A failed gradient sub-step can still be followed by momentum.
    final <- iter == max_iter || opt$is_terminated
    due <- !is.null(check_conv_every) &&
      (final || iter %% check_conv_every == 0)
    no_step <- identical(
      opt$last_step$ls_outcome,
      "no_step"
    )
    info <- NULL
    if (due || final || no_step) {
      info <- mize_step_summary(
        opt,
        par,
        fg,
        par0,
        calc_fn = if (final) TRUE else NULL,
        calc_gr = if (
          final &&
            identical(best$criterion, "gr") &&
            !has_gr_curr(opt, opt$iter + 1)
        ) {
          TRUE
        } else {
          NULL
        }
      )
      opt <- info$opt
      if (
        is.null(opt$terminate) ||
          opt$terminate$what %in% c("max_fn", "max_gr", "max_fg")
      ) {
        opt <- classify_transition(
          info,
          check_tolerances = due && iter > 0,
          check_gradient = due || final
        )
      }
      if (!final && opt$is_terminated && is.null(info$f)) {
        # A gradient or step tolerance can end a run that never needed f.
        # Observe the terminal point before logging or selecting a winner.
        info <- mize_step_summary(opt, par, fg, par0, calc_fn = TRUE)
        opt <- info$opt
        if (isTRUE(opt$converged) && !is.null(info$f) && !is.finite(info$f)) {
          opt <- set_mize_termination(opt, list(what = "fn_inf", val = info$f))
        }
      }
      if (iter == 0) info$step <- 0
    }

    best <- update_best(best, opt, par, iter, info, final)
    # A gradient requested solely for ranking must not add unrequested norms.
    if (final) {
      if (is.null(opt$convergence$grad_tol)) {
        info$g2n <- NULL
      }
      if (is.null(opt$convergence$ginf_tol)) info$ginfn <- NULL
    }
    final <- iter == max_iter || opt$is_terminated
    if ((verbose || store_progress) && (final || iter %% log_every == 0)) {
      shown <- info
      if (!is.null(scaling) && !is.null(shown$f)) {
        shown$f <- shown$f * scaling$fnscale
      }
      if (store_progress) {
        progress$add(shown)
      }
      if (verbose) {
        opt_report(shown, print_time = TRUE, reason = opt$terminate$what)
      }
    }
    if (final) {
      break
    }
    iter <- iter + 1
  }

  if (is.null(opt$terminate)) {
    opt <- set_mize_termination(
      opt,
      list(what = "max_iter", val = opt$convergence$max_iter)
    )
  }

  # Keep the stopping reason tied to the final transition.
  info$last_par <- par
  info$last_f <- info$f
  info$best_iter <- iter
  info$best_criterion <- if (is.null(best)) NA_character_ else best$criterion
  info$message <- opt$message
  if (!is.null(best) && best$iter != iter) {
    par <- best$par
    info$best_iter <- best$iter
    if (is.null(info$last_f)) {
      info$last_f <- NA_real_
    }
    opt <- opt_clear_cache(opt)
    if (!is.null(best$f)) {
      opt <- set_fn_curr(opt, best$f, opt$iter + 1)
    }
    if (!is.null(best$g)) {
      opt <- set_gr_curr(opt, best$g, opt$iter + 1)
    }
    # A remaining budget may allow a missing return value to be filled in.
    # Never reclassify the transition using observations at a restored point.
    result <- mize_step_summary(opt, par, fg, calc_fn = TRUE)
    opt$counts <- result$opt$counts
    opt$cache <- result$opt$cache
    for (field in c("f", "g2n", "ginfn", "nf", "ng")) {
      info[[field]] <- result[[field]]
    }
    note <- paste0(
      "Stopped at iteration ",
      iter,
      " and returned iteration ",
      best$iter,
      "."
    )
    info$message <- paste(info$message, note)
    if (verbose) message(note)
  }
  info$par <- info$best_par <- par
  info$best_f <- info$f
  info$terminate <- opt$terminate
  info$converged <- opt$converged
  info$status <- opt$status
  if (store_progress) {
    info$progress <- progress$finish()
  }
  info$opt <- if (ret_opt) opt else NULL
  info
}

# Compare like with like. Retain only the winner and its known observations.
update_best <- function(best, opt, par, iter, info, final) {
  f <- if (has_fn_curr(opt, opt$iter + 1)) opt$cache$fn_curr
  g <- if (has_gr_curr(opt, opt$iter + 1)) opt$cache$gr_curr
  if (final && !is.null(best) && is.null(f)) {
    f <- info$f
  }
  if ((!is.null(f) && !is.finite(f)) || any(!is.finite(g))) {
    return(best)
  }
  # A search or restart check can complete the starting observation.
  # Switch before comparing the first pair, never partway through a history.
  if (
    iter == 1 &&
      identical(best$criterion, "gr") &&
      !is.null(f) &&
      isTRUE(is.finite(opt$cache$fn_start))
  ) {
    best$criterion <- "fn"
    best$value <- best$f <- opt$cache$fn_start
  }

  criterion <- best$criterion
  # When only a gradient target was requested, keep the point that met it.
  # An earlier point with lower loss or a smaller infinity norm may fail it.
  conv <- opt$convergence
  if (
    isTRUE(opt$converged) &&
      opt$terminate$what %in% c("grad_tol", "ginf_tol") &&
      is.null(conv$abs_tol) &&
      is.null(conv$rel_tol) &&
      is.null(conv$step_tol)
  ) {
    best <- NULL
    criterion <- "gr"
  }
  if (is.null(criterion)) {
    criterion <- if (!is.null(f)) "fn" else "gr"
  }
  value <- if (criterion == "fn") {
    f
  } else if (!is.null(g)) {
    norm_inf(g)
  }
  if (final && criterion == "gr" && is.null(value)) {
    value <- info$ginfn
  }
  if (is.null(value) || (!is.null(best) && value > best$value)) {
    return(best)
  }
  list(
    par = par,
    f = f,
    g = g,
    iter = iter,
    criterion = criterion,
    value = value
  )
}

# Clears the cache. Results should be identical whether a cache is used or not.
opt_clear_cache <- function(opt) {
  for (name in names(opt$cache)) {
    iter_name <- paste0(name, "_iter")
    if (!is.null(opt$cache[[iter_name]])) {
      opt$cache[[iter_name]] <- "invalid"
    }
  }
  opt
}

# Prints information about the current optimization result
opt_report <- function(
  step_info,
  print_time = FALSE,
  reason = NULL
) {
  fmsg <- ""
  if (!is.null(step_info$f)) {
    fmsg <- paste0(fmsg, " f = ", formatC(step_info$f))
  }
  if (!is.null(step_info$g2n)) {
    fmsg <- paste0(fmsg, " g2 = ", formatC(step_info$g2n))
  }
  if (!is.null(step_info$ginfn)) {
    fmsg <- paste0(fmsg, " ginf = ", formatC(step_info$ginfn))
  }

  msg <- paste0(
    "iter ",
    step_info$iter,
    fmsg,
    " nf = ",
    step_info$nf,
    " ng = ",
    step_info$ng,
    " step = ",
    formatC(step_info$step)
  )

  if (!is.null(step_info$alpha)) {
    msg <- paste0(msg, " alpha = ", formatC(step_info$alpha))
  }

  if (print_time) {
    msg <- paste(format(Sys.time(), "%H:%M:%S"), msg, collapse = " ")
  }

  if (!is.null(reason)) {
    msg <- paste0(msg, " stop = ", reason, fallback_note(reason, step_info))
  }
  message(msg)
}

# Accumulate only summary fields. Closures own the buffers and update their
# bindings directly, avoiding copies when passing a growing buffer to a helper.
make_progress <- function() {
  rows <- vector("list", 128)
  iterations <- numeric(128)
  used <- 0L
  column_names <- character()
  categorical_names <- c("ls_reason", "ls_outcome", "direction_reason")
  possible_names <- c(
    "f",
    "g2n",
    "ginfn",
    "nf",
    "ng",
    "nh",
    "nhi",
    "nhvp",
    "step",
    "alpha",
    "mu",
    "alpha_init",
    "slope_init",
    "ls_nf",
    "ls_ng",
    categorical_names
  )
  list(
    add = function(step_info) {
      new_names <- Filter(
        function(name) !is.null(step_info[[name]]),
        possible_names
      )
      column_names <<- union(column_names, new_names)
      used <<- used + 1L
      if (used > length(rows)) {
        length(rows) <<- 2 * length(rows)
        length(iterations) <<- length(rows)
      }
      rows[[used]] <<- step_info[new_names]
      iterations[used] <<- step_info$iter
      invisible(NULL)
    },
    finish = function() {
      if (used == 0L) {
        return(data.frame())
      }
      used_rows <- rows[seq_len(used)]
      columns <- lapply(column_names, function(name) {
        missing <- if (name %in% categorical_names) NA_character_ else NA_real_
        unlist(
          lapply(used_rows, function(row) {
            value <- row[[name]]
            if (is.null(value)) missing else value
          }),
          use.names = FALSE
        )
      })
      names(columns) <- column_names
      as.data.frame(
        columns,
        row.names = as.character(iterations[seq_len(used)])
      )
    }
  )
}

# Constructor -------------------------------------------------------------

# The public factory assembles an ordered list of numerical stages.
# Execution and allowed state transitions live in life_cycle.R.
make_opt <- function(stages) {
  list(
    cache = list(),
    stages = stages,
    counts = make_counts(),
    eager_update = FALSE,
    is_terminated = FALSE,
    is_initialized = FALSE
  )
}

make_stage <- function(type, direction, step_size) {
  stages <- list()
  stages[[type]] <- list(
    type = type,
    direction = direction,
    step_size = step_size
  )
  stages
}

make_sub_stage <- function(sub_stage, type) {
  sub_stage$type <- type
  sub_stage
}

# Creates a gradient_descent stage
gradient_stage <- function(direction, step_size) {
  make_stage(
    type = "gradient_descent",
    direction,
    step_size
  )
}

# Creates a momentum stage
momentum_stage <- function(
  direction = momentum_direction(normalize = FALSE),
  step_size
) {
  make_stage(type = "momentum", direction, step_size)
}

# Creates a momentum "correction" stage. If linear weighting is asked for, then
# subtract a fraction of the gradient step from the result.
momentum_correction_stage <- function(
  direction = momentum_correction_direction(),
  step_size = momentum_correction_step()
) {
  make_stage(type = "momentum_correction", direction, step_size)
}

# Concatenation preserves duplicates so check_stages() can reject them.
make_stages <- function(...) {
  c(...)
}

# Add a stage to the end of an optimizer stage list
append_stage <- function(opt, stage) {
  opt$stages <- make_stages(opt$stages, stage)
  opt
}

# Initialize callback evaluation counts.
make_counts <- function() {
  list(
    fn = 0,
    gr = 0,
    hs = 0,
    hi = 0,
    hvp = 0
  )
}

# Function / Gradient ----------------------------------------------------------------

mize_validate_objective_result <- function(value, label) {
  if (!is.numeric(value) || !is.null(dim(value)) || length(value) != 1) {
    stop(
      label,
      " must return a numeric scalar with no dimensions",
      call. = FALSE
    )
  }
  value
}

mize_validate_gradient_result <- function(value, n, label) {
  if (!is.numeric(value) || !is.null(dim(value)) || length(value) != n) {
    stop(
      label,
      paste0(
        " must return a numeric vector with no dimensions and length equal ",
        "to length(par)"
      ),
      call. = FALSE
    )
  }
  value
}

mize_finite_vector_result <- function(value, n, label) {
  value <- mize_validate_gradient_result(value, n, label)
  if (any(!is.finite(value))) {
    stop(
      label,
      " must return a finite numeric vector with length matching par",
      call. = FALSE
    )
  }
  as.numeric(value)
}

mize_validate_combined_result <- function(value, n, label) {
  if (!is.list(value)) {
    stop(label, " must return a list", call. = FALSE)
  }
  for (component in c("fn", "gr")) {
    if (!(component %in% names(value))) {
      stop(
        label,
        " must return a list containing an exact `",
        component,
        "` component",
        call. = FALSE
      )
    }
  }

  mize_validate_objective_result(
    value[["fn", exact = TRUE]],
    paste0(label, "$fn")
  )
  mize_validate_gradient_result(
    value[["gr", exact = TRUE]],
    n,
    paste0(label, "$gr")
  )
  value
}

# Resolve only callbacks needed for this operation. Partial name matching
# could otherwise dispatch to unrelated metadata such as fg$history.
problem_callback <- function(fg, name) {
  callback <- fg[[name]]
  if (!is.function(callback)) {
    stop("fg$", name, " must be a function", call. = FALSE)
  }
  callback
}

evaluate_fn <- function(fg, par) {
  fn <- problem_callback(fg, "fn")
  mize_validate_objective_result(fn(par), "fg$fn(par)")
}

evaluate_gr <- function(fg, par) {
  gr <- problem_callback(fg, "gr")
  mize_validate_gradient_result(gr(par), length(par), "fg$gr(par)")
}

evaluate_fg <- function(fg, par) {
  joint <- problem_callback(fg, "fg")
  mize_validate_combined_result(joint(par), length(par), "fg$fg(par)")
}

calc_hs <- function(opt, par, fg, allow_vector) {
  hs <- problem_callback(fg, "hs")
  value <- validate_hessian(hs(par), length(par), allow_vector)
  opt$counts$hs <- opt$counts$hs + 1
  list(opt = opt, value = value)
}

calc_hi <- function(opt, par, fg) {
  hi <- problem_callback(fg, "hi")
  value <- validate_inverse_hessian(hi(par), length(par))
  opt$counts$hi <- opt$counts$hi + 1
  list(opt = opt, value = value)
}

# Try a joint observation without spending either charge if the pair
# does not fit. The caller can still request the function first.
observe_joint <- function(opt, par, fg) {
  if (is.null(fg[["fg"]]) || !is.null(callback_budget_termination(opt, "fn"))) {
    return(NULL)
  }
  opt$counts$fn <- opt$counts$fn + 1
  if (!is.null(callback_budget_termination(opt, "gr"))) {
    return(NULL)
  }
  opt$counts$gr <- opt$counts$gr + 1
  list(opt = opt, value = evaluate_fg(fg, par))
}

# A single observation outside a managed line evaluator. The caller knows
# which point (if any) can own the result. A blocked call has no value.
observe_point <- function(opt, par, fg, kind) {
  terminate <- callback_budget_termination(opt, kind)
  if (!is.null(terminate)) {
    return(list(opt = set_mize_termination(opt, terminate), value = NULL))
  }
  value <- switch(kind, fn = evaluate_fn(fg, par), gr = evaluate_gr(fg, par))
  opt$counts[[kind]] <- opt$counts[[kind]] + 1
  list(opt = opt, value = value)
}

# Store val as fn_new for the specified iteration
set_fn_new <- function(opt, val, iter, origin = NULL) {
  if (iter == 1) {
    # A restart checks the complete move against the cached starting point.
    # A search's own origin is safe only when it spans the whole move.
    if (is_single_stage(opt)) {
      opt$cache$fn_start <- origin
    } else if (has_fn_curr(opt, iter)) {
      opt$cache$fn_start <- opt$cache$fn_curr
    }
  }
  opt$cache$fn_new <- val
  opt$cache$fn_new_iter <- iter
  opt
}

# Store val as fn_curr for the specified iteration
set_fn_curr <- function(opt, val, iter) {
  opt$cache$fn_curr <- val
  opt$cache$fn_curr_iter <- iter
  opt
}

# Store val as gr_curr for the specified iteration
set_gr_curr <- function(opt, val, iter) {
  opt$cache$gr_curr <- val
  opt$cache$gr_curr_iter <- iter
  opt
}

# Predicates --------------------------------------------------------------

# Does the optimizer only have one stage (e.g. a gradient-only approach like
# BFGS)
is_single_stage <- function(opt) {
  length(opt$stages) == 1
}

# Is stage the first stage in the optimizers list of stages
is_first_stage <- function(opt, stage) {
  stage$type == opt$stages[[1]]$type
}

# Is stage the last stage in the optimizers list of stages
is_last_stage <- function(opt, stage) {
  stage$type == opt$stages[[length(opt$stages)]]$type
}

# Is the first stage of optimization gradient descent
# (i.e. not nesterov momentum)
grad_is_first_stage <- function(opt) {
  identical(opt$stages[[1]]$type, "gradient_descent")
}

# Has fn_new already been calculated for the specified iteration
has_fn_new <- function(opt, iter) {
  fn_new <- opt$cache[["fn_new"]]
  fn_new_iter <- opt$cache[["fn_new_iter"]]
  (!is.null(fn_new) &&
    !is.null(fn_new_iter) &&
    fn_new_iter == iter)
}

# Has fn_curr already been calculated for the specified iteration
has_fn_curr <- function(opt, iter) {
  fn_curr <- opt$cache[["fn_curr"]]
  fn_curr_iter <- opt$cache[["fn_curr_iter"]]
  (!is.null(fn_curr) &&
    !is.null(fn_curr_iter) &&
    fn_curr_iter == iter)
}

# Has gr_curr already been calculated for the specified iteration
has_gr_curr <- function(opt, iter) {
  gr_curr <- opt$cache[["gr_curr"]]
  gr_curr_iter <- opt$cache[["gr_curr_iter"]]
  (!is.null(gr_curr) &&
    !is.null(gr_curr_iter) &&
    gr_curr_iter == iter)
}

# Return cached current values only when they belong to the expected iteration.
get_fn_curr <- function(opt, iter) {
  if (!has_fn_curr(opt, iter)) {
    stop("No current function value cached for iteration ", iter, call. = FALSE)
  }
  opt$cache$fn_curr
}

get_gr_curr <- function(opt, iter) {
  if (!has_gr_curr(opt, iter)) {
    stop("No current gradient cached for iteration ", iter, call. = FALSE)
  }
  opt$cache$gr_curr
}
