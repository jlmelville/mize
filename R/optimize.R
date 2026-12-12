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
  ret_opt = FALSE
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
      opt$stages[["gradient_descent"]]$step_size$ls_outcome,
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
    if (final && identical(best$criterion, "gr")) {
      if (is.null(opt$convergence$grad_tol)) {
        info$g2n <- NULL
      }
      if (is.null(opt$convergence$ginf_tol)) info$ginfn <- NULL
    }
    final <- iter == max_iter || opt$is_terminated
    if ((verbose || store_progress) && (final || iter %% log_every == 0)) {
      if (store_progress) {
        progress$add(info)
      }
      if (verbose) opt_report(info, print_time = TRUE)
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

  # Only point-specific diagnostics change when returning an earlier iterate.
  info$last_par <- par
  info$last_f <- info$f
  info$best_iter <- iter
  info$best_criterion <- if (is.null(best)) NA_character_ else best$criterion
  if (!is.null(best) && best$iter != iter) {
    if (verbose) {
      message("Returning best result found")
    }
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
  }
  info$par <- info$best_par <- par
  info$best_f <- info$f
  info$terminate <- opt$terminate
  info$converged <- opt$converged
  info$status <- opt$status
  info$message <- opt$message
  if (store_progress) {
    info$progress <- progress$finish()
  }
  info$opt <- if (ret_opt) opt else NULL
  info
}

# Compare like with like. The first available criterion fixes the ranking
# for the run. Retain only the winning point and its known observations.
update_best <- function(best, opt, par, iter, info, final) {
  f <- if (has_fn_curr(opt, opt$iter + 1)) opt$cache$fn_curr
  g <- if (has_gr_curr(opt, opt$iter + 1)) opt$cache$gr_curr
  if (final && !is.null(best) && is.null(f)) {
    f <- info$f
  }
  if ((!is.null(f) && !is.finite(f)) || any(!is.finite(g))) {
    return(best)
  }
  criterion <- best$criterion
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
  print_par = FALSE,
  par = NULL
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

  if (print_par) {
    msg <- paste0(msg, " par = ", vec_formatC(par))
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

# Creates an optimizer
make_opt <- function(stages, verbose = FALSE) {
  opt <- list(
    init = function(opt, par, fg, iter) {
      opt <- default_handler("opt", "init", opt, par, fg, iter)
      for (i in 1:length(opt$stages)) {
        opt$stage_i <- i
        opt <- life_cycle_hook(opt$stages[[i]]$type, "init", opt, par, fg, iter)
      }
      opt
    },
    cache = list(),
    stages = stages,
    counts = make_counts(),
    hooks = list(),
    handlers = list(),
    eager_update = FALSE,
    is_terminated = FALSE,
    is_initialized = FALSE,
    verbose = verbose
  )

  if (!is.null(opt$init)) {
    attr(opt$init, "event") <- "init opt"
    attr(opt$init, "name") <- "handler"
  }
  opt
}

# Creates a stage of the optimizer: a gradient_descent or momentum stage
# normally
make_stage <- function(type, direction, step_size, depends = NULL) {
  stage <- list(
    type = type,
    direction = direction,
    step_size = step_size,
    init = function(opt, stage, par, fg, iter) {
      for (sub_stage_name in c("direction", "step_size")) {
        phase <- paste0(stage$type, " ", sub_stage_name)
        opt <- life_cycle_hook(phase, "init", opt, par, fg, iter)
      }

      list(opt = opt)
    },
    calculate = function(opt, stage, par, fg, iter) {
      for (sub_stage_name in c("direction", "step_size")) {
        phase <- paste0(stage$type, " ", sub_stage_name)
        opt <- life_cycle_hook(phase, "during", opt, par, fg, iter)
      }

      list(opt = opt)
    },
    after_stage = function(opt, stage, par, fg, iter) {
      for (sub_stage_name in c("direction", "step_size")) {
        phase <- paste0(stage$type, " ", sub_stage_name)
        opt <- life_cycle_hook(phase, "after", opt, par, fg, iter)
        stage <- opt$stages[[stage$type]]
      }
      stage$result <- stage$direction$value * stage$step_size$value
      list(stage = stage)
    },
    counts = make_counts()
  )

  if (!is.null(depends)) {
    stage$depends <- depends
  }

  if (!is.null(stage$init)) {
    attr(stage$init, "event") <- paste0("init ", type)
    attr(stage$init, "name") <- "handler"
  }
  if (!is.null(stage$calculate)) {
    attr(stage$calculate, "event") <- paste0("during ", type)
    attr(stage$calculate, "name") <- "handler"
  }
  if (!is.null(stage$after_stage)) {
    attr(stage$after_stage, "event") <- paste0("after ", type)
    attr(stage$after_stage, "name") <- "handler"
  }
  if (!is.null(stage$after_step)) {
    attr(stage$after_step, "event") <- "after step"
    attr(stage$after_step, "name") <- paste0(type, " after step")
  }

  res <- list()
  res[[type]] <- stage
  res
}

# Creates a sub stage: a direction or a step size
make_sub_stage <- function(sub_stage, type) {
  sub_stage$type <- type
  if (!is.null(sub_stage$init)) {
    attr(sub_stage$init, "event") <- paste0("init ", sub_stage$type)
    attr(sub_stage$init, "name") <- "handler"
  }
  if (!is.null(sub_stage$calculate)) {
    attr(sub_stage$calculate, "event") <- paste0("during ", sub_stage$type)
    attr(sub_stage$calculate, "name") <- "handler"
  }
  if (!is.null(sub_stage$after_step)) {
    attr(sub_stage$after_step, "event") <- "after step"
    attr(sub_stage$after_step, "name") <- paste0(sub_stage$type, " after step")
  }
  sub_stage
}

# Creates a gradient_descent stage
gradient_stage <- function(direction, step_size) {
  make_stage(
    type = "gradient_descent",
    direction,
    step_size,
    depends = c("gradient")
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
# mu * the gradient direction is substracted from the result.
momentum_correction_stage <- function(
  direction = momentum_correction_direction(),
  step_size = momentum_correction_step()
) {
  make_stage(type = "momentum_correction", direction, step_size)
}

# Creates stages from a passed list. Should contain lists created from calling
# a specific stage function like momentum_stage or gradient_stage
make_stages <- function(...) {
  stages <- list()
  varargs <- list(...)
  for (arg in varargs) {
    for (i in names(arg)) {
      stages[[i]] <- arg[[i]]
    }
  }
  stages
}

# Add a stage to the end of an optimizer stage list
append_stage <- function(opt, stage) {
  opt$stages <- c(opt$stages, stage)
  opt
}

# Initialize callback evaluation counts.
make_counts <- function() {
  list(
    fn = 0,
    gr = 0,
    hs = 0,
    hi = 0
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

calc_hs <- function(opt, par, hs, allow_vector) {
  value <- validate_hessian(hs(par), length(par), allow_vector)
  opt$counts$hs <- opt$counts$hs + 1
  list(opt = opt, value = value)
}

calc_hi <- function(opt, par, hi) {
  value <- validate_inverse_hessian(hi(par), length(par))
  opt$counts$hi <- opt$counts$hi + 1
  list(opt = opt, value = value)
}

# Uncached function evaluation for arbitrary values of par
calc_fn <- function(opt, par, fn) {
  terminate <- callback_budget_termination(opt, "fn")
  if (!is.null(terminate)) {
    opt <- set_mize_termination(opt, terminate)
    return(opt)
  }
  opt$fn <- mize_validate_objective_result(fn(par), "fg$fn(par)")
  opt$counts$fn <- opt$counts$fn + 1
  opt
}

# Cached function evaluation for par value after finding a step size
# (possibly re-usable)
calc_fn_new <- function(opt, par, fn, iter) {
  if (is.null(opt$cache$fn_new_iter) || opt$cache$fn_new_iter != iter) {
    terminate <- callback_budget_termination(opt, "fn")
    if (!is.null(terminate)) {
      opt <- set_mize_termination(opt, terminate)
      return(opt)
    }
    value <- mize_validate_objective_result(fn(par), "fg$fn(par)")
    opt <- set_fn_new(opt, value, iter)
    opt$counts$fn <- opt$counts$fn + 1
  }
  opt
}

# Store val as fn_new for the specified iteration
set_fn_new <- function(opt, val, iter) {
  opt$cache$fn_new <- val
  opt$cache$fn_new_iter <- iter
  opt
}

# Cached function evaluation for par at starting point
# (possibly re-usable)
calc_fn_curr <- function(opt, par, fn, iter) {
  if (is.null(opt$cache$fn_curr_iter) || opt$cache$fn_curr_iter != iter) {
    terminate <- callback_budget_termination(opt, "fn")
    if (!is.null(terminate)) {
      opt <- set_mize_termination(opt, terminate)
      return(opt)
    }
    value <- mize_validate_objective_result(fn(par), "fg$fn(par)")
    opt <- set_fn_curr(opt, value, iter)
    opt$counts$fn <- opt$counts$fn + 1
  }
  opt
}

# Store val as fn_curr for the specified iteration
set_fn_curr <- function(opt, val, iter) {
  opt$cache$fn_curr <- val
  opt$cache$fn_curr_iter <- iter
  opt
}

# Cached gradient evaluation for par value at start of iteration
# (possibly re-usable)
calc_gr_curr <- function(opt, par, gr, iter) {
  if (is.null(opt$cache$gr_curr_iter) || opt$cache$gr_curr_iter != iter) {
    terminate <- callback_budget_termination(opt, "gr")
    if (!is.null(terminate)) {
      opt <- set_mize_termination(opt, terminate)
      return(opt)
    }
    value <- mize_validate_gradient_result(
      gr(par),
      length(par),
      "fg$gr(par)"
    )
    opt <- set_gr_curr(opt, value, iter)
    opt$counts$gr <- opt$counts$gr + 1
  }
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
  is_first_stage(opt, opt$stages[["gradient_descent"]])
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
