# Optimizer state machine --------------------------------------------------
#
# Persistent state is derived from is_initialized and is_terminated.
#   mize_init()         any -> ready or terminated (lifetime budget)
#   mize_step()       ready -> ready or terminated
#                terminated -> terminated (no callbacks)
#   summary / check   ready -> ready or terminated
#
# Each attempted step also has a local state. These are the only edges.
#   propose_step()     ready -> proposed | stopped
#   decide_step()   proposed -> accepted | restarted | stopped
#   finish_step()   accepted -> ready at candidate
#                  restarted -> ready at start, momentum reset
#                    stopped -> terminated at start, no recurrence work
#
# See tests/testthat/test_lifecycle.R for a direction with its own modes.
# A method can change its private state without adding edges to this graph.

check_optimizer_state <- function(opt, par, caller) {
  if (!is.list(opt) || !isTRUE(opt$is_initialized)) {
    stop(
      caller,
      "() requires an initialized optimizer. Call mize_init() first.",
      call. = FALSE
    )
  }
  if (!identical(opt$is_terminated, !is.null(opt$terminate))) {
    stop(
      caller,
      "() found inconsistent optimizer termination state",
      call. = FALSE
    )
  }
  if (is.null(opt$n_par)) {
    stop("Incompatible optimizer. Recreate it with make_mize().", call. = FALSE)
  }
  if (
    !is.numeric(par) || !is.null(dim(par)) || !identical(length(par), opt$n_par)
  ) {
    stop(
      caller,
      "() requires a numeric par vector of length ",
      opt$n_par,
      ". Call mize_init() to change dimensions.",
      call. = FALSE
    )
  }
}

# Check the edge at the consumer so a skipped decision fails at finish,
# even if the proposal happened to have a plausible numerical value.
check_step_state <- function(step, allowed, caller) {
  state <- step[["state"]]
  if (
    !is.character(state) ||
      length(state) != 1L ||
      !(state %in% allowed) ||
      !identical(state == "stopped", step$opt$is_terminated)
  ) {
    stop(
      caller,
      "() expected ",
      paste(allowed, collapse = " or "),
      ", got ",
      if (is.null(state)) "no step state" else state,
      if (isTRUE(step$opt$is_terminated)) " (terminated)",
      call. = FALSE
    )
  }
}

# Validate the entire composition before a PHESS, BFGS or SR1 initializer
# can spend an evaluation. Classical momentum can precede the gradient.
check_stages <- function(opt) {
  stages <- opt$stages
  stage_names <- names(stages)
  if (
    !is.list(stages) ||
      !length(stages) ||
      is.null(stage_names) ||
      any(!nzchar(stage_names)) ||
      anyDuplicated(stage_names)
  ) {
    stop("Expected uniquely named optimizer stages", call. = FALSE)
  }
  seen <- character()
  for (name in stage_names) {
    if (
      name == "momentum_correction" &&
        !all(c("gradient_descent", "momentum") %in% seen)
    ) {
      stop(
        "momentum_correction requires earlier gradient_descent and momentum stages",
        call. = FALSE
      )
    }
    seen <- c(seen, name)
    stage <- stages[[name]]
    if (!is.list(stage) || !identical(stage$type, name)) {
      stop("Invalid optimizer stage type for ", name, call. = FALSE)
    }
    for (part in c("direction", "step_size")) {
      component <- stage[[part]]
      if (!valid_component(component, part)) {
        component_error(name, part, "requires calculate()")
      }
      if (!is.null(component$uses_history)) {
        mize_validate_flag(
          component$uses_history,
          paste(name, part, "uses_history")
        )
      }
      if (!is.null(component$depends) || !is.null(component$after_step)) {
        component_error(
          name,
          part,
          "uses obsolete hooks. Recreate the optimizer with make_mize()."
        )
      }
      for (op in c("init", "finish")) {
        if (!is.null(component[[op]]) && !is.function(component[[op]])) {
          component_error(name, part, "requires a function for ", op)
        }
      }
    }
  }
}

valid_component <- function(component, part) {
  is.list(component) &&
    identical(component[["type"]], part) &&
    is.function(component[["calculate"]])
}

component_error <- function(name, part, ...) {
  stop(name, " ", part, " ", ..., call. = FALSE)
}

initialize_stages <- function(opt, par, fg) {
  opt$uses_history <- FALSE
  for (stage in opt$stages) {
    if (
      isTRUE(stage$direction$uses_history) ||
        isTRUE(stage$step_size$uses_history)
    ) {
      opt$uses_history <- TRUE
    }
    opt$stages[[stage$type]]$result <- NULL
    opt <- initialize_stage(opt, stage$type, par, fg)
  }
  opt
}

initialize_stage <- function(opt, name, par, fg) {
  if (name == "momentum") {
    opt$cache$update_old <- numeric(length(par))
  }
  for (part in c("direction", "step_size")) {
    stage <- opt$stages[[name]]
    component <- stage[[part]]
    if (!is.null(component[["init"]])) {
      result <- component$init(opt, stage, component, par, fg, opt$iter)
      opt <- store_component(opt, name, part, result)
    }
  }
  opt
}

# init() and calculate() return list(opt = opt, sub_stage = sub_stage).
# The first carries evaluation work. Only the second can modify a component.
# This prevents a stale copy of the enclosing stage from overwriting history.
store_component <- function(opt, name, part, result) {
  if (
    !is.list(result) ||
      length(result) != 2L ||
      !is.list(result[["opt"]]) ||
      !valid_component(result[["sub_stage"]], part)
  ) {
    component_error(
      name,
      part,
      "must return list(opt = opt, sub_stage = sub_stage)"
    )
  }
  if (!identical(result$opt$is_terminated, !is.null(result$opt$terminate))) {
    component_error(
      name,
      part,
      "returned inconsistent termination state. Use set_mize_termination()."
    )
  }
  if (
    !identical(result$opt$stages, opt$stages) ||
      !identical(result$opt$iter, opt$iter)
  ) {
    component_error(
      name,
      part,
      "cannot replace optimizer stages or change the iteration"
    )
  }
  opt <- result$opt
  opt$stages[[name]][[part]] <- result$sub_stage
  opt
}

# A direction must span the parameters. A step size may also be scalar.
# Numerical failures follow the ordinary termination path, including rollback.
calculate_component <- function(opt, name, part, par, fg) {
  stage <- opt$stages[[name]]
  component <- stage[[part]]
  result <- component$calculate(opt, stage, component, par, fg, opt$iter)
  opt <- store_component(opt, name, part, result)
  if (opt$is_terminated) {
    return(opt)
  }

  value <- result$sub_stage[["value"]]
  scalar <- part == "step_size" && length(value) == 1
  if (
    !is.numeric(value) ||
      !is.null(dim(value)) ||
      (!scalar && length(value) != length(par))
  ) {
    component_error(
      name,
      part,
      "must produce ",
      if (part == "step_size") "a scalar or ",
      "a numeric vector of length ",
      length(par),
      ", got length ",
      length(value)
    )
  }
  opt
}

# A component's value can already be the next proposal after finish().
# Save only facts from calculations that ran in this attempt.
step_diagnostics <- function(size) {
  list(
    alpha = if (is.null(size$value)) 0 else norm2(size$value),
    alpha_init = size$alpha_init,
    slope_init = size$slope_init,
    ls_reason = size$ls_reason,
    ls_outcome = size$ls_outcome,
    ls_nf = size$ls_nf,
    ls_ng = size$ls_ng
  )
}

# A stage proposes one contribution. Only eager compositions pass an
# intermediate point to the next stage (e.g. a momentum-first search).
propose_stage <- function(opt, name, par, fg, direction = NULL) {
  if (name == "gradient_descent") {
    opt <- prepare_gradient(opt, par, fg)
    if (
      !opt$is_terminated &&
        is.null(direction) &&
        is.finite(opt$convergence$max_fg)
    ) {
      opt <- check_search_start(opt, par, fg)
    }
  }
  if (opt$is_terminated) {
    return(list(opt = opt, par = par))
  }
  if (is.null(direction)) {
    opt <- calculate_component(opt, name, "direction", par, fg)
  } else {
    slope <- dot(get_gr_curr(opt, opt$iter), direction)
    if (!is.finite(slope) || slope >= 0) {
      opt <- set_mize_termination(
        opt,
        list(what = "invalid_direction", val = slope)
      )
    } else {
      opt$stages[[name]]$direction$value <- direction
    }
  }
  if (!opt$is_terminated) {
    opt <- calculate_component(opt, name, "step_size", par, fg)
    stage <- opt$stages[[name]]
    if (name == "gradient_descent") {
      opt$last_step <- c(step_diagnostics(stage$step_size), opt$last_step)
      opt$last_step$direction_reason <- stage$direction$direction_reason
    } else if (name == "momentum") {
      opt$last_step$mu <- stage$step_size$value
    }
  }
  if (!opt$is_terminated) {
    delta <- stage$direction$value * stage$step_size$value
    opt$stages[[name]]$result <- delta
    if (opt$eager_update) {
      par <- par + delta
      opt <- terminate_on_nonfinite_parameters(opt, par)
    }
  }
  list(opt = opt, par = par)
}

# The standard proposal combines direction and step size, then any momentum
# and correction stages. Keep the sum distinct from the gradient sub-step.
propose_step <- function(opt, par, fg, direction = NULL) {
  opt$iter <- opt$iter + 1
  opt$last_step <- list()
  par0 <- par
  update <- NULL
  if (identical(opt$restart_rule, "fn") && !has_fn_curr(opt, opt$iter)) {
    base <- observe_point(opt, par, fg, "fn")
    opt <- base$opt
    if (!is.null(base$value)) opt <- set_fn_curr(opt, base$value, opt$iter)
  }

  for (name in names(opt$stages)) {
    if (opt$is_terminated) {
      break
    }
    result <- propose_stage(opt, name, par, fg, direction)
    opt <- result$opt
    if (opt$is_terminated) {
      break
    }
    par <- result$par
    delta <- opt$stages[[name]]$result
    update <- if (is.null(update)) delta else update + delta
  }

  if (!opt$is_terminated) {
    # Preserve the legacy veto indicator. Only step$state governs completion.
    opt$ok <- TRUE
    if (!opt$eager_update) {
      par <- par + update
      opt <- terminate_on_nonfinite_parameters(opt, par)
    }
  }
  list(
    state = if (opt$is_terminated) "stopped" else "proposed",
    opt = opt,
    par0 = par0,
    par = par,
    update = update
  )
}

# Validate the complete proposal. A restart rolls back the point and resets
# momentum. Running out of budget stops the run before any recurrence work.
decide_step <- function(step, fg) {
  check_step_state(step, "proposed", "decide_step")
  opt <- step$opt
  iter <- opt$iter
  rule <- opt$restart_rule
  # Keep observing the candidate during the wait to seed the next iteration.
  if (identical(rule, "fn") && !has_fn_new(opt, iter)) {
    candidate <- observe_point(opt, step$par, fg, "fn")
    opt <- candidate$opt
    if (!is.null(candidate$value)) opt <- set_fn_new(opt, candidate$value, iter)
  }
  if (opt$is_terminated) {
    step$state <- "stopped"
  } else {
    accepted <- is.null(rule) ||
      !can_restart(opt, iter) ||
      passes_restart_check(opt, step$update)
    step$state <- if (accepted) "accepted" else "restarted"
    opt$ok <- accepted
  }
  step$opt <- opt
  step
}

# finish() sees the decision on the whole update. It returns only its own
# component and cannot spend budget. Commit accepted-only history here.
finish_components <- function(step) {
  opt <- step$opt
  for (stage in opt$stages) {
    for (part in c("direction", "step_size")) {
      component <- stage[[part]]
      if (is.null(component[["finish"]])) {
        next
      }
      completed <- component$finish(component, step, stage)
      if (!valid_component(completed, part)) {
        component_error(stage$type, part, "finish() must return its component")
      }
      opt$stages[[stage$type]][[part]] <- completed
    }
  }
  opt
}

finish_step <- function(step, fg) {
  opt <- step$opt
  iter <- opt$iter
  check_step_state(step, c("accepted", "restarted", "stopped"), "finish_step")
  if (step$state != "accepted") {
    step$par <- step$par0
  }

  starting_gradient <- if (grad_is_first_stage(opt) && has_gr_curr(opt, iter)) {
    opt$cache$gr_curr
  }
  if (step$state != "stopped") {
    opt <- finish_components(step)
    if (opt$uses_history) {
      opt$cache$gr_old <- get_gr_curr(opt, iter)
    }

    if (step$state == "restarted") {
      opt <- initialize_stage(opt, "momentum", step$par, fg)
      opt$last_step$mu <- opt$stages$momentum$step_size$value
      opt$restart_at <- iter
      if (grad_is_first_stage(opt) && has_fn_curr(opt, iter)) {
        opt <- set_fn_curr(opt, opt$cache$fn_curr, iter + 1)
      }
    } else {
      if (opt$uses_history || !is.null(opt$stages$momentum)) {
        opt$cache$update_old <- step$update
      }
      if (has_fn_new(opt, iter)) {
        opt <- set_fn_curr(opt, opt$cache$fn_new, iter + 1)
      }
      # A line-search gradient describes the entire candidate only when
      # no momentum or correction stage can move it again.
      search <- opt$stages$gradient_descent$step_size
      if (is_single_stage(opt) && !is.null(search[["gradient"]])) {
        opt <- set_gr_curr(opt, search$gradient, iter + 1)
      }
    }
  }

  budget_stop <- opt$is_terminated &&
    opt$terminate$what %in% c("max_fn", "max_gr", "max_fg")
  if (
    (!opt$is_terminated || budget_stop) &&
      identical(step$par, step$par0) &&
      !is.null(starting_gradient) &&
      !has_gr_curr(opt, iter + 1)
  ) {
    opt <- set_gr_curr(opt, starting_gradient, iter + 1)
  }
  if (budget_stop && has_fn_curr(opt, iter) && !has_fn_curr(opt, iter + 1)) {
    opt <- set_fn_curr(opt, opt$cache$fn_curr, iter + 1)
  }
  opt$last_step$state <- step$state
  # A zero gradient sub-step can coexist with nonzero momentum.
  if (identical(opt$last_step$ls_outcome, "no_step")) {
    opt$last_step$displacement <- norm2(step$par - step$par0)
  }

  step_result(opt, step$par, observations = TRUE)
}

step_result <- function(opt, par, observations = FALSE) {
  res <- list(
    opt = opt,
    par = par,
    nf = opt$counts$fn,
    ng = opt$counts$gr,
    nh = opt$counts$hs,
    nhi = opt$counts$hi,
    nhvp = opt$counts$hvp
  )
  if (observations && has_fn_curr(opt, opt$iter + 1)) {
    res$f <- opt$cache$fn_curr
  }
  if (observations && has_gr_curr(opt, opt$iter + 1)) {
    res$g <- opt$cache$gr_curr
  }
  res
}
