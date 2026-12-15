# Functions for line searches

# p62 of Nocedal & Wright defines a "loose" line search as c1 = 1.e-4, c2 = 0.9
# But note that CG and SD methods are not considered suitable for loose line
# search because of the search directions are not well-scaled. c2 = 0.1 is
# suggested for CG on p34. With the Strong Wolfe conditions, reducing c2 makes
# the line search stricter (i.e. forces it closer to a minimum).

# More-Thuente ------------------------------------------------------------
more_thuente_ls <- function(
  c1 = c2 / 2,
  c2 = 0.1,
  max_alpha = Inf,
  max_alpha_mult = Inf,
  initializer = "s",
  initial_step_length = 1,
  try_newton_step = FALSE,
  max_fn = Inf,
  max_gr = Inf,
  max_fg = Inf,
  approx_armijo = FALSE,
  strong_curvature = TRUE,
  safeguard_cubic = FALSE
) {
  line_search(
    make_wolfe_line_search(
      core = more_thuente_core,
      armijo_constant = c1,
      curvature_constant = c2,
      strong_curvature = strong_curvature,
      approximate_armijo = approx_armijo,
      method_policy = make_more_thuente_policy(
        alpha_max = max_alpha,
        safeguard_cubic = safeguard_cubic
      )
    ),
    name = "more-thuente",
    max_alpha_mult = max_alpha_mult,
    initializer = initializer,
    initial_step_length = initial_step_length,
    local_function_evaluation_limit = max_fn,
    local_gradient_evaluation_limit = max_gr,
    local_combined_evaluation_limit = max_fg,
    try_newton_step = try_newton_step
  )
}


# Rasmussen ---------------------------------------------------------------

rasmussen_ls <- function(
  c1 = c2 / 2,
  c2 = 0.1,
  interior_fraction = 0.1,
  expansion_factor = 3,
  max_alpha_mult = Inf,
  initializer = "s",
  initial_step_length = 1,
  try_newton_step = FALSE,
  eps = .Machine$double.eps,
  max_fn = Inf,
  max_gr = Inf,
  max_fg = Inf,
  strong_curvature = TRUE,
  approx_armijo = FALSE
) {
  line_search(
    make_rasmussen_wolfe_search(
      armijo_constant = c1,
      curvature_constant = c2,
      strong_curvature = strong_curvature,
      approximate_armijo = approx_armijo,
      interior_fraction = interior_fraction,
      expansion_factor = expansion_factor
    ),
    name = "rasmussen",
    max_alpha_mult = max_alpha_mult,
    initializer = initializer,
    initial_step_length = initial_step_length,
    local_function_evaluation_limit = max_fn,
    local_gradient_evaluation_limit = max_gr,
    local_combined_evaluation_limit = max_fg,
    try_newton_step = try_newton_step,
    eps = eps
  )
}


# Schmidt (minfunc) -------------------------------------------------------

schmidt_ls <- function(
  c1 = c2 / 2,
  c2 = 0.1,
  max_alpha_mult = Inf,
  initializer = "s",
  initial_step_length = "schmidt",
  try_newton_step = FALSE,
  eps = .Machine$double.eps,
  max_fn = Inf,
  max_gr = Inf,
  max_fg = Inf,
  strong_curvature = TRUE,
  approx_armijo = FALSE
) {
  line_search(
    make_schmidt_wolfe_search(
      armijo_constant = c1,
      curvature_constant = c2,
      strong_curvature = strong_curvature,
      approximate_armijo = approx_armijo
    ),
    name = "schmidt",
    max_alpha_mult = max_alpha_mult,
    initializer = initializer,
    initial_step_length = initial_step_length,
    local_function_evaluation_limit = max_fn,
    local_gradient_evaluation_limit = max_gr,
    local_combined_evaluation_limit = max_fg,
    try_newton_step = try_newton_step,
    eps = eps
  )
}


schmidt_armijo_ls <- function(
  c1 = 0.005,
  max_alpha_mult = Inf,
  initializer = "s",
  initial_step_length = "schmidt",
  try_newton_step = FALSE,
  step_down = NULL,
  eps = .Machine$double.eps,
  max_fn = Inf,
  max_gr = Inf,
  max_fg = Inf,
  window = 1
) {
  line_search(
    make_schmidt_armijo_search(
      armijo_constant = c1,
      step_down = step_down
    ),
    name = "schmidt_armijo",
    trial_needs_gradient = is.null(step_down),
    window = window,
    max_alpha_mult = max_alpha_mult,
    initializer = initializer,
    initial_step_length = initial_step_length,
    local_function_evaluation_limit = max_fn,
    local_gradient_evaluation_limit = max_gr,
    local_combined_evaluation_limit = max_fg,
    try_newton_step = try_newton_step,
    eps = eps
  )
}


# Hager-Zhang -------------------------------------------------------------

hager_zhang_ls <- function(
  c1 = c2 / 2,
  c2 = 0.1,
  max_alpha_mult = Inf,
  initializer = "hz",
  initial_step_length = "hz",
  try_newton_step = FALSE,
  eps = .Machine$double.eps,
  max_fn = Inf,
  max_gr = Inf,
  max_fg = Inf,
  strong_curvature = FALSE,
  approx_armijo = TRUE
) {
  line_search(
    make_hager_zhang_search(
      armijo_constant = c1,
      curvature_constant = c2,
      strong_curvature = strong_curvature,
      approximate_armijo = approx_armijo
    ),
    name = "hager-zhang",
    max_alpha_mult = max_alpha_mult,
    initializer = initializer,
    initial_step_length = initial_step_length,
    local_function_evaluation_limit = max_fn,
    local_gradient_evaluation_limit = max_gr,
    local_combined_evaluation_limit = max_fg,
    try_newton_step = try_newton_step,
    eps = eps
  )
}

# Line Search -------------------------------------------------------------

line_search <- function(
  search_line,
  name,
  initializer = "slope ratio",
  try_newton_step = FALSE,
  initial_step_length = 1,
  trial_needs_gradient = TRUE,
  local_function_evaluation_limit = Inf,
  local_gradient_evaluation_limit = Inf,
  local_combined_evaluation_limit = Inf,
  max_alpha_mult = Inf,
  eps = .Machine$double.eps,
  window = 1
) {
  bb <- is_bb_rule(initializer)
  if (bb) {
    initializer <- tolower(initializer)
  } else if (!is.numeric(initializer)) {
    initializer <- match.arg(
      tolower(initializer),
      c("slope ratio", "quadratic", "hz", "hager-zhang")
    )
    if (initializer == "hager-zhang") {
      initializer <- "hz"
    }
  }

  if (!is.numeric(initial_step_length)) {
    first_alpha_initializer <- match.arg(
      tolower(initial_step_length),
      c(
        "rasmussen",
        "scipy",
        "schmidt",
        "hz",
        "hager-zhang"
      )
    )
    if (first_alpha_initializer == "hager-zhang") {
      first_alpha_initializer <- "hz"
    }
  } else {
    first_alpha_initializer <- initial_step_length
  }
  if (
    !is.numeric(first_alpha_initializer) || identical(initializer, "quadratic")
  ) {
    mize_validate_flag(try_newton_step, "try_newton_step")
  }

  make_step_size(list(
    name = name,
    eps = eps,
    search_line = search_line,
    first = first_alpha_initializer,
    initializer = initializer,
    try_newton_step = try_newton_step,
    max_alpha_mult = max_alpha_mult,
    trial_gr = as.integer(trial_needs_gradient),
    limits = list(
      fn = local_function_evaluation_limit,
      gr = local_gradient_evaluation_limit,
      fg = local_combined_evaluation_limit
    ),
    window = window,
    finish = if (bb || window > 1) finish_backtracking,
    init = initialize_search,
    calculate = calculate_search
  ))
}

initialize_search <- function(opt, stage, sub_stage, par, fg, iter) {
  # Later stages need the actual intermediate point.
  if (!is_first_stage(opt, stage)) {
    opt$eager_update <- TRUE
  }
  sub_stage$value <- NULL
  sub_stage$secant <- NULL
  sub_stage$past <- NULL
  sub_stage$used_pair <- NULL
  if (is_bb_rule(sub_stage$initializer)) {
    sub_stage$bb_rule <- if (sub_stage$initializer == "bb2") "bb2" else "bb1"
  }
  sub_stage$previous_slope <- NULL
  sub_stage$previous_value <- NULL
  sub_stage$gradient <- NULL
  list(opt = opt, sub_stage = clear_search_diagnostics(sub_stage))
}

# The global budget buys the line origin. Trials and any initializer
# probe must fit both the local allowance and what remains globally.
search_allowance <- function(opt, limits) {
  caps <- opt$convergence
  spent <- opt$counts
  list(
    fn = min(limits$fn, caps$max_fn - spent$fn),
    gr = min(limits$gr, caps$max_gr - spent$gr),
    fg = min(limits$fg, caps$max_fg - (spent$fn + spent$gr))
  )
}

propose_search_start <- function(search, origin, evaluate_line, budget) {
  rule <- search$initializer
  previous <- search$value
  alpha <- 0
  probes <- 0L
  has_step <- !is.null(previous) && !isTRUE(previous == 0)
  used_pair <- FALSE
  if (!is.null(search$bb_rule)) {
    alpha <- bb_alpha(search$secant, origin$gradient, search$bb_rule)
    used_pair <- alpha > 0
  } else if (is.numeric(rule)) {
    if (!is.null(previous)) alpha <- rule
  } else if (has_step) {
    if (rule == "slope ratio" && !is.null(search$previous_slope)) {
      alpha <- propose_slope_ratio_alpha(
        previous,
        search$previous_slope,
        origin,
        search$eps
      )
    } else if (rule == "quadratic" && !is.null(search$previous_value)) {
      # A window can accept an increase. The quadratic estimate needs
      # a decrease, otherwise use the first-step rule below.
      if (search$window == 1 || isTRUE(origin$value < search$previous_value)) {
        alpha <- propose_quadratic_initial_alpha(
          search$previous_value,
          origin,
          search$try_newton_step
        )
      }
    } else if (rule == "hz") {
      # Reserve a complete trial before spending a function call on HZ.
      probe <- budget$fn >= 2 &&
        budget$gr >= search$trial_gr &&
        budget$fg >= 2 + search$trial_gr
      guess <- propose_next_hager_zhang_alpha(
        evaluate_line,
        previous,
        origin,
        evaluate_quadratic_probe = probe
      )
      alpha <- guess$alpha
      probes <- guess$function_evaluations
    }
  }

  if (has_step && isTRUE(alpha / previous > search$max_alpha_mult)) {
    alpha <- previous * search$max_alpha_mult
  }
  if (is.null(alpha) || (is.finite(alpha) && alpha <= 0)) {
    alpha <- guess_initial_alpha(
      search$first,
      origin$parameters,
      origin$value,
      origin$gradient,
      origin$slope,
      search$try_newton_step
    )
  }
  list(alpha = alpha, probes = probes, used_pair = used_pair)
}

calculate_search <- function(opt, stage, sub_stage, par, fg, iter) {
  search <- clear_search_diagnostics(sub_stage)
  search$gradient <- NULL
  direction <- stage$direction$value
  if (isTRUE(all(direction == 0))) {
    search$value <- 0
    if (is_last_stage(opt, stage) && has_fn_curr(opt, iter)) {
      opt <- set_fn_new(opt, opt$cache$fn_curr, iter)
    }
    return(list(opt = opt, sub_stage = search))
  }

  if (is_first_stage(opt, stage) && has_fn_curr(opt, iter)) {
    value <- opt$cache$fn_curr
  } else {
    obs <- observe_point(opt, par, fg, "fn")
    opt <- obs$opt
    if (opt$is_terminated) {
      search$value <- 0
      return(list(opt = opt, sub_stage = search))
    }
    value <- obs$value
  }
  g <- get_gr_curr(opt, iter)
  origin <- list(
    alpha = 0,
    value = value,
    gradient = g,
    slope = dot(g, direction),
    parameters = par
  )
  evaluate <- make_line_function(
    par,
    fg,
    direction,
    calc_gradient_default = TRUE
  )
  budget <- search_allowance(opt, search$limits)
  # A rollback leaves the same objective at both ends of the quadratic
  # estimate. Use the first-step rule until we have a new pair of points.
  if (search$initializer == "quadratic" && is_restart_iter(opt, iter - 1)) {
    search$previous_value <- NULL
  }
  start <- propose_search_start(search, origin, evaluate, budget)
  if (!is.null(search$bb_rule)) {
    search$used_pair <- start$used_pair
  }
  if (search$window > 1) {
    origin$armijo_reference <- max(value, search$past)
  }
  if (isTRUE(is.finite(start$alpha))) {
    search$alpha_init <- start$alpha
    result <- search$search_line(
      evaluate_line = evaluate,
      initial_point = origin,
      initial_alpha = start$alpha,
      remaining_function_evaluations = budget$fn - start$probes,
      remaining_gradient_evaluations = budget$gr,
      remaining_combined_evaluations = budget$fg - start$probes,
      search_direction = direction
    )
  } else {
    result <- list(
      line_point = origin,
      function_evaluations = 0L,
      gradient_evaluations = 0L,
      termination_reason = "nonfinite_initial_alpha",
      outcome = "no_step"
    )
  }
  record_search_result(opt, stage, search, origin, start$probes, result, iter)
}

record_search_result <- function(
  opt,
  stage,
  search,
  origin,
  probes,
  result,
  iter
) {
  search$previous_slope <- search$slope_init <- origin$slope
  search$previous_value <- origin$value
  search$ls_reason <- result$termination_reason
  search$ls_outcome <- result$outcome
  search$ls_nf <- probes + result$function_evaluations
  search$ls_ng <- result$gradient_evaluations
  opt$counts$fn <- opt$counts$fn + search$ls_nf
  opt$counts$gr <- opt$counts$gr + search$ls_ng
  point <- result$line_point
  search$value <- point$alpha
  if (is_last_stage(opt, stage)) {
    opt <- set_fn_new(opt, point$value, iter)
    search$gradient <- point$gradient
  }
  list(opt = opt, sub_stage = search)
}

make_line_function <- function(
  parameters,
  fg,
  search_direction,
  calc_gradient_default = FALSE
) {
  # LS functions are responsible for updating fn and gr count
  function(alpha, calc_gradient = calc_gradient_default) {
    trial_parameters <- project_line_parameters(
      parameters,
      alpha,
      search_direction
    )
    if (any(!is.finite(trial_parameters))) {
      # No callback was made. Let the search contract this proposal.
      return(list(
        alpha = alpha,
        parameters = trial_parameters,
        value = Inf,
        projection_failed = TRUE
      ))
    }

    if (calc_gradient && !is.null(fg[["fg"]])) {
      joint <- problem_callback(fg, "fg")
      fg_res <- mize_validate_combined_result(
        joint(trial_parameters),
        length(trial_parameters),
        "fg$fg(par)"
      )
      value <- fg_res[["fn"]]
      gradient <- fg_res[["gr"]]
    } else {
      value <- evaluate_fn(fg, trial_parameters)
      if (calc_gradient) gradient <- evaluate_gr(fg, trial_parameters)
    }
    line_point <- list(alpha = alpha, value = value)
    if (calc_gradient) {
      line_point$gradient <- gradient
      line_point$slope <- dot(gradient, search_direction)
    }
    line_point$parameters <- trial_parameters
    line_point
  }
}

# Ensure Valid Step Size
#
# Given an initial step size, if either the function value or the directional
# derivative is non-finite (NaN or infinite), reduce the step size until
# finite values are found.
#
# @param evaluator Managed line evaluator.
# @param alpha Initial step size.
# @param min_alpha Minimum step size.
# @param max_evaluations Maximum number of function evaluations allowed.
# @return List containing:
#
# * `line_point`: Valid point or the last point evaluated, or NULL if the
#     evaluation allowance is zero.
# * `succeeded`: Whether a usable point was found.
recover_finite_line_point <- function(
  evaluator,
  alpha,
  min_alpha = 0,
  max_evaluations = 20
) {
  evaluator_state <- environment(evaluator)
  final_evaluation_count <- min(
    evaluator_state$max_evaluations,
    evaluator_state$evaluation_count + max_evaluations
  )
  succeeded <- FALSE
  line_point <- NULL
  if (
    !is.numeric(alpha) ||
      length(alpha) != 1L ||
      !isTRUE(is.finite(alpha)) ||
      !is.numeric(min_alpha) ||
      length(min_alpha) != 1L ||
      !isTRUE(is.finite(min_alpha)) ||
      !isTRUE(alpha >= min_alpha)
  ) {
    return(list(
      line_point = line_point,
      succeeded = succeeded
    ))
  }
  while (
    evaluator_state$evaluation_count < final_evaluation_count &&
      alpha >= min_alpha
  ) {
    line_point <- evaluator(alpha)
    if (wolfe_trial_point_is_usable(line_point)) {
      succeeded <- TRUE
      if (
        !is.null(evaluator_state$initial_point) &&
          line_point$value < evaluator_state$initial_point$value &&
          (is.null(evaluator_state$best_decreasing_point) ||
            line_point$value < evaluator_state$best_decreasing_point$value)
      ) {
        evaluator_state$best_decreasing_point <- line_point
      }
      break
    }
    next_alpha <- min_alpha + (alpha - min_alpha) / 2
    if (
      !isTRUE(is.finite(next_alpha)) ||
        !isTRUE(next_alpha > min_alpha) ||
        !isTRUE(next_alpha < alpha)
    ) {
      break
    }
    alpha <- next_alpha
  }
  list(
    line_point = line_point,
    succeeded = succeeded
  )
}

# Initial Step Length -----------------------------------------------------

# Set the initial step length. If initial_step_length is a numeric scalar,
# then use that as-is. Otherwise, use one of several variations based around
# the only thing we know (the directional derivative)
guess_initial_alpha <- function(
  initializer,
  parameters,
  value,
  gradient,
  slope,
  try_newton_step = FALSE
) {
  if (is.numeric(initializer)) {
    return(initializer)
  }

  proposed_alpha <- switch(
    initializer,
    rasmussen = propose_rasmussen_first_alpha(slope),
    scipy = propose_scipy_first_alpha(gradient, slope),
    schmidt = propose_schmidt_first_alpha(gradient),
    hz = propose_first_hager_zhang_alpha(
      parameters,
      value,
      gradient,
      initial_scale = 0.01
    )
  )

  if (try_newton_step) {
    proposed_alpha <- min(1, 1.01 * proposed_alpha)
  }
  proposed_alpha
}

# Rasmussen scales the first trial by the initial directional derivative.
propose_rasmussen_first_alpha <- function(initial_slope) {
  1 / (1 - initial_slope)
}

# found in _minimize_bfgs in optimize.py with this comment:
# # Sets the initial step guess to dx ~ 1
# actually sets f_old to f0 + 0.5 * ||g||2 then uses f_old in the quadratic
# update formula. Algebraically this is the gradient norm divided by the
# negative directional derivative.
# Assuming steepest descent for initial_point, this can be simplified further to
# the reciprocal square root of the negative slope.
propose_scipy_first_alpha <- function(initial_gradient, initial_slope) {
  -norm2(initial_gradient) / initial_slope
}

# Schmidt scales the first trial by the reciprocal gradient one-norm.
propose_schmidt_first_alpha <- function(initial_gradient) {
  1 / norm1(initial_gradient)
}

# Hager and Zhang's first-search scaling uses the relative size of the
# parameters and gradient, or the objective and squared Euclidean gradient norm
# when the parameter vector is zero.
propose_first_hager_zhang_alpha <- function(
  parameters,
  objective,
  gradient,
  initial_scale = 0.01
) {
  proposed_alpha <- 1
  if (is.null(parameters)) {
    return(proposed_alpha)
  }
  gradient_inf_norm <- norm_inf(gradient)
  if (isTRUE(is.finite(gradient_inf_norm)) && gradient_inf_norm != 0) {
    parameter_inf_norm <- norm_inf(parameters)
    if (isTRUE(is.finite(parameter_inf_norm)) && parameter_inf_norm != 0) {
      proposed_alpha <-
        initial_scale * (parameter_inf_norm / gradient_inf_norm)
    } else if (is_finite_numeric(objective) && objective != 0) {
      gradient_norm_squared <- sqnorm2(gradient)
      if (
        is_finite_numeric(gradient_norm_squared) &&
          gradient_norm_squared != 0
      ) {
        proposed_alpha <-
          initial_scale * (abs(objective) / gradient_norm_squared)
      }
    }
  }
  safeguard_initial_alpha(proposed_alpha)
}

# Next Step Length --------------------------------------------------------

# described on p59 of Nocedal and Wright
# slope ratio method
propose_slope_ratio_alpha <- function(
  previous_alpha,
  previous_slope,
  initial_point,
  eps
) {
  # NB the p vector must be a descent direction or the directional
  # derivative will be positive => a negative initial step size!
  # An absolute offset can reverse the sign of a small descent slope.
  slope_ratio <- previous_slope / initial_point$slope
  proposed_alpha <- previous_alpha * slope_ratio
  max(proposed_alpha, eps)
}

# quadratic interpolation
propose_quadratic_initial_alpha <- function(
  previous_value,
  initial_point,
  try_newton_step = FALSE
) {
  proposed_alpha <-
    2 * (initial_point$value - previous_value) / initial_point$slope
  if (try_newton_step) {
    proposed_alpha <- min(1, 1.01 * proposed_alpha)
  }
  max(.Machine$double.eps, proposed_alpha)
}

# On later searches, Hager and Zhang first try a quadratic model from one
# objective-only probe. If that optional model is unavailable or unusable, the
# previous alpha is enlarged by a fixed multiplier.
propose_next_hager_zhang_alpha <- function(
  evaluate_line,
  previous_alpha,
  initial_point,
  quadratic_probe_fraction = 0.1,
  previous_alpha_multiplier = 2,
  evaluate_quadratic_probe = TRUE
) {
  if (previous_alpha < .Machine$double.eps) {
    return(list(
      alpha = .Machine$double.eps,
      function_evaluations = 0L
    ))
  }

  proposed_alpha <- safeguard_initial_alpha(
    previous_alpha * previous_alpha_multiplier
  )
  function_evaluations <- 0L
  if (evaluate_quadratic_probe) {
    probe_point <- evaluate_line(
      previous_alpha * quadratic_probe_fraction,
      calc_gradient = FALSE
    )
    function_evaluations <- as.integer(!isTRUE(probe_point$projection_failed))
    if (
      isTRUE(is.finite(probe_point$value)) &&
        isTRUE(probe_point$value <= initial_point$value)
    ) {
      quadratic_alpha <- propose_quadratic_alpha(initial_point, probe_point)
      quadratic_is_usable <-
        isTRUE(is.finite(initial_point$slope)) &&
        initial_point$slope < 0 &&
        isTRUE(is.finite(quadratic_alpha)) &&
        quadratic_alpha > 0
      if (quadratic_is_usable) {
        proposed_alpha <- safeguard_initial_alpha(quadratic_alpha)
      }
    }
  }
  list(
    alpha = proposed_alpha,
    function_evaluations = function_evaluations
  )
}

safeguard_initial_alpha <- function(alpha) {
  if (isTRUE(alpha == Inf)) {
    return(.Machine$double.xmax)
  }
  if (!isTRUE(is.finite(alpha)) || alpha <= 0) {
    return(.Machine$double.eps)
  }
  max(.Machine$double.eps, alpha)
}

# Line Search Checks -------------------------------------------------------

# Armijo Rule (or Sufficient Decrease Condition)
#
# Line search test.
#
# The sufficient decrease condition is met if the line search step length yields
# a decrease in the function value that is sufficiently large (relative to the
# size of the step).
#
# This test prevents large step sizes that, while representing a function value
# decrease, don't reduce it by very much, which could indicate that the
# function minimum has been stepped over and you're now going back up the slope.
# Also, this condition can always be met by taking a sufficiently small step,
# so line searches involving this condition can always terminate. The downside
# is that you can end up taking very small steps, so it's usual to combine this
# condition with one that encourages larger step sizes.
#
# @param initial_value Objective value at the start of the line search.
# @param initial_slope Directional derivative at the start of the line search.
# @param alpha the step length.
# @param trial_value Objective value at alpha.
# @param c1 the sufficient decrease constant. Should take a value between 0 and
#   1.
# @return `TRUE` if the step `alpha` represents a sufficient decrease.
armijo_condition_is_met <- function(
  initial_value,
  initial_slope,
  alpha,
  trial_value,
  c1
) {
  trial_value <= initial_value + c1 * alpha * initial_slope
}

# Armijo Rule (or Sufficient Decrease Condition)
#
# Line search test.
#
# The sufficient decrease condition is met if the line search step length yields
# a decrease in the function value that is sufficiently large (relative to the
# size of the step).
#
# This test prevents large step sizes that, while representing a function value
# decrease, don't reduce it by very much, which could indicate that the
# function minimum has been stepped over and you're now going back up the slope.
# Also, this condition can always be met by taking a sufficiently small step,
# so line searches involving this condition can always terminate. The downside
# is that you can end up taking very small steps, so it's usual to combine this
# condition with one that encourages larger step sizes.
#
# @param initial_point Line search values at starting point.
# @param trial_point Line search values at a trial point.
# @param c1 the sufficient decrease constant. Should take a value between 0 and
#   1.
# @return `TRUE` if the step represents a sufficient decrease.
line_point_satisfies_armijo <- function(initial_point, trial_point, c1) {
  armijo_condition_is_met(
    initial_point$value,
    initial_point$slope,
    trial_point$alpha,
    trial_point$value,
    c1
  )
}


# Curvature Condition
#
# Line search test.
#
# Ensures that the directional derivative of the line search direction at a
# candidate step size is greater than a specified fraction of the slope of the
# line at the starting point of the search. This condition is used to stop step
# sizes being too small.
#
# In combination with the sufficient decrease condition [armijo_condition_is_met()]
# these conditions make up the Wolfe conditions.
#
# @param initial_slope Directional derivative at the starting point.
# @param trial_slope Directional derivative at the trial point.
# @param c2 Curvature condition constant. Should take a value between `c1`
#  (the constant used in the sufficient decrease condition check) and 1.
# @return `TRUE` if the curvature condition is met.
weak_curvature_condition_is_met <- function(initial_slope, trial_slope, c2) {
  trial_slope >= c2 * initial_slope
}

# Curvature Condition
#
# Line search test.
#
# Ensures that the directional derivative of the line search direction at a
# candidate step size is greater than a specified fraction of the slope of the
# line at the starting point of the search. This condition is used to stop step
# sizes being too small.
#
# In combination with the sufficient decrease condition [armijo_condition_is_met()]
# these conditions make up the Wolfe conditions.
#
# @param initial_point Line search values at starting point.
# @param trial_point Line search values at a trial point.
# @param c2 Curvature condition constant. Should take a value between `c1`
#  (the constant used in the sufficient decrease condition check) and 1.
# @return `TRUE` if the curvature condition is met.
line_point_satisfies_weak_curvature <- function(
  initial_point,
  trial_point,
  c2
) {
  weak_curvature_condition_is_met(initial_point$slope, trial_point$slope, c2)
}
