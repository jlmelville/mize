# This test uses input parameters, directions and step sizes from using the MT
# line search with a few steps of the CG solver. The expected values come
# from plugging the input values into Dianne O'Leary's Matlab code (running
# under GNU Octave).

mtls <- function(
  fg,
  x,
  pv = -fg$gr(x) / abs(fg$gr(x)),
  alpha,
  c1,
  c2,
  eps = 1e-6,
  approx_armijo = FALSE,
  strong_curvature = TRUE,
  safeguard_cubic = FALSE
) {
  search <- make_wolfe_line_search(
    run_more_thuente_search,
    armijo_constant = c1,
    curvature_constant = c2,
    approximation_tolerance = eps,
    approximate_armijo = approx_armijo,
    strong_curvature = strong_curvature,
    method_policy = make_more_thuente_policy(
      safeguard_cubic = safeguard_cubic
    )
  )
  res <- search(
    evaluate_line = make_line_function(x, fg, pv, calc_gradient_default = TRUE),
    alpha,
    initial_point = make_initial_line_point(fg, x, pv),
    search_direction = pv
  )
  res$line_point$parameters <- x + res$line_point$alpha * pv
  res
}

## These tests are designed to reproduce the data in Tables 1-6
## of the More'-Thuente paper. They do so apart from a small number of minor
## differences (what value differs and when are indicated by comments before the
## test). Note that the values here are also reproduced by the Matlab code by
## O'Leary, i.e. where the R result differs from the published data in the
## original More'-Thuente paper, so does the Matlab code.

# Table 1
test_that("Table 1", {
  res11 <- mtls(fg = f1, x = 0, alpha = 1e-3, c1 = 0.001, c2 = 0.1)
  expect_step(
    res11,
    x = 1.3650,
    value = -0.35333,
    gradient = -0.0091645,
    nfev = 6
  )
  res12 <- mtls(fg = f1, x = 0, alpha = 1e-1, c1 = 0.001, c2 = 0.1)
  expect_step(
    res12,
    x = 1.4414,
    value = -0.35349,
    gradient = 0.0046645,
    nfev = 3
  )
  res13 <- mtls(fg = f1, x = 0, alpha = 1e1, c1 = 0.001, c2 = 0.1)
  expect_step(res13, x = 10, value = -0.098039, gradient = 0.0094195, nfev = 1)
  res14 <- mtls(fg = f1, x = 0, alpha = 1e3, c1 = 0.001, c2 = 0.1)
  expect_step(
    res14,
    x = 36.888,
    value = -0.027070,
    gradient = 7.3169e-004,
    nfev = 4
  )
})

# Table 2
test_that("Table 2", {
  # # gradient 7.1e-9
  res21 <- mtls(fg = f2, x = 0, alpha = 1e-3, c1 = 0.1, c2 = 0.1)
  expect_step(
    res21,
    x = 1.5960,
    value = -2.6214,
    gradient = 3.8113e-009,
    nfev = 12
  )
  # gradient 10e-10 could be a typo in the paper and should be 1.0e-10?
  res22 <- mtls(fg = f2, x = 0, alpha = 1e-1, c1 = 0.1, c2 = 0.1)
  expect_step(
    res22,
    x = 1.5960,
    value = -2.6214,
    gradient = 1.0106e-010,
    nfev = 8
  )
  res23 <- mtls(fg = f2, x = 0, alpha = 1e1, c1 = 0.1, c2 = 0.1)
  expect_step(
    res23,
    x = 1.5960,
    value = -2.6214,
    gradient = -4.9725e-009,
    nfev = 8
  )
  res24 <- mtls(fg = f2, x = 0, alpha = 1e3, c1 = 0.1, c2 = 0.1)
  expect_step(
    res24,
    x = 1.5960,
    value = -2.6214,
    gradient = -2.3091e-008,
    nfev = 11
  )
})

# Table 3
test_that("Table 3", {
  res31 <- mtls(fg = f3, x = 0, alpha = 1e-3, c1 = 0.1, c2 = 0.1)
  expect_step(
    res31,
    x = 1.0,
    value = -0.011160,
    gradient = -5.1440e-005,
    nfev = 12
  )
  res32 <- mtls(fg = f3, x = 0, alpha = 1e-1, c1 = 0.1, c2 = 0.1)
  expect_step(
    res32,
    x = 1.0,
    value = -0.011160,
    gradient = -1.9224e-004,
    nfev = 12
  )
  res33 <- mtls(fg = f3, x = 0, alpha = 1e1, c1 = 0.1, c2 = 0.1)
  expect_step(
    res33,
    x = 1.0,
    value = -0.011160,
    gradient = -1.9892e-006,
    nfev = 10
  )
  res34 <- mtls(fg = f3, x = 0, alpha = 1e3, c1 = 0.1, c2 = 0.1)
  expect_step(
    res34,
    x = 1.0,
    value = -0.011160,
    gradient = -1.5789e-005,
    nfev = 13
  )
})

# Table 4
test_that("Table 4", {
  # alpha = 0.08
  res41 <- mtls(fg = f4, x = 0, alpha = 1e-3, c1 = 0.001, c2 = 0.001)
  expect_step(
    res41,
    x = 0.085,
    value = 0.99901,
    gradient = -6.8531e-005,
    nfev = 4
  )
  res42 <- mtls(fg = f4, x = 0, alpha = 1e-1, c1 = 0.001, c2 = 0.001)
  expect_step(
    res42,
    x = 0.1,
    value = 0.99901,
    gradient = -4.9330e-005,
    nfev = 1
  )
  res43 <- mtls(fg = f4, x = 0, alpha = 1e1, c1 = 0.001, c2 = 0.001)
  expect_step(
    res43,
    x = 0.34910,
    value = 0.999,
    gradient = -2.9195e-006,
    nfev = 3
  )
  res44 <- mtls(fg = f4, x = 0, alpha = 1e3, c1 = 0.001, c2 = 0.001)
  expect_step(
    res44,
    x = 0.8294,
    value = 0.999,
    gradient = 1.6436e-005,
    nfev = 4
  )
})

# Table 5
test_that("Table 5", {
  res51 <- mtls(fg = f5, x = 0, alpha = 1e-3, c1 = 0.001, c2 = 0.001)
  expect_step(
    res51,
    x = 0.075011,
    value = 0.99138,
    gradient = 1.9025e-004,
    nfev = 6
  )
  res52 <- mtls(fg = f5, x = 0, alpha = 1e-1, c1 = 0.001, c2 = 0.001)
  expect_step(
    res52,
    x = 0.07751,
    value = 0.99139,
    gradient = 7.3935e-004,
    nfev = 3
  )
  res53 <- mtls(fg = f5, x = 0, alpha = 1e1, c1 = 0.001, c2 = 0.001)
  expect_step(
    res53,
    x = 0.073142,
    value = 0.99138,
    gradient = -2.5691e-004,
    nfev = 7
  )
  res54 <- mtls(fg = f5, x = 0, alpha = 1e3, c1 = 0.001, c2 = 0.001)
  expect_step(
    res54,
    x = 0.076159,
    value = 0.99139,
    gradient = 4.4913e-004,
    nfev = 8
  )
})

# Table 6
test_that("Table 6", {
  res61 <- mtls(fg = f6, x = 0, alpha = 1e-3, c1 = 0.001, c2 = 0.001)
  expect_step(
    res61,
    x = 0.9279,
    value = 0.99139,
    gradient = 5.2203e-004,
    nfev = 13
  )
  res62 <- mtls(fg = f6, x = 0, alpha = 1e-1, c1 = 0.001, c2 = 0.001)
  expect_step(
    res62,
    x = 0.92615,
    value = 0.99138,
    gradient = 8.3588e-005,
    nfev = 11
  )
  res63 <- mtls(fg = f6, x = 0, alpha = 1e1, c1 = 0.001, c2 = 0.001)
  expect_step(
    res63,
    x = 0.92478,
    value = 0.99138,
    gradient = -2.3788e-004,
    nfev = 8
  )
  res64 <- mtls(fg = f6, x = 0, alpha = 1e3, c1 = 0.001, c2 = 0.001)
  expect_step(
    res64,
    x = 0.92440,
    value = 0.99139,
    gradient = -3.2498e-004,
    nfev = 11
  )
})

# Test line search modification in
# Xie, D., & Schlick, T. (2002).
# A more lenient stopping rule for line search algorithms.
# Optimization Methods and Software, 17(4), 683-700.
test_that("Safeguard Cubic", {
  # Only test examples that give different results
  res32c <- mtls(
    fg = f3,
    x = 0,
    alpha = 1e-1,
    c1 = 0.1,
    c2 = 0.1,
    safeguard_cubic = TRUE
  )
  expect_step(
    res32c,
    x = 1.0,
    value = -0.011160,
    gradient = -1.5842e-10,
    nfev = 13
  )
  res64c <- mtls(
    fg = f6,
    x = 0,
    alpha = 1e3,
    c1 = 0.001,
    c2 = 0.001,
    safeguard_cubic = TRUE
  )
  expect_step(
    res64c,
    x = 0.92525,
    value = 0.99138,
    gradient = -1.2989e-4,
    nfev = 10
  )
})


# The above tests don't enter the code path where the function is modified much. The
# tests below do exercise that part.
test_that("Function modification", {
  res4m <- mtls(fg = f4, x = 1, alpha = 1, c1 = 0.1, c2 = 0.9)
  expect_step(
    res4m,
    x = 0.99615,
    value = 0.99913,
    gradient = 0.032049,
    alpha = 0.0038522,
    nfev = 6
  )
  res5m <- mtls(fg = f5, x = 1, alpha = 1, c1 = 0.1, c2 = 0.9)
  expect_step(
    res5m,
    x = 0.99599,
    value = 0.99914,
    gradient = 0.038284,
    alpha = 0.0040126,
    nfev = 6
  )
  res6m <- mtls(fg = f6, x = 1, alpha = 1, c1 = 0.1, c2 = 0.9)
  expect_step(
    res6m,
    x = 0.95655,
    value = 0.99157,
    gradient = 0.016504,
    alpha = 0.043447,
    nfev = 4
  )
})

test_that("More-Thuente endpoint roles preserve the paper invariants", {
  point <- function(alpha, value, slope) {
    list(
      alpha = alpha,
      value = value,
      slope = slope,
      gradient = slope,
      parameters = alpha
    )
  }
  initial <- point(0, 0, -1)
  armijo_slope <- -0.1
  policy <- make_more_thuente_policy(alpha_max = 4)
  state <- initialize_more_thuente_search_state(initial, 1, policy)
  trial_bounds <- list(lower = 0, upper = 4)

  auxiliary_update <- advance_more_thuente_interval(
    state = state,
    trial_point = point(1, -0.05, 0.5),
    trial_bounds = trial_bounds,
    armijo_slope = armijo_slope,
    policy = policy
  )
  state <- auxiliary_update$state
  expect_equal(state$reference_endpoint$value, 0)
  expect_equal(state$other_endpoint$value, -0.05)
  reference <- measure_more_thuente_point(
    state$reference_endpoint,
    armijo_slope
  )
  other <- measure_more_thuente_point(state$other_endpoint, armijo_slope)

  expect_lte(reference$value, other$value)
  expect_lte(reference$value, 0)
  expect_lt(
    reference$slope *
      (state$other_endpoint$alpha - state$reference_endpoint$alpha),
    0
  )

  next_alpha <- state$next_trial_alpha
  objective_trial <- point(next_alpha, -0.2, 0.2)
  objective_measure <- measure_more_thuente_point(
    objective_trial,
    armijo_slope
  )
  expect_lte(objective_measure$value, 0)
  expect_gte(objective_trial$slope, 0)

  objective_bounds <- list(
    lower = min(
      state$reference_endpoint$alpha,
      state$other_endpoint$alpha
    ),
    upper = max(
      state$reference_endpoint$alpha,
      state$other_endpoint$alpha
    )
  )
  objective_update <- advance_more_thuente_interval(
    state = state,
    trial_point = objective_trial,
    trial_bounds = objective_bounds,
    armijo_slope = 0,
    policy = policy
  )$state
  reference <- objective_update$reference_endpoint
  other <- objective_update$other_endpoint

  expect_lte(reference$value, other$value)
  expect_lt(reference$slope * (other$alpha - reference$alpha), 0)
})

test_that("More-Thuente stage switch includes zero auxiliary slope", {
  c1 <- 0.1
  initial <- list(
    alpha = 0,
    value = 0,
    slope = -1,
    gradient = -1,
    parameters = 0
  )
  armijo_slope <- c1 * initial$slope
  run_stage_case <- function(slope) {
    evaluated_alphas <- numeric()
    evaluation <- 0L
    evaluate_line <- function(alpha, calc_gradient = TRUE) {
      evaluation <<- evaluation + 1L
      evaluated_alphas <<- c(evaluated_alphas, alpha)
      if (evaluation == 1L) {
        value <- armijo_slope * alpha
        trial_slope <- slope
      } else if (evaluation == 2L) {
        value <- -0.2
        trial_slope <- 0.05
      } else {
        value <- 1
        trial_slope <- 1
      }
      list(
        alpha = alpha,
        value = value,
        slope = trial_slope,
        gradient = trial_slope,
        parameters = alpha
      )
    }
    evaluator <- make_line_evaluator(
      evaluate_line,
      initial_point = initial,
      max_evaluations = 3
    )
    conditions <- make_line_condition_policy(c1, 0.9)
    # Wolfe success normally wins before the stage update. Suppressing only
    # that terminal decision exposes the existing stage transition itself.
    conditions$wolfe <- function(...) FALSE
    run_more_thuente_search(
      evaluator = evaluator,
      initial_point = initial,
      initial_alpha = 1,
      condition_policy = conditions,
      policy = make_more_thuente_policy(alpha_max = 4)
    )
    evaluated_alphas
  }
  boundary <- list(alpha = 1, value = armijo_slope, slope = armijo_slope)

  expect_lt(boundary$slope, 0)
  expect_equal(
    measure_more_thuente_point(boundary, armijo_slope)$slope,
    0
  )
  expect_equal(run_stage_case(armijo_slope)[[3]], 3)
  expect_lt(run_stage_case(armijo_slope - 1e-8)[[3]], 2)
})

test_that("More-Thuente bisects after insufficient two-trial contraction", {
  evaluated_alphas <- numeric()
  evaluate_line <- make_line_function(
    parameters = 0,
    fg = f3,
    search_direction = 1,
    calc_gradient_default = TRUE
  )
  traced_evaluate_line <- function(alpha, calc_gradient = TRUE) {
    evaluated_alphas <<- c(evaluated_alphas, alpha)
    evaluate_line(alpha, calc_gradient)
  }
  search <- make_wolfe_line_search(
    run_more_thuente_search,
    armijo_constant = 0.1,
    curvature_constant = 0.1,
    method_policy = make_more_thuente_policy()
  )

  result <- search(
    evaluate_line = traced_evaluate_line,
    initial_point = make_initial_line_point(f3, 0, 1),
    initial_alpha = 0.1,
    search_direction = 1
  )
  reference_width <- evaluated_alphas[[3]] - evaluated_alphas[[2]]
  two_trial_width <- evaluated_alphas[[3]] - evaluated_alphas[[5]]
  bisected_alpha <- evaluated_alphas[[6]]

  expect_gte(two_trial_width, 0.66 * reference_width)
  expect_equal(
    bisected_alpha,
    evaluated_alphas[[5]] + two_trial_width / 2
  )
  expect_gt(bisected_alpha, evaluated_alphas[[5]])
  expect_lt(bisected_alpha, evaluated_alphas[[3]])
  expect_true(is.finite(bisected_alpha))
  expect_identical(result$termination_reason, "wolfe")
})

test_that("More-Thuente interval updates reject invalid state without mutation", {
  make_interval_point <- function(alpha, f, d) {
    list(alpha = alpha, value = f, slope = d, gradient = d)
  }
  policy <- make_more_thuente_policy(alpha_max = 4)

  invalid_cases <- list(
    trial_outside_bracket = list(
      reference_endpoint = make_interval_point(1, 0, -1),
      other_endpoint = make_interval_point(3, 1, 1),
      trial_point = make_interval_point(4, 2, 0.5),
      is_bracketed = TRUE
    ),
    zero_best_slope = list(
      reference_endpoint = make_interval_point(0, 0, 0),
      other_endpoint = make_interval_point(0, 0, 0),
      trial_point = make_interval_point(1, -1, -1),
      is_bracketed = FALSE
    )
  )

  # This private transition owns a safety guard that normal search invariants
  # cannot exercise without first constructing an invalid state.
  for (case_name in names(invalid_cases)) {
    case <- invalid_cases[[case_name]]
    state <- initialize_more_thuente_search_state(
      case$reference_endpoint,
      case$trial_point$alpha,
      policy
    )
    state$reference_endpoint <- case$reference_endpoint
    state$other_endpoint <- case$other_endpoint
    state$is_bracketed <- case$is_bracketed
    result <- tryCatch(
      advance_more_thuente_interval(
        state = state,
        trial_point = case$trial_point,
        trial_bounds = list(lower = 0, upper = 4),
        armijo_slope = 0,
        policy = policy
      ),
      error = identity
    )

    expect_false(inherits(result, "error"), info = case_name)
    if (!inherits(result, "error")) {
      expect_identical(result$state, state, info = case_name)
      expect_false(result$transition_is_valid, info = case_name)
    }
  }
})

test_that("More-Thuente interval updates cover all four mathematical cases", {
  make_interval_point <- function(alpha, f, d) {
    list(alpha = alpha, value = f, slope = d, gradient = d)
  }
  policy <- make_more_thuente_policy(alpha_max = 4)
  initial <- make_interval_point(0, 0, -1)
  cases <- list(
    higher_value = list(
      trial = make_interval_point(1, 1, -0.5),
      is_bracketed = TRUE,
      reference_endpoint = initial,
      other_endpoint = make_interval_point(1, 1, -0.5),
      next_alpha = 0.10056217060402
    ),
    opposite_slope = list(
      trial = make_interval_point(1, -0.5, 0.5),
      is_bracketed = TRUE,
      reference_endpoint = make_interval_point(1, -0.5, 0.5),
      other_endpoint = initial,
      next_alpha = 2 / 3
    ),
    reduced_slope_magnitude = list(
      trial = make_interval_point(1, -0.5, -0.25),
      is_bracketed = FALSE,
      reference_endpoint = make_interval_point(1, -0.5, -0.25),
      other_endpoint = initial,
      next_alpha = 4
    ),
    unreduced_slope_magnitude = list(
      trial = make_interval_point(1, -0.5, -2),
      is_bracketed = FALSE,
      reference_endpoint = make_interval_point(1, -0.5, -2),
      other_endpoint = initial,
      next_alpha = 4
    )
  )

  for (case_name in names(cases)) {
    case <- cases[[case_name]]
    state <- initialize_more_thuente_search_state(
      initial,
      case$trial$alpha,
      policy
    )
    result <- advance_more_thuente_interval(
      state = state,
      trial_point = case$trial,
      trial_bounds = list(lower = 0, upper = 4),
      armijo_slope = 0,
      policy = policy
    )

    expect_identical(
      result$state$is_bracketed,
      case$is_bracketed,
      info = case_name
    )
    expect_equal(
      result$state$reference_endpoint,
      case$reference_endpoint,
      info = case_name
    )
    expect_equal(
      result$state$other_endpoint,
      case$other_endpoint,
      info = case_name
    )
    expect_equal(
      result$state$next_trial_alpha,
      case$next_alpha,
      info = case_name
    )
  }
})

test_that("More-Thuente termination guard reports named reasons", {
  initial_point <- list(alpha = 0, value = 1, slope = -1, gradient = -1)
  cases <- list(
    alpha_min = list(
      expected = "alpha_min",
      point = list(alpha = 0, value = 2, slope = -1, gradient = -1),
      is_bracketed = FALSE,
      trial_lower_bound = 0,
      trial_upper_bound = 4,
      previous_transition_is_valid = TRUE,
      alpha_min = 0,
      alpha_max = 10,
      evaluation_count = 1,
      max_evaluations = 10,
      relative_interval_tolerance = 1e-8
    ),
    alpha_max = list(
      expected = "alpha_max",
      point = list(alpha = 10, value = 0.5, slope = -2, gradient = -2),
      is_bracketed = FALSE,
      trial_lower_bound = 0,
      trial_upper_bound = 10,
      previous_transition_is_valid = TRUE,
      alpha_min = 0,
      alpha_max = 10,
      evaluation_count = 1,
      max_evaluations = 10,
      relative_interval_tolerance = 1e-8
    ),
    rounding = list(
      expected = "rounding_stagnation",
      point = list(alpha = 2, value = 2, slope = -1, gradient = -1),
      is_bracketed = FALSE,
      trial_lower_bound = 0,
      trial_upper_bound = 4,
      previous_transition_is_valid = FALSE,
      alpha_min = 0,
      alpha_max = 10,
      evaluation_count = 1,
      max_evaluations = 10,
      relative_interval_tolerance = 1e-8
    ),
    narrow_bracket = list(
      expected = "relative_interval_tolerance",
      point = list(alpha = 1 + 5e-13, value = 2, slope = -1, gradient = -1),
      is_bracketed = TRUE,
      trial_lower_bound = 1,
      trial_upper_bound = 1 + 1e-12,
      previous_transition_is_valid = TRUE,
      alpha_min = 0,
      alpha_max = 10,
      evaluation_count = 1,
      max_evaluations = 10,
      relative_interval_tolerance = 1e-6
    )
  )

  for (case_name in names(cases)) {
    case <- cases[[case_name]]
    policy <- make_more_thuente_policy(
      relative_interval_tolerance = case$relative_interval_tolerance,
      alpha_min = case$alpha_min,
      alpha_max = case$alpha_max
    )
    state <- initialize_more_thuente_search_state(
      initial_point,
      case$point$alpha,
      policy
    )
    state$is_bracketed <- case$is_bracketed
    reason <- classify_more_thuente_termination(
      state = state,
      trial_point = case$point,
      trial_bounds = list(
        lower = case$trial_lower_bound,
        upper = case$trial_upper_bound
      ),
      previous_transition_is_valid = case$previous_transition_is_valid,
      initial_point = initial_point,
      condition_policy = make_line_condition_policy(1e-4, 0.9),
      policy = policy,
      evaluation_count = case$evaluation_count,
      max_evaluations = case$max_evaluations
    )

    expect_identical(reason, case$expected, info = case_name)
  }
})

test_that("More-Thuente initializes its canonical search state", {
  policy <- make_more_thuente_policy()
  initial_point <- list(
    alpha = 0,
    value = 1,
    slope = -1,
    gradient = -1
  )

  state <- initialize_more_thuente_search_state(
    initial_point,
    initial_alpha = 1,
    policy = policy
  )
  expect_identical(state$reference_endpoint, initial_point)
  expect_identical(state$other_endpoint, initial_point)
  expect_identical(state$next_trial_alpha, 1)
  expect_false(state$is_bracketed)
  expect_identical(state$stage, "auxiliary")
  expect_identical(state$interval_width, Inf)
  expect_identical(state$two_trial_reference_width, Inf)
})

test_that("More-Thuente termination reasons retain their precedence", {
  initial <- list(alpha = 0, value = 1, slope = -1, gradient = -1)
  policy <- make_more_thuente_policy(
    relative_interval_tolerance = 1,
    alpha_max = 10
  )
  conditions <- make_line_condition_policy(1e-4, 0.9)
  state <- initialize_more_thuente_search_state(initial, 1, policy)
  state$is_bracketed <- TRUE
  trial_bounds <- list(lower = 0.5, upper = 1)

  trial_point <- list(alpha = 1, value = 0, slope = 0, gradient = 0)
  expect_identical(
    classify_more_thuente_termination(
      state = state,
      trial_point = trial_point,
      trial_bounds = trial_bounds,
      previous_transition_is_valid = FALSE,
      initial_point = initial,
      condition_policy = conditions,
      policy = policy,
      evaluation_count = 1,
      max_evaluations = 1
    ),
    "wolfe"
  )

  trial_point <- list(alpha = 1, value = 2, slope = -1, gradient = -1)
  expect_identical(
    classify_more_thuente_termination(
      state = state,
      trial_point = trial_point,
      trial_bounds = trial_bounds,
      previous_transition_is_valid = FALSE,
      initial_point = initial,
      condition_policy = conditions,
      policy = policy,
      evaluation_count = 1,
      max_evaluations = 1
    ),
    "relative_interval_tolerance"
  )

  state$is_bracketed <- FALSE
  trial_point <- list(alpha = 0, value = 2, slope = -1, gradient = -1)
  expect_identical(
    classify_more_thuente_termination(
      state = state,
      trial_point = trial_point,
      trial_bounds = trial_bounds,
      previous_transition_is_valid = FALSE,
      initial_point = initial,
      condition_policy = conditions,
      policy = policy,
      evaluation_count = 1,
      max_evaluations = 1
    ),
    "budget_exhausted"
  )
})

test_that("More-Thuente accepts a colliding alpha from endpoint data", {
  initial_parameters <- 1
  search_direction <- -2^-53
  parameter_ulp <- 2^-53
  initial_point <- list(
    alpha = 0,
    value = 1,
    gradient = -1 / search_direction,
    slope = -1,
    parameters = initial_parameters
  )
  values <- c(1, 0.80567502758931364, 0.82119496355298904)
  slopes <- c(-1, -0.84458565851673484, -0.47348305908963084)
  callback_alphas <- numeric()
  callback_parameters <- numeric()
  evaluate <- function(alpha, calc_gradient = TRUE) {
    parameters <- project_line_parameters(
      initial_parameters,
      alpha,
      search_direction
    )
    parameter_index <- as.integer(round(
      (initial_parameters - parameters) / parameter_ulp
    ))
    callback_alphas <<- c(callback_alphas, alpha)
    callback_parameters <<- c(callback_parameters, parameters)
    slope <- slopes[[parameter_index + 1L]]
    list(
      alpha = alpha,
      value = values[[parameter_index + 1L]],
      gradient = slope / search_direction,
      slope = slope,
      parameters = parameters
    )
  }
  search <- make_wolfe_line_search(
    run_more_thuente_search,
    armijo_constant = 0.1,
    curvature_constant = 0.5,
    max_evaluations = 10,
    method_policy = make_more_thuente_policy()
  )

  result <- search(
    evaluate,
    initial_point,
    initial_alpha = 2,
    search_direction = search_direction
  )

  expect_identical(result$termination_reason, "wolfe")
  expect_identical(result$outcome, "wolfe")
  expect_identical(result$function_evaluations, 2L)
  expect_equal(callback_alphas, c(2, 0.53337697837751952))
  expect_false(any(callback_alphas == result$line_point$alpha))
  expect_equal(result$line_point$alpha, 1.5013481726483566)
  expect_equal(result$line_point$parameters, callback_parameters[[1L]])
  expect_equal(result$line_point$value, values[[3L]])
  expect_equal(result$line_point$slope, slopes[[3L]])
})
