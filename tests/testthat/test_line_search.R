test_that("shared line evaluator validates, recovers, and accounts", {
  initial_point <- list(
    alpha = 0,
    value = 4,
    gradient = -4,
    slope = -4,
    parameters = 0
  )
  evaluated <- numeric()
  evaluate_line <- function(alpha, calc_gradient = TRUE) {
    evaluated <<- c(evaluated, alpha)
    list(
      alpha = alpha,
      value = if (alpha > 2) Inf else (alpha - 1)^2,
      gradient = 2 * (alpha - 1),
      slope = 2 * (alpha - 1),
      parameters = alpha
    )
  }
  evaluator <- make_line_evaluator(
    evaluate_line,
    initial_point,
    max_evaluations = 3
  )
  evaluator_state <- evaluator$state

  recovered <- recover_finite_line_point(
    evaluator,
    alpha = 4,
    min_alpha = 0,
    max_evaluations = Inf
  )
  expect_true(recovered$succeeded)
  expect_equal(recovered$line_point$alpha, 2)
  expect_equal(evaluator_state$evaluation_count, 2)

  # Selection belongs to the evaluator even when no recovery is needed.
  evaluator$evaluate(1)
  expect_equal(evaluator_state$evaluation_count, 3)
  expect_equal(evaluator_state$best_decreasing_point$alpha, 1)
  expect_equal(evaluated, c(4, 2, 1))
  expect_error(evaluator$evaluate(0.5), "budget exhausted")
})

test_that("line evaluator rejects malformed callback results after accounting", {
  valid_initial_point <- list(
    alpha = 0,
    value = 1,
    gradient = -1,
    slope = -1,
    parameters = 0
  )
  malformed_points <- list(
    not_a_list = 1,
    missing_slope = list(alpha = 1, value = 0),
    missing_gradient = list(alpha = 1, value = 0, slope = 0, parameters = 1),
    missing_parameters = list(alpha = 1, value = 0, gradient = 0, slope = 0),
    vector_value = list(alpha = 1, value = c(0, 1), slope = 0),
    character_gradient = list(
      alpha = 1,
      value = 0,
      gradient = "bad",
      slope = 0,
      parameters = 1
    ),
    character_parameters = list(
      alpha = 1,
      value = 0,
      gradient = 0,
      slope = 0,
      parameters = "bad"
    )
  )

  for (name in names(malformed_points)) {
    evaluator <- make_line_evaluator(
      function(alpha, calc_gradient = TRUE) malformed_points[[name]],
      valid_initial_point,
      max_evaluations = 1
    )

    expect_error(
      evaluator$evaluate(1),
      "point",
      info = name
    )
    expect_equal(evaluator$state$evaluation_count, 1, info = name)
  }
})

test_that("finite recovery rejects nonfinite numeric line points", {
  initial_point <- list(
    alpha = 0,
    value = 1,
    gradient = -1,
    slope = -1,
    parameters = 0
  )
  cases <- list(
    nonfinite_gradient = list(gradient = NaN, parameters = 1),
    nonfinite_parameters = list(gradient = 0, parameters = NaN)
  )

  for (case_name in names(cases)) {
    case <- cases[[case_name]]
    evaluator <- make_line_evaluator(
      function(alpha, calc_gradient = TRUE) {
        list(
          alpha = alpha,
          value = 0,
          gradient = case$gradient,
          slope = 0,
          parameters = case$parameters
        )
      },
      initial_point = initial_point,
      max_evaluations = 1
    )
    recovered <- recover_finite_line_point(
      evaluator,
      alpha = 1,
      max_evaluations = 1
    )

    expect_false(recovered$succeeded, info = case_name)
    expect_null(evaluator$state$best_decreasing_point, info = case_name)
    expect_identical(
      evaluator$state$evaluation_count,
      1L,
      info = case_name
    )
  }
})

test_that("Wolfe searches reject incomplete trial points", {
  initial_point <- list(
    alpha = 0,
    value = 1,
    gradient = -1,
    slope = -1,
    parameters = 0
  )
  incomplete_points <- list(
    missing_gradient = list(alpha = 1, value = 0, slope = 0, parameters = 1),
    missing_parameters = list(alpha = 1, value = 0, gradient = 0, slope = 0)
  )

  for (name in names(incomplete_points)) {
    search <- make_rasmussen_wolfe_search(
      armijo_constant = 0.1,
      curvature_constant = 0.5,
      max_evaluations = 1
    )
    expect_error(
      search(
        evaluate_line = function(alpha, calc_gradient = TRUE) {
          incomplete_points[[name]]
        },
        initial_point = initial_point,
        initial_alpha = 1,
        search_direction = 1
      ),
      "Wolfe trial point",
      info = name
    )
  }
})

test_that("shared wrapper cannot report Wolfe for an incomplete core point", {
  search <- make_wolfe_line_search(
    core = function(
      evaluator,
      initial_point,
      initial_alpha,
      condition_policy,
      search_direction,
      method_policy
    ) {
      make_line_search_core_result(
        "wolfe",
        list(alpha = initial_alpha, value = 0, slope = 0)
      )
    },
    armijo_constant = 0.1,
    curvature_constant = 0.5,
    max_evaluations = 1
  )
  initial_point <- list(
    alpha = 0,
    value = 1,
    gradient = -1,
    slope = -1,
    parameters = 0
  )

  result <- search(
    evaluate_line = function(alpha, calc_gradient = TRUE) {
      stop("line callback should not be called")
    },
    initial_point = initial_point,
    initial_alpha = 1,
    search_direction = 1
  )

  expect_identical(result$termination_reason, "invalid_wolfe_point")
  expect_identical(result$line_point, initial_point)
  expect_identical(result$function_evaluations, 0L)
  expect_identical(result$gradient_evaluations, 0L)
})

test_that("condition policy selects exact, approximate, and curvature rules", {
  initial_point <- list(
    alpha = 0,
    value = 1,
    gradient = -2,
    slope = -2,
    parameters = 0
  )
  approximate_trial <- list(
    alpha = 1,
    value = 0.9,
    gradient = 1,
    slope = 1,
    parameters = 1
  )
  weak_only_trial <- list(
    alpha = 1,
    value = 0.5,
    gradient = 2,
    slope = 2,
    parameters = 1
  )

  exact <- make_line_condition_policy(0.1, 0.5)
  approximate <- make_line_condition_policy(
    armijo_constant = 0.1,
    curvature_constant = 0.5,
    approximate_armijo = TRUE,
    strong_curvature = TRUE,
    approximation_tolerance = 0.2
  )
  expect_false(exact$selected_armijo(initial_point, approximate_trial))
  expect_true(approximate$selected_armijo(initial_point, approximate_trial))
  expect_false(approximate$exact_armijo(initial_point, approximate_trial))
  expect_true(approximate$curvature(initial_point, approximate_trial))
  expect_true(approximate$wolfe(initial_point, approximate_trial))

  weak <- make_line_condition_policy(
    armijo_constant = 0.1,
    curvature_constant = 0.5,
    strong_curvature = FALSE
  )
  expect_true(weak$curvature(initial_point, weak_only_trial))
  expect_false(exact$curvature(initial_point, weak_only_trial))
  expect_true(weak$wolfe(initial_point, weak_only_trial))
})

test_that("Wolfe finalization keeps the first best usable decrease", {
  initial_point <- list(
    alpha = 0,
    value = 1,
    gradient = -1,
    slope = -1,
    parameters = 0
  )
  evaluate_line <- function(alpha, calc_gradient = TRUE) {
    list(
      alpha = alpha,
      value = if (alpha <= 2) 0.25 else 0,
      gradient = if (alpha <= 2) -0.5 else Inf,
      slope = if (alpha <= 2) -0.5 else Inf,
      parameters = alpha
    )
  }
  evaluator <- make_line_evaluator(
    evaluate_line,
    initial_point,
    max_evaluations = 3
  )
  evaluator$evaluate(2)
  evaluator$evaluate(1)
  failed_point <- recover_finite_line_point(
    evaluator,
    alpha = 3,
    max_evaluations = 1
  )$line_point

  result <- finalize_wolfe_line_search_result(
    accepted_point = failed_point,
    evaluator = evaluator,
    termination_reason = "nonfinite_recovery"
  )

  expect_identical(
    names(result),
    c(
      "line_point",
      "function_evaluations",
      "gradient_evaluations",
      "outcome"
    )
  )
  expect_equal(result$line_point$alpha, 2)
  expect_equal(result$function_evaluations, 3)
  expect_equal(result$gradient_evaluations, 3)
  expect_identical(result$outcome, "improving_fallback")
})

test_that("shared Wolfe core boundary preserves result and callback types", {
  observed <- NULL
  core <- function(
    evaluator,
    initial_point,
    initial_alpha,
    condition_policy,
    search_direction,
    method_policy
  ) {
    observed <<- list(
      initial_point = initial_point,
      initial_alpha = initial_alpha,
      search_direction = search_direction,
      method_policy = method_policy
    )
    make_line_search_core_result(
      "wolfe",
      evaluator$evaluate(initial_alpha)$line_point
    )
  }
  search <- make_wolfe_line_search(
    core = core,
    armijo_constant = 0.1,
    curvature_constant = 0.5,
    max_evaluations = 2,
    method_policy = list(method = "test")
  )
  evaluate_line <- function(alpha, calc_gradient = TRUE) {
    list(alpha = alpha, value = 0, gradient = 0, slope = 0, parameters = alpha)
  }
  result <- search(
    evaluate_line = evaluate_line,
    initial_point = list(
      alpha = 0,
      value = 1,
      gradient = -1,
      slope = -1,
      parameters = 0
    ),
    initial_alpha = 1,
    remaining_function_evaluations = 1,
    remaining_gradient_evaluations = 1,
    remaining_combined_evaluations = 2,
    search_direction = 3
  )

  expect_identical(
    names(result),
    c(
      "line_point",
      "function_evaluations",
      "gradient_evaluations",
      "outcome",
      "termination_reason"
    )
  )
  expect_identical(
    names(result$line_point),
    c("alpha", "value", "gradient", "slope", "parameters")
  )
  expect_equal(result$line_point$alpha, 1)
  expect_equal(result$function_evaluations, 1)
  expect_equal(result$gradient_evaluations, 1)
  expect_identical(result$outcome, "wolfe")
  expect_equal(observed$initial_point$alpha, 0)
  expect_equal(observed$initial_alpha, 1)
  expect_equal(observed$search_direction, 3)
  expect_identical(observed$method_policy, list(method = "test"))
  expect_identical(result$termination_reason, "wolfe")
})

test_that("the Wolfe wrapper scales sub-epsilon nonzero directions", {
  evaluated_parameters <- numeric()
  fg <- list(
    fn = function(parameters) {
      evaluated_parameters <<- c(evaluated_parameters, parameters)
      parameters
    },
    gr = function(parameters) 1
  )
  opt <- make_mize(
    method = "SD",
    line_search = "More-Thuente",
    par = 0,
    fg = fg
  )
  opt$cache <- list(
    fn_curr = 0,
    fn_curr_iter = 1,
    gr_curr = 1,
    gr_curr_iter = 1
  )

  direction <- -.Machine$double.eps / 2
  previous_alpha <- 2
  previous_slope <- -1
  expected_alpha <- previous_alpha * previous_slope / direction
  stage <- opt$stages$gradient_descent
  stage$direction$value <- direction
  backend_called <- FALSE
  step_size <- line_search(
    search_line = function(evaluate_line, initial_alpha, ...) {
      backend_called <<- TRUE
      list(
        line_point = evaluate_line(initial_alpha),
        function_evaluations = 1L,
        gradient_evaluations = 1L,
        outcome = "wolfe",
        termination_reason = "wolfe"
      )
    },
    name = "test",
    initializer = "slope ratio"
  )
  step_size$value <- previous_alpha
  step_size$previous_slope <- previous_slope

  result <- step_size$calculate(
    opt,
    stage,
    step_size,
    par = 0,
    fg = fg,
    iter = 1
  )

  expect_true(backend_called)
  expect_identical(evaluated_parameters, -2)
  expect_equal(
    c(result$opt$counts$fn, result$opt$counts$gr),
    c(1, 1)
  )
  expect_identical(result$sub_stage$value, expected_alpha)
})

test_that("L-BFGS tries one after a tie only without objective tolerances", {
  # Both 1 and 1/2 have the same rounded loss. A unit step from 1/2
  # reaches zero, the minimizer of the underlying quadratic.
  fit <- function(..., offset = 2^53, step0 = 0.5) {
    mize(
      1,
      list(fn = function(x) offset + x^2 / 2, gr = identity),
      step0 = step0,
      max_iter = 2,
      store_progress = TRUE,
      ...
    )
  }
  hit <- fit(abs_tol = NULL, ginf_tol = 0, max_fg = 6)
  expect_identical(hit$terminate$what, "ginf_tol")
  expect_equal(hit$par, 0)
  expect_equal(hit$progress$alpha_init[-1], c(0.5, 1))
  expect_equal(hit$progress$alpha[-1], c(0.5, 1))
  expect_equal(c(hit$nf, hit$ng), c(3, 3))
  short <- fit(abs_tol = NULL, max_fg = 5)
  expect_identical(short$terminate$what, "max_fg")
  expect_equal(c(short$nf, short$ng), c(2, 2))

  next_trial <- function(...) fit(...)$progress$alpha_init[3]
  eps <- .Machine$double.eps
  expect_identical(next_trial(), eps)
  expect_identical(next_trial(rel_tol = NULL), eps)
  expect_identical(next_trial(abs_tol = NULL, rel_tol = 0), eps)
  expect_identical(next_trial(abs_tol = NULL, step_next_init = "quad"), eps)
  expect_identical(next_trial(abs_tol = NULL, step_next_init = "previous"), 0.5)
  expect_identical(next_trial(abs_tol = NULL, step_next_init = 0.75), 0.75)
  expect_identical(next_trial(abs_tol = NULL, method = "BFGS"), eps)
  expect_identical(next_trial(abs_tol = NULL, line_search = "Schmidt"), eps)
  expect_identical(next_trial(abs_tol = NULL, ls_max_alpha_mult = 0.5), 0.25)
  capped <- fit(abs_tol = NULL, ls_max_alpha = 0.75)
  expect_identical(capped$progress$alpha_init[3], 1)
  expect_identical(capped$progress$alpha[3], 0.75)

  # A decrease of one representable increment still gives the usual
  # quadratic estimate from a drop of 1/4 and a slope of -9/16.
  near <- next_trial(abs_tol = NULL, offset = 2^50, step0 = 0.25)
  expect_equal(near, 1.01 * 8 / 9)
})

test_that("L-BFGS resumes quadratic interpolation after a visible decrease", {
  fg <- list(fn = function(x) 2^50 + x^4 / 2, gr = function(x) 2 * x^3)
  fit <- mize(
    1,
    fg,
    step0 = 0.03,
    abs_tol = NULL,
    try_newton_step = FALSE,
    max_iter = 3,
    store_progress = TRUE
  )
  p <- fit$progress
  expect_identical(p$f[2], fg$fn(1))
  expect_identical(p$alpha_init[3], 1)
  expect_lt(p$f[3], p$f[2])
  expect_equal(p$alpha_init[4], 2 * (p$f[3] - p$f[2]) / p$slope_init[4])
})

test_that("a saved L-BFGS search uses the tolerances set at initialization", {
  fg <- list(fn = function(x) 2^53 + x^2 / 2, gr = identity)
  opt <- make_mize(step0 = 0.5, abs_tol = 1e-8)
  opt <- mize_init(opt, 1, fg, abs_tol = NULL)
  first <- mize_step(opt, 1, fg)
  saved <- unserialize(serialize(first, NULL))
  second <- mize_step(saved$opt, saved$par, fg)
  expect_identical(second$opt$last_step$alpha_init, 1)
  expect_equal(second$par, 0)

  opt <- mize_init(second$opt, 1, fg, rel_tol = 1e-8)
  first <- mize_step(opt, 1, fg)
  second <- mize_step(first$opt, first$par, fg)
  expect_identical(first$opt$last_step$alpha_init, 0.5)
  expect_identical(second$opt$last_step$alpha_init, .Machine$double.eps)
})

test_that("previous reuses the selected Wolfe multiplier without a probe", {
  x <- c(2, 1)
  fg <- list(
    fn = function(x) {
      trials <<- c(trials, list(x))
      sum(x^2) / 2
    },
    gr = identity
  )
  for (search in c("More-Thuente", "Hager-Zhang", "Rasmussen", "Schmidt")) {
    trials <- list()
    opt <- make_mize(
      "SD",
      line_search = search,
      step0 = 2,
      step_next_init = "previous",
      par = x,
      fg = fg
    )
    # Both lines have their minimum at alpha = 1/2. Any accepted multiplier
    # on the first line also works on the second, where it moves half as far.
    first <- mize_step(opt, x, fg, direction = c(-4, 0))
    alpha <- first$opt$last_step$alpha
    expect_gt(alpha, 0)
    expect_lt(alpha, 2)
    saved <- unserialize(serialize(first, NULL))
    trials <- list()
    direction <- c(0, -2)
    second <- mize_step(saved$opt, saved$par, fg, direction = direction)
    expect_equal(trials, list(first$par + alpha * direction), info = search)
    expect_equal(second$opt$last_step$alpha_init, alpha)
    expect_equal(c(second$nf - first$nf, second$ng - first$ng), c(1, 1))
  }
})

test_that("previous respects the multiplier limit and Armijo callback budget", {
  fit <- mize(
    1,
    list(fn = function(x) x^2 / 2, gr = identity),
    method = "SD",
    line_search = "Armijo",
    step0 = 3,
    step_down = 0.5,
    step_next_init = "previous",
    ls_max_alpha_mult = 0.5,
    max_fn = 4,
    store_progress = TRUE
  )
  # Backtrack from 3 to 1.5, then cap the next proposal at half of 1.5.
  expect_equal(fit$progress$alpha_init[-1], c(3, 0.75))
  expect_equal(fit$progress$alpha[-1], c(1.5, 0.75))
  expect_equal(fit$last_par, -0.125)
  expect_identical(fit$terminate$what, "max_fn")
})

test_that("named line-search initializers ignore a zero selected step", {
  fg <- list(
    fn = function(parameters) sum(parameters^2),
    gr = function(parameters) 2 * parameters
  )
  opt <- make_mize(
    method = "SD",
    line_search = "More-Thuente",
    par = 1,
    fg = fg
  )
  opt$cache <- list(
    fn_curr = 1,
    fn_curr_iter = 1,
    gr_curr = 2,
    gr_curr_iter = 1
  )
  stage <- opt$stages$gradient_descent
  stage$direction$value <- -2

  for (initializer in c("slope ratio", "quadratic", "hz", "previous")) {
    for (max_alpha_mult in c(Inf, 2)) {
      observed_alpha <- NULL
      search <- line_search(
        search_line = function(evaluate_line, initial_alpha, ...) {
          observed_alpha <<- initial_alpha
          list(
            line_point = evaluate_line(initial_alpha),
            function_evaluations = 1L,
            gradient_evaluations = 1L,
            outcome = "wolfe",
            termination_reason = "wolfe"
          )
        },
        name = "test",
        initializer = initializer,
        initial_step_length = 0.25,
        max_alpha_mult = max_alpha_mult
      )
      search$value <- 0
      search$previous_slope <- -8
      search$previous_value <- 2

      result <- search$calculate(
        opt,
        stage,
        search,
        par = 1,
        fg = fg,
        iter = 1
      )
      info <- paste(initializer, max_alpha_mult)

      expect_identical(observed_alpha, 0.25, info = info)
      expect_identical(result$sub_stage$alpha_init, 0.25, info = info)
      # Hager-Zhang's extra function evaluation is unnecessary without a previous nonzero step.
      expect_identical(result$sub_stage$ls_nf, 1L, info = info)
    }
  }
})

test_that("numeric line-search initialization keeps its value after a zero step", {
  fg <- list(
    fn = function(parameters) sum(parameters^2),
    gr = function(parameters) 2 * parameters
  )
  opt <- make_mize(
    method = "SD",
    line_search = "More-Thuente",
    par = 1,
    fg = fg
  )
  opt$cache <- list(
    fn_curr = 1,
    fn_curr_iter = 1,
    gr_curr = 2,
    gr_curr_iter = 1
  )
  stage <- opt$stages$gradient_descent
  stage$direction$value <- -2

  calculate_alpha <- function(previous_alpha, initializer, max_alpha_mult) {
    observed_alpha <- NULL
    search <- line_search(
      search_line = function(evaluate_line, initial_alpha, ...) {
        observed_alpha <<- initial_alpha
        list(
          line_point = evaluate_line(initial_alpha),
          function_evaluations = 1L,
          gradient_evaluations = 1L,
          outcome = "wolfe",
          termination_reason = "wolfe"
        )
      },
      name = "test",
      initializer = initializer,
      initial_step_length = 0.25,
      max_alpha_mult = max_alpha_mult
    )
    search$value <- previous_alpha
    search$calculate(opt, stage, search, par = 1, fg = fg, iter = 1)
    observed_alpha
  }

  expect_identical(calculate_alpha(0, 0.75, Inf), 0.75)
  expect_identical(calculate_alpha(0, 0.75, 2), 0.75)
  expect_identical(calculate_alpha(0.5, 10, 2), 1)
})

test_that("backtracking reinitializes when momentum moves after a failed search", {
  hessian <- diag(c(1, 2))
  fg <- list(
    fn = function(x) drop(0.5 * crossprod(x, hessian %*% x)),
    gr = function(x) as.vector(hessian %*% x)
  )
  step0 <- 1 / sqrt(10)

  result <- mize(
    par = rep(sqrt(8), 2),
    fg = fg,
    method = "MOM",
    line_search = "backtracking",
    step0 = step0,
    step_next_init = "slope ratio",
    step_down = 0.5,
    mom_schedule = 0.9,
    ls_max_fn = 1,
    max_iter = 3,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL,
    ginf_tol = NULL,
    step_tol = NULL,
    store_progress = TRUE
  )

  expect_identical(result$progress$ls_outcome[[3L]], "no_step")
  expect_identical(result$progress$alpha[[3L]], 0)
  expect_true(result$progress$step[[3L]] > 0)
  expect_identical(result$progress$alpha_init[[4L]], step0)
  expect_identical(result$progress$ls_outcome[[4L]], "armijo")
})

test_that("line-search backends share one explicit callable protocol", {
  expected <- c(
    "evaluate_line",
    "initial_point",
    "initial_alpha",
    "remaining_function_evaluations",
    "remaining_gradient_evaluations",
    "remaining_combined_evaluations",
    "search_direction"
  )
  searches <- list(
    more_thuente = make_wolfe_line_search(
      core = run_more_thuente_search,
      armijo_constant = 0.05,
      curvature_constant = 0.1,
      method_policy = make_more_thuente_policy()
    ),
    rasmussen = make_rasmussen_wolfe_search(0.05, 0.1),
    schmidt = make_schmidt_wolfe_search(0.05, 0.1),
    hager_zhang = make_hager_zhang_search(0.05, 0.1),
    schmidt_armijo = make_schmidt_armijo_search(armijo_constant = 0.05)
  )

  for (name in names(searches)) {
    expect_identical(names(formals(searches[[name]])), expected, info = name)
  }
})

test_that("line parameter projection uses exact numeric identity", {
  unnamed <- c(1, 0)
  named <- c(first = 1, second = -0)

  expect_equal(project_line_parameters(c(1, 2), 0.5, c(-2, 4)), c(0, 4))
  expect_true(line_parameters_have_same_values(unnamed, named))
  expect_true(line_parameters_have_same_values(c(0, -0), c(-0, 0)))
  expect_false(line_parameters_have_same_values(c(1, 2), c(1, 2, 3)))
  expect_false(line_parameters_have_same_values(c(1, 2), c(1, Inf)))
})

test_that("bracket admission reconstructs a truthful colliding point", {
  direction <- -2^-53
  initial_point <- list(
    alpha = 0,
    value = 1,
    gradient = -0.5 / direction,
    slope = -0.5,
    parameters = 1
  )
  lower_point <- list(
    alpha = 1,
    value = 0.9,
    gradient = -0.4 / direction,
    slope = -0.4,
    parameters = project_line_parameters(1, 1, direction)
  )
  upper_point <- list(
    alpha = 2,
    value = 0.8,
    gradient = 0,
    slope = 0,
    parameters = project_line_parameters(1, 2, direction)
  )
  conditions <- make_line_condition_policy(0.25, 0.5)

  expect_false(conditions$wolfe(initial_point, upper_point))
  admission <- admit_bracketed_line_alpha(
    alpha = 1.5,
    first_endpoint = lower_point,
    second_endpoint = upper_point,
    initial_parameters = 1,
    search_direction = direction
  )

  expect_identical(admission$status, "collision")
  expect_identical(admission$matching_endpoint, "second")
  expect_equal(admission$condition_point$alpha, 1.5)
  expect_equal(admission$condition_point$parameters, upper_point$parameters)
  expect_equal(admission$condition_point$value, upper_point$value)
  expect_equal(admission$condition_point$gradient, upper_point$gradient)
  expect_equal(admission$condition_point$slope, upper_point$slope)
  expect_true(conditions$wolfe(initial_point, admission$condition_point))
  expect_null(admission$replacement)
  expect_null(find_novel_bracketed_line_parameters(
    lower_point,
    upper_point,
    1,
    direction
  ))
})

test_that("bracket admission finds a third realized parameter vector", {
  direction <- -2^-52
  lower_point <- list(
    alpha = 0,
    value = 1,
    gradient = -1 / direction,
    slope = -1,
    parameters = 1
  )
  upper_point <- list(
    alpha = 2,
    value = 2,
    gradient = 1 / direction,
    slope = 1,
    parameters = project_line_parameters(1, 2, direction)
  )

  admission <- admit_bracketed_line_alpha(
    alpha = 0.25,
    first_endpoint = lower_point,
    second_endpoint = upper_point,
    initial_parameters = 1,
    search_direction = direction
  )
  replacement <- find_novel_bracketed_line_parameters(
    lower_point,
    upper_point,
    1,
    direction
  )

  expect_identical(admission$status, "collision")
  expect_equal(replacement$alpha, 1)
  expect_false(line_parameters_have_same_values(
    replacement$parameters,
    lower_point$parameters
  ))
  expect_false(line_parameters_have_same_values(
    replacement$parameters,
    upper_point$parameters
  ))
})

test_that("a novel parameter vector remains evaluable at an equal objective", {
  initial_parameters <- 1
  search_direction <- -2^-52
  initial_point <- list(
    alpha = 0,
    value = 1,
    gradient = -1 / search_direction,
    slope = -1,
    parameters = initial_parameters
  )
  upper_point <- list(
    alpha = 2,
    value = 1,
    gradient = 1 / search_direction,
    slope = 1,
    parameters = project_line_parameters(
      initial_parameters,
      2,
      search_direction
    )
  )
  callback_parameters <- numeric()
  evaluator <- make_line_evaluator(
    function(alpha, calc_gradient = TRUE) {
      parameters <- project_line_parameters(
        initial_parameters,
        alpha,
        search_direction
      )
      callback_parameters <<- c(callback_parameters, parameters)
      list(
        alpha = alpha,
        value = 1,
        gradient = 0,
        slope = 0,
        parameters = parameters
      )
    },
    initial_point = initial_point,
    max_evaluations = 1
  )

  recovery <- recover_bracketed_line_point(
    evaluator = evaluator,
    alpha = 1,
    min_alpha = 0,
    first_endpoint = initial_point,
    second_endpoint = upper_point,
    initial_point = initial_point,
    condition_policy = make_line_condition_policy(0.1, 0.5),
    search_direction = search_direction,
    max_evaluations = 1
  )

  expect_true(recovery$succeeded)
  expect_false(recovery$accepted)
  expect_identical(evaluator$state$evaluation_count, 1L)
  expect_equal(callback_parameters, recovery$line_point$parameters)
  expect_equal(recovery$line_point$value, initial_point$value)
})

test_that("bracketed nonfinite recovery neither repeats nor changes its reason", {
  initial_parameters <- 1
  search_direction <- -2^-52
  initial_point <- list(
    alpha = 0,
    value = 1,
    gradient = -1 / search_direction,
    slope = -1,
    parameters = initial_parameters
  )
  upper_point <- list(
    alpha = 4,
    value = 2,
    gradient = 1 / search_direction,
    slope = 1,
    parameters = project_line_parameters(
      initial_parameters,
      4,
      search_direction
    )
  )
  callback_parameters <- numeric()
  evaluator <- make_line_evaluator(
    function(alpha, calc_gradient = TRUE) {
      parameters <- project_line_parameters(
        initial_parameters,
        alpha,
        search_direction
      )
      callback_parameters <<- c(callback_parameters, parameters)
      list(
        alpha = alpha,
        value = Inf,
        gradient = Inf,
        slope = Inf,
        parameters = parameters
      )
    },
    initial_point = initial_point,
    max_evaluations = Inf
  )

  recovery <- recover_bracketed_line_point(
    evaluator = evaluator,
    alpha = 0.7,
    min_alpha = 0,
    first_endpoint = initial_point,
    second_endpoint = upper_point,
    initial_point = initial_point,
    condition_policy = make_line_condition_policy(0.1, 0.5),
    search_direction = search_direction,
    max_evaluations = Inf
  )

  expect_false(recovery$succeeded)
  expect_null(recovery$termination_reason)
  expect_equal(
    callback_parameters,
    project_line_parameters(initial_parameters, 0.7, search_direction)
  )
})

test_that("bracket admission preserves legacy behavior for inconsistent maps", {
  initial_parameters <- 1
  direction <- -2^-53
  lower_point <- list(
    alpha = 0,
    value = 1,
    gradient = 1,
    slope = -1,
    parameters = initial_parameters
  )
  inconsistent_upper <- list(
    alpha = 2,
    value = 2,
    gradient = 1,
    slope = 1,
    parameters = 123
  )

  cases <- list(
    inconsistent_endpoint = list(
      parameters = initial_parameters,
      direction = direction,
      endpoint = inconsistent_upper
    ),
    missing_direction = list(
      parameters = initial_parameters,
      direction = NULL,
      endpoint = lower_point
    ),
    nonfinite_parameters = list(
      parameters = Inf,
      direction = direction,
      endpoint = inconsistent_upper
    )
  )

  for (case_name in names(cases)) {
    case <- cases[[case_name]]
    admission <- admit_bracketed_line_alpha(
      alpha = 1,
      first_endpoint = lower_point,
      second_endpoint = case$endpoint,
      initial_parameters = case$parameters,
      search_direction = case$direction
    )
    expect_identical(admission$status, "unchecked", info = case_name)
  }
})

test_that("bracketed retries share the original evaluation allowance", {
  point <- function(alpha, value) {
    list(
      alpha = alpha,
      parameters = alpha,
      value = value,
      gradient = -1,
      slope = -1
    )
  }
  origin <- point(0, 1)
  trials <- numeric()
  evaluator <- make_line_evaluator(
    function(alpha, calc_gradient) {
      trials <<- c(trials, alpha)
      point(alpha, if (alpha > 1) Inf else 0)
    },
    origin,
    max_evaluations = 4,
    search_direction = 1
  )
  recover <- function(limit) {
    recover_bracketed_line_point(
      evaluator,
      alpha = 2,
      min_alpha = 0,
      first_endpoint = origin,
      second_endpoint = point(4, 2),
      initial_point = origin,
      condition_policy = make_line_condition_policy(0.1, 0.5),
      search_direction = 1,
      max_evaluations = limit
    )
  }
  expect_false(recover(0)$succeeded)
  expect_length(trials, 0)
  expect_false(recover(1)$succeeded)
  expect_identical(trials, 2)
  expect_true(recover(2)$succeeded)
  expect_identical(trials, c(2, 2, 1))
  expect_identical(evaluator$state$evaluation_count, 3L)
})

test_that("the fast admission path falls back for nonconformable endpoints", {
  initial_parameters <- c(1, 2)
  search_direction <- c(-0.25, 0)
  initial_point <- list(
    alpha = 0,
    value = 1,
    gradient = c(1, 0),
    slope = -0.25,
    parameters = initial_parameters
  )
  inconsistent_endpoint <- list(
    alpha = 2,
    value = 2,
    gradient = 0,
    slope = 0,
    parameters = 0.5
  )
  evaluator <- make_line_evaluator(
    function(alpha, calc_gradient = TRUE) {
      list(
        alpha = alpha,
        value = 0.5,
        gradient = c(0, 0),
        slope = 0,
        parameters = initial_parameters + alpha * search_direction
      )
    },
    initial_point = initial_point,
    max_evaluations = 1,
    search_direction = search_direction
  )

  recovery <- recover_bracketed_line_point(
    evaluator = evaluator,
    alpha = 1,
    min_alpha = 0,
    first_endpoint = initial_point,
    second_endpoint = inconsistent_endpoint,
    initial_point = initial_point,
    condition_policy = make_line_condition_policy(0.1, 0.5),
    search_direction = search_direction,
    max_evaluations = 1
  )

  expect_true(recovery$succeeded)
  expect_false(recovery$accepted)
  expect_equal(recovery$line_point$alpha, 1)
  expect_identical(evaluator$state$evaluation_count, 1L)
})
