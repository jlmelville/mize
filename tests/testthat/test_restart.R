restart_quadratic <- function() {
  list(
    fn = function(x) {
      sum(x^2)
    },
    gr = function(x) {
      2 * x
    }
  )
}

test_that("speed adaptive restart rolls back and resets momentum state", {
  fg <- restart_quadratic()
  opt <- make_mize(
    method = "MOM",
    line_search = "constant",
    step0 = 0.1,
    mom_schedule = 0.5,
    restart = "speed",
    restart_wait = 1,
    par = c(1),
    fg = fg,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL
  )

  par <- c(1)
  first <- mize_step(opt, par, fg)
  second <- mize_step(first$opt, first$par, fg)
  third <- mize_step(second$opt, second$par, fg)
  fourth <- mize_step(third$opt, third$par, fg)

  expect_equal(first$par, 0.8)
  expect_equal(first$opt$cache$update_old, -0.2)
  expect_true(first$opt$ok)

  expect_equal(second$par, 0.54)
  expect_equal(second$opt$cache$update_old, -0.26)
  expect_true(second$opt$ok)

  expect_equal(third$par, second$par)
  expect_false(third$opt$ok)
  expect_equal(third$opt$restart_at, 3)
  expect_equal(third$opt$cache$update_old, 0)

  expect_equal(fourth$par, 0.432)
  expect_true(fourth$opt$ok)
  expect_equal(fourth$opt$restart_at, 3)
  expect_equal(fourth$opt$cache$update_old, -0.108)
})

test_that("quadratic initialization reuses step0 after a momentum rollback", {
  fg <- list(
    fn = function(x) x[1]^2 + 2 * x[2]^2,
    gr = function(x) c(2 * x[1], 4 * x[2])
  )
  par <- c(1, 1)
  opt <- make_mize(
    method = "Momentum",
    mom_schedule = 0.9,
    restart = "fn",
    line_search = "More-Thuente",
    step0 = 0.25,
    step_next_init = "quadratic",
    par = par,
    fg = fg
  )

  first <- mize_step(opt, par, fg)
  second <- mize_step(first$opt, first$par, fg)
  expect_equal(first$par, c(0.5, 0))
  # The first move reduced the objective from 3 to 0.25 with next slope -1.
  expect_equal(second$opt$last_step$alpha_init, 5.5)
  expect_identical(second$opt$last_step$state, "restarted")
  expect_equal(second$par, first$par)

  third <- mize_step(second$opt, second$par, fg)
  expect_identical(third$opt$last_step$alpha_init, 0.25)
  expect_equal(third$par, c(0, 0))
})

test_that("previous discards the multiplier from a rolled-back move", {
  fg <- restart_quadratic()
  opt <- make_mize(
    "Momentum",
    mom_schedule = 0.9,
    restart = "fn",
    line_search = "Armijo",
    step0 = 1.5,
    step_down = 0.5,
    step_next_init = "previous",
    par = 1,
    fg = fg
  )
  first <- mize_step(opt, 1, fg)
  second <- mize_step(first$opt, first$par, fg)
  expect_equal(second$opt$last_step$alpha, 0.75)
  expect_identical(second$opt$last_step$state, "restarted")
  expect_equal(second$par, first$par)

  third <- mize_step(second$opt, second$par, fg)
  expect_equal(third$opt$last_step$alpha_init, 1.5)
})

test_that("function restart safely rejects a non-finite candidate objective", {
  function_calls <- 0L
  fg <- list(
    fn = function(x) {
      function_calls <<- function_calls + 1L
      if (function_calls >= 2L) NaN else sum(x^2)
    },
    gr = function(x) 2 * x
  )
  par <- c(1, -1)
  opt <- make_mize(
    method = "MOM",
    line_search = "constant",
    step0 = 0.1,
    mom_schedule = 0.5,
    restart = "fn",
    restart_wait = 1,
    par = par,
    fg = fg,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL,
    ginf_tol = NULL,
    step_tol = NULL
  )

  result <- mize_step(opt, par, fg)

  expect_equal(function_calls, 2L)
  expect_equal(result$par, par)
  expect_equal(result$f, sum(par^2))
  expect_false(result$opt$ok)
  expect_equal(result$opt$restart_at, 1)
  expect_false(result$opt$is_terminated)
  expect_equal(result$opt$cache$update_old, rep(0, length(par)))
})

test_that("reinitialization resets BFGS history and preserves lifetime counts", {
  fg <- restart_quadratic()
  opt <- make_mize(
    method = "BFGS",
    line_search = "constant",
    step0 = 0.1,
    par = c(1),
    fg = fg,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL
  )

  first <- mize_step(opt, c(1), fg)
  second <- mize_step(first$opt, first$par, fg)
  expect_false(isTRUE(all.equal(
    second$opt$stages$gradient_descent$direction$hm,
    matrix(1)
  )))

  counts <- second$opt$counts
  opt <- mize_init(second$opt, c(1), fg)

  expect_equal(opt$counts, counts)
  expect_equal(opt$stages$gradient_descent$direction$hm, matrix(1))
})

test_that("restart_wait skips exactly the requested number of validations", {
  fg <- restart_quadratic()
  opt <- make_mize(
    "Momentum",
    line_search = "constant",
    step0 = 1.5,
    mom_schedule = 0.5,
    restart = "fn",
    restart_wait = 1,
    par = 1,
    fg = fg
  )

  # Each gradient step alone doubles the distance from the minimum.
  # Veto the first proposal, allow one step, then resume validation.
  first <- mize_step(opt, 1, fg)
  second <- mize_step(first$opt, first$par, fg)
  third <- mize_step(second$opt, second$par, fg)
  expect_equal(c(first$par, second$par, third$par), c(1, -2, -2))
})

test_that("reinitialization clears adaptive restart timing", {
  fg <- restart_quadratic()
  opt <- make_mize(
    method = "MOM",
    line_search = "constant",
    step0 = 0.1,
    mom_schedule = 0.5,
    restart = "speed",
    restart_wait = 1,
    par = c(1),
    fg = fg,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL
  )

  first <- mize_step(opt, c(1), fg)
  second <- mize_step(first$opt, first$par, fg)
  third <- mize_step(second$opt, second$par, fg)
  expect_equal(third$opt$restart_at, 3)

  opt <- mize_init(third$opt, c(1), fg)

  expect_null(opt$restart_at)
  expect_equal(opt$cache$update_old, 0)
  expect_equal(opt$stages$momentum$step_size$t, 1)
})

test_that("reinitialized specialized methods match a fresh first transition", {
  fg <- restart_quadratic()
  par <- c(1, -1)
  configurations <- list(
    DBD = list(method = "DBD", step0 = 0.1),
    MOM = list(
      method = "MOM",
      line_search = "constant",
      step0 = 0.1,
      mom_schedule = 0.5
    ),
    NAG = list(
      method = "NAG",
      line_search = "constant",
      step0 = 0.1
    )
  )

  for (configuration_name in names(configurations)) {
    args <- c(
      configurations[[configuration_name]],
      list(
        par = par,
        fg = fg,
        abs_tol = NULL,
        rel_tol = NULL,
        grad_tol = NULL,
        ginf_tol = NULL,
        step_tol = NULL
      )
    )
    opt <- do.call(make_mize, args)
    first <- mize_step(opt, par, fg)
    second <- mize_step(first$opt, first$par, fg)

    counts_before <- second$opt$counts
    reinitialized <- mize_init(second$opt, par, fg)
    fresh <- do.call(make_mize, args)
    reinitialized_step <- mize_step(reinitialized, par, fg)
    fresh_step <- mize_step(fresh, par, fg)

    expect_equal(
      reinitialized_step$par,
      fresh_step$par,
      info = configuration_name
    )
    expect_equal(
      reinitialized_step$opt$stages,
      fresh_step$opt$stages,
      info = configuration_name
    )
    expect_equal(
      reinitialized_step$opt$counts$gr - counts_before$gr,
      fresh_step$opt$counts$gr,
      info = configuration_name
    )
  }
})
