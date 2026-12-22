# From the table in https://jlmelville.github.io/mize/nesterov.html
# Uses R code, but nothing from mize
test_that("classical momentum with constant step size", {
  res <- mize(
    rb0,
    rosenbrock_fg,
    method = "MOM",
    line_search = "constant",
    step0 = 0.001,
    mom_schedule = 0.95,
    max_iter = 5,
    store_progress = TRUE,
    use_init_mom = TRUE
  )

  expect_equal(
    res$progress$f,
    c(24.20, 5.35, 25.54, 22.49, 4.32, 18.83),
    tolerance = 1e-3
  )
})

# Use Nesterovized momentum (useful if method is e.g. DBD)
test_that("nesterov momentum with constant step size", {
  res <- mize(
    rb0,
    rosenbrock_fg,
    method = "MOM",
    line_search = "constant",
    step0 = 0.001,
    mom_type = "nesterov",
    mom_schedule = 0.95,
    max_iter = 5,
    store_progress = TRUE,
    use_init_mom = TRUE
  )

  expect_equal(
    res$progress$f,
    c(24.20, 34.96, 7.04, 5.02, 3.85, 3.75),
    tolerance = 1e-3
  )
})

# Use NAG method directly
test_that("NAG with constant step size", {
  res <- mize(
    rb0,
    rosenbrock_fg,
    method = "NAG",
    line_search = "constant",
    step0 = 0.001,
    mom_schedule = 0.95,
    max_iter = 5,
    store_progress = TRUE,
    use_init_mom = TRUE
  )

  expect_equal(
    res$progress$f,
    c(24.20, 34.96, 7.04, 5.02, 3.85, 3.75),
    tolerance = 1e-3
  )
})

test_that("classical momentum  using initial momentum should make no difference", {
  res <- mize(
    rb0,
    rosenbrock_fg,
    method = "MOM",
    line_search = "constant",
    step0 = 0.001,
    mom_schedule = 0.95,
    max_iter = 5,
    store_progress = TRUE,
    use_init_mom = FALSE
  )

  expect_equal(
    res$progress$f,
    c(24.20, 5.35, 25.54, 22.49, 4.32, 18.83),
    tolerance = 1e-3
  )
})

# Use Nesterovized momentum
test_that("nesterov momentum with constant step size force gradient descent first iteration", {
  res <- mize(
    rb0,
    rosenbrock_fg,
    method = "MOM",
    line_search = "constant",
    step0 = 0.001,
    mom_type = "nesterov",
    mom_schedule = 0.95,
    max_iter = 5,
    store_progress = TRUE,
    use_init_mom = FALSE
  )

  expect_equal(
    res$progress$f,
    c(24.20, 5.35, 5.26, 4.13, 4.10, 4.07),
    tolerance = 1e-3
  )
})

# Use NAG method directly
test_that("NAG with constant step size force gradient descent first iteration", {
  res <- mize(
    rb0,
    rosenbrock_fg,
    method = "NAG",
    line_search = "constant",
    step0 = 0.001,
    mom_schedule = 0.95,
    max_iter = 5,
    store_progress = TRUE,
    use_init_mom = FALSE
  )

  expect_equal(
    res$progress$f,
    c(24.20, 5.35, 5.26, 4.13, 4.10, 4.07),
    tolerance = 1e-3
  )
})

test_that("Nesterov-first summaries count every gradient callback", {
  calls <- 0
  fg <- list(
    fn = function(x) sum(x^2),
    gr = function(x) {
      calls <<- calls + 1
      2 * x
    }
  )
  opt <- make_opt(make_stages(
    momentum_stage(
      direction = momentum_direction(),
      step_size = constant_step_size(0.5)
    ),
    gradient_stage(
      direction = sd_direction(),
      step_size = constant_step_size(0.1)
    )
  ))
  opt <- mize_init(
    opt,
    c(1),
    fg,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL
  )

  first <- mize_step_summary(opt, c(1), fg, calc_gr = TRUE)
  second <- mize_step_summary(first$opt, c(1), fg, calc_gr = TRUE)

  expect_equal(calls, 2)
  expect_equal(first$ng, 1)
  expect_equal(second$ng, 2)
  expect_false(has_gr_curr(second$opt, 1))
})

test_that("weighted Nesterov damps each gradient using its own coefficient", {
  fg <- list(fn = function(x) x^2 / 2, gr = function(x) x)
  for (schedule in list(0.5, function(i) 0.1 * i)) {
    for (initial in c(FALSE, TRUE)) {
      x <- 1
      opt <- make_mize(
        "NAG",
        par = x,
        fg = fg,
        line_search = "constant",
        step0 = 0.125,
        mom_schedule = schedule,
        mom_linear_weight = TRUE,
        use_init_mom = initial
      )
      last_descent <- x
      for (i in 1:5) {
        mu <- if (is.function(schedule)) schedule(i) else schedule
        if (!initial && i == 1) {
          mu <- 0
        }
        descent <- x - (1 - mu) * 0.125 * x
        expected <- descent + mu * (descent - last_descent)
        step <- mize_step(opt, x, fg)
        expect_equal(step$par, expected)
        last_descent <- descent
        x <- step$par
        opt <- step$opt
      }
    }
  }
})

test_that("gradient restart resets Nesterov history and schedule", {
  fg <- list(fn = function(x) x^2 / 2, gr = function(x) x)
  for (weighted in c(FALSE, TRUE)) {
    x <- 1
    opt <- make_mize(
      "NAG",
      par = x,
      fg = fg,
      line_search = "constant",
      step0 = 0.8,
      mom_schedule = 0.9,
      mom_linear_weight = weighted,
      restart = "gr"
    )
    for (i in 1:12) {
      s <- mize_step(opt, x, fg)
      if (!s$opt$ok) {
        break
      }
      x <- s$par
      opt <- s$opt
    }
    expect_false(s$opt$ok)
    expect_equal(s$par, x)
    expect_equal(mize_step(s$opt, x, fg)$par, 0.2 * x)
  }
})

test_that("DBD with momentum uses full updates regardless of gradient smoothing", {
  fg <- list(fn = function(x) x^2 / 2, gr = function(x) x)
  rates <- function(weight, restart = NULL) {
    mize(
      1,
      fg,
      method = "DBD",
      mom_type = "nesterov",
      mom_schedule = 0.5,
      step0 = 1.2,
      max_iter = 3,
      dbd_weight = weight,
      restart = restart,
      store_progress = TRUE
    )$progress$alpha
  }
  expect_equal(rates(0.9), rates(0))
  expect_equal(rates(0.9), rates(1))
  expect_equal(rates(0.9), rates(0.9, "gr"))
  expect_equal(rates(0.9)[4], 0.726)
})

test_that("Nesterov repeats burn-in after a gradient restart", {
  fg <- list(fn = function(x) x^2 / 2, gr = function(x) x)
  for (schedule in c("convex", "strongly convex", "approximate")) {
    x <- 1
    opt <- make_mize(
      "NAG",
      par = x,
      fg = fg,
      line_search = "constant",
      step0 = 0.8,
      nest_burn_in = 4,
      nest_q = if (schedule == "strongly convex") 0.1 else 0,
      nest_convex_approx = schedule == "approximate",
      restart = "gr"
    )
    # The three schedules overshoot at different times.
    initial <- numeric(5)
    for (i in 1:30) {
      step <- mize_step(opt, x, fg)
      if (!step$opt$ok) {
        break
      }
      if (i <= 5) {
        initial[i] <- step$opt$last_step$mu
      }
      x <- step$par
      opt <- step$opt
    }
    expect_false(step$opt$ok)
    expect_identical(step$par, x)
    expect_equal(initial[1:4], numeric(4))
    expect_gt(initial[5], 0)

    # Resume from the rejected step and compare with uninterrupted stepping.
    direct <- step
    step$opt <- unserialize(serialize(step$opt, NULL))
    after <- numeric(5)
    for (i in seq_along(after)) {
      direct <- mize_step(direct$opt, direct$par, fg)
      step <- mize_step(step$opt, step$par, fg)
      expect_identical(step$par, direct$par)
      expect_identical(step$opt$counts, direct$opt$counts)
      after[i] <- step$opt$last_step$mu
    }
    expect_identical(after, initial, info = schedule)
  }
})
