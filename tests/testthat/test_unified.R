test_that("the endpoints reproduce classical and Nesterov runs", {
  fit <- function(...) {
    mize(
      rb0,
      rosenbrock_fg,
      method = "Momentum",
      line_search = "Hager-Zhang",
      mom_schedule = 0.9,
      restart = "fn",
      restart_wait = 1,
      max_iter = 20,
      store_progress = TRUE,
      ...
    )
  }
  for (weighted in c(FALSE, TRUE)) {
    for (lambda in 0:1) {
      type <- if (lambda == 0) "classical" else "nesterov"
      expect_identical(
        fit(
          mom_type = "unified",
          mom_lambda = lambda,
          mom_linear_weight = weighted
        ),
        fit(mom_type = type, mom_linear_weight = weighted)
      )
    }
  }
  expect_identical(fit(mom_type = "unified"), fit(mom_lambda = 0.5))
  expect_false(identical(fit(mom_lambda = 0.5)$last_par, fit()$last_par))
})

test_that("unified momentum corrects the actual successive gradient steps", {
  fg <- list(fn = function(x) sum(x^2) / 2, gr = function(x) x)
  for (weighted in c(FALSE, TRUE)) {
    x <- c(1, -2)
    v <- previous <- numeric(2)
    opt <- make_mize(
      "SD",
      par = x,
      fg = fg,
      mom_type = "unified",
      mom_lambda = 0.25,
      mom_schedule = function(i) i / 8,
      use_init_mom = TRUE,
      mom_linear_weight = weighted,
      line_search = "constant",
      step0 = 0.125
    )
    for (i in 1:5) {
      mu <- i / 8
      s <- -0.125 * x
      if (weighted) {
        s <- (1 - mu) * s
      }
      v <- mu * v + s + 0.25 * mu * (s - previous)
      previous <- s
      step <- mize_step(opt, x, fg)
      expect_equal(step$par, x + v)
      opt <- step$opt
      x <- step$par
    }
  }
})

test_that("the correction uses each line search's own step length", {
  fg <- list(
    fn = function(x) sum(c(1, 2) * x^2),
    gr = function(x) c(2, 4) * x
  )
  x <- c(1, 1)
  opt <- make_mize(
    "Momentum",
    par = x,
    fg = fg,
    mom_lambda = 0.5,
    mom_schedule = 0.9,
    line_search = "More-Thuente",
    step0 = 0.25
  )
  first <- mize_step(opt, x, fg)
  second <- mize_step(first$opt, first$par, fg)
  # The first step has zero momentum, so its full displacement is s1.
  s1 <- first$par - x
  s2 <- -second$opt$last_step$alpha * fg$gr(first$par)
  expect_false(first$opt$last_step$alpha == second$opt$last_step$alpha)
  expected <- first$par + s2 + 0.9 * s1 + 0.5 * 0.9 * (s2 - s1)
  expect_equal(second$par, expected)
})

test_that("unified momentum restores accepted history and resets it on restart", {
  fg <- list(fn = function(x) x^2 / 2, gr = function(x) x)
  opt <- make_mize(
    "Momentum",
    mom_lambda = 0.5,
    mom_schedule = 0.9,
    line_search = "constant",
    use_init_mom = TRUE,
    step0 = 0.6,
    restart = "fn",
    restart_wait = 1,
    par = 1,
    fg = fg
  )
  first <- mize_step(opt, 1, fg)
  expect_equal(first$par, 0.13)
  # The saved displacement makes the next proposal overshoot to -0.4961.
  saved <- unserialize(serialize(first$opt, NULL))
  second <- mize_step(saved, first$par, fg)
  expect_identical(second$opt$last_step$state, "restarted")
  expect_identical(second$par, first$par)
  third <- mize_step(second$opt, second$par, fg)
  # Nonzero initial momentum makes any stale history immediately visible.
  expect_equal(third$par, 0.13^2)
  expect_equal(third$opt$last_step$mu, 0.9)
})

test_that("a fixed correction weight requires a compatible momentum schedule", {
  for (bad in list(-0.1, 1.1, Inf, NA_real_, c(0, 1), TRUE, function(i) i)) {
    expect_error(make_mize("Momentum", mom_lambda = bad), "mom_lambda must be")
  }
  expect_error(make_mize("SD", mom_lambda = 0.5), "mom_schedule")
  expect_error(make_mize("NAG", mom_type = "unified"), "NAG")
  expect_error(
    mize(
      rb0,
      rosenbrock_fg,
      method = "MOM",
      mom_type = "classical",
      mom_lambda = 0.3
    ),
    "mom_lambda"
  )
})
