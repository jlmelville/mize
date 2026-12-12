spectral_fg <- list(
  fn = function(x) sum(c(1, 5) * x^2) / 2,
  gr = function(x) c(1, 5) * x
)

test_that("BB trials use the last two accepted endpoints", {
  x <- c(1, 1)
  # The first step has s = (-.1,-.5) and y = (-.1,-2.5).
  for (rule in c("BB1", "bb2", "BB-alt")) {
    o <- make_mize(
      "SD",
      par = x,
      fg = spectral_fg,
      line_search = "Armijo",
      step0 = .1,
      step_next_init = rule,
      step_down = .5
    )
    a <- mize_step(o, x, spectral_fg)
    b <- mize_step(a$opt, a$par, spectral_fg)
    expect_equal(
      mize_step_summary(b$opt, b$par, spectral_fg)$alpha_init,
      if (rule == "bb2") 126 / 626 else 26 / 126
    )
    expect_equal(c(b$nf, b$ng), c(3, 2))
    s <- b$par - a$par
    y <- spectral_fg$gr(b$par) - spectral_fg$gr(a$par)
    step3 <- mize_step(b$opt, b$par, spectral_fg)
    expect_equal(
      mize_step_summary(step3$opt, step3$par, spectral_fg)$alpha_init,
      if (rule == "BB1") sum(s * s) / sum(s * y) else sum(s * y) / sum(y * y)
    )
  }
})

test_that("only the realized displacement contributes to BB curvature", {
  fg <- list(fn = function(x) (x[1] - 1e16) + x[2]^2 / 2, gr = function(x) {
    c(1, x[2])
  })
  fit <- mize(
    c(1e16, 1),
    fg,
    method = "SD",
    line_search = "backtracking",
    step0 = .5,
    step_next_init = "BB1",
    step_down = .5,
    store_progress = TRUE,
    max_iter = 2
  )
  # The first component of the proposed update rounds away. Both s and y
  # are (0, -.5), so BB1 is 1. Using the proposal as s would give 2.
  expect_equal(fit$progress$alpha_init[-1], c(.5, 1))
  expect_equal(fit$last_par, c(1e16, 0))
})

test_that("bad curvature reuses step0 without consuming a BB turn", {
  # A linear segment followed by curvature in just the first coordinate.
  fg <- list(
    fn = function(x) min(1, x[1])^2 / 2 + max(0, x[1] - 1) + x[2],
    gr = function(x) c(min(1, x[1]), 1)
  )
  fit <- mize(
    c(1.2, 1),
    fg,
    method = "SD",
    step0 = .2,
    step_next_init = "BB-alt",
    line_search = "backtracking",
    step_down = .5,
    store_progress = TRUE,
    max_iter = 3
  )
  expect_equal(fit$progress$alpha_init[-1], c(.2, .2, 2))
  for (rule in c("bb1", "bb2")) {
    for (scale in c(1e-200, 1, 1e200)) {
      h <- list(s = c(scale, 0), g = c(0, 0))
      expect_equal(bb_alpha(h, 4 * h$s, rule), .25)
      expect_equal(bb_alpha(h, -h$s, rule), 0)
      expect_equal(bb_alpha(h, c(1e-12, 1) * scale, rule), 0)
      expect_equal(bb_alpha(h, c(Inf, 0), rule), 0)
    }
    expect_equal(bb_alpha(list(s = 1, g = 0), 1e-20, rule), 1e15)
    expect_equal(bb_alpha(list(s = 1, g = 0), 1e20, rule), 1e-15, tolerance = 0)
  }
})

test_that("Armijo uses the maximum of the last M points and forgets expired values", {
  fg <- list(fn = function(x) x^2 / 2, gr = identity)
  run <- function(window = 1, down = .5) {
    mize(
      1,
      fg,
      method = "SD",
      line_search = "a",
      step0 = .75,
      step_next_init = 2.5,
      step_down = down,
      nonmonotone_window = window,
      max_iter = 3,
      store_progress = TRUE
    )
  }
  expect_equal(run()$progress$alpha, c(0, .75, 1.25, 1.25))
  two <- run(2)
  expect_equal(two$progress$alpha, c(0, .75, 2.5, 1.25))
  expect_equal(two$progress$ls_nf[-1], c(1, 1, 2))
  for (down in list(.5, NULL)) {
    three <- run(3, down)
    expect_equal(three$progress$f, c(1, .25, -.375, .5625)^2 / 2)
    expect_equal(three$par, .25)
    expect_equal(three$last_par, .5625)
    expect_equal(three$progress$ls_ng[-1], rep(as.integer(is.null(down)), 3))
  }
})

test_that("quadratic initialization recovers after an uphill Armijo step", {
  fg <- list(fn = function(x) x^2 / 2, gr = identity)
  fit <- mize(
    1,
    fg,
    method = "SD",
    line_search = "armijo",
    step0 = .45,
    step_down = .5,
    nonmonotone_window = 2,
    max_iter = 3,
    store_progress = TRUE
  )
  # The second step is uphill. Extrapolating the change would give
  # a negative length, clipped to epsilon, and trip abs_tol.
  p <- fit$progress
  expect_gt(p$f[3], p$f[2])
  expect_equal(p$alpha_init[4], .45)
  expect_lt(p$f[4], p$f[2])
  expect_false(fit$converged)
})

test_that("a failed windowed search can only fall back to a true improvement", {
  fg <- list(fn = function(x) x^2 / 2, gr = identity)
  run <- function(first) {
    mize(
      1,
      fg,
      method = "SD",
      line_search = "armijo",
      step0 = first,
      step_next_init = 4.6,
      c1 = .5,
      step_down = .5,
      nonmonotone_window = 2,
      ls_max_fn = 1,
      store_progress = TRUE,
      max_iter = 2
    )
  }
  # f(-.9) is below the window maximum but fails sufficient decrease.
  fit <- run(.75)
  expect_equal(fit$progress$ls_outcome[-1], c("armijo", "no_step"))
  expect_equal(fit$last_par, .25)
  expect_equal(fit$nf, 3)
  expect_equal(run(1.9)$progress$ls_outcome[2], "improving_fallback")
})

test_that("spectral state is independent of summaries and resets on initialization", {
  x <- c(1, 1)
  for (search in c("backtracking", "AdGD")) {
    args <- list(
      par = x,
      fg = spectral_fg,
      method = "SD",
      step0 = .1,
      line_search = search
    )
    if (search == "backtracking") {
      args$step_next_init <- "bb-alt"
      args$nonmonotone_window <- 3
      args$step_down <- .5
    }
    o <- do.call(make_mize, args)
    result <- list(opt = o, par = x)
    for (i in 1:7) {
      before <- unserialize(serialize(result, NULL))
      result <- mize_step(result$opt, result$par, spectral_fg)
      copy <- mize_step(before$opt, before$par, spectral_fg)
      expect_identical(copy$par, result$par)
    }
    for (record in c(FALSE, TRUE)) {
      fit <- do.call(
        mize,
        c(
          args,
          list(
            max_iter = 7,
            store_progress = record,
            abs_tol = NULL,
            step_tol = NULL,
            check_conv_every = 3
          )
        )
      )
      expect_identical(fit$last_par, result$par)
    }
    reset <- mize_init(result$opt, x, spectral_fg)
    first <- mize_step(reset, x, spectral_fg)
    expect_equal(first$par, c(.9, .5))
    expect_equal(first$ng, result$ng + 1)
    limited <- do.call(mize, c(args, list(max_gr = 1, abs_tol = NULL)))
    expect_equal(limited$last_par, first$par)
    expect_equal(limited$ng, 1)
    expect_identical(limited$terminate$what, "max_gr")
  }
})

test_that("AdGD uses gradient variation then limits growth without evaluating f", {
  fg <- list(gr = function(x) c(1, 10) * x)
  x <- c(.1, 1)
  # Selecting one rule from a named vector preserves its name.
  rules <- c(adaptive = "AdGD", fixed = "Constant")
  opt <- make_mize(
    "sd",
    line_search = rules["adaptive"],
    step0 = .1,
    par = x,
    fg = fg
  )
  a <- mize_step(opt, x, fg)
  b <- mize_step(a$opt, a$par, fg)
  d <- mize_step(b$opt, b$par, fg)
  alpha <- .5 * sqrt((1 + .01^2) / (100 + .01^2))
  expect_equal(a$par, c(.09, 0))
  expect_equal(b$par, (1 - alpha) * a$par)
  expect_equal(d$par, (1 - alpha * sqrt(1 + alpha / .1)) * b$par)
  expect_equal(c(d$nf, d$ng), c(0, 3))

  for (gr in list(identity, function(x) -x, function(x) 1, function(x) 0)) {
    fg <- list(gr = gr)
    o <- mize_init(opt, 1, fg)
    a <- mize_step(o, 1, fg)
    b <- mize_step(a$opt, a$par, fg)
    alpha <- if (gr(a$par) == gr(1)) .1 else .5
    expect_equal(b$par, a$par - alpha * gr(a$par))
  }
})

test_that("unsupported spectral configurations fail at construction", {
  for (window in list(0, 1.5, Inf, NA, 2^32)) {
    expect_error(make_mize(nonmonotone_window = window), "nonmonotone_window")
  }
  expect_error(make_mize("SD", step_next_init = "BB1"), "backtracking")
  expect_error(
    make_mize("SD", line_search = "constant", nonmonotone_window = 2),
    "backtracking"
  )
  for (bad in list(
    list(method = "CG"),
    list(method = "DBD"),
    list(method = "SD", norm_direction = TRUE),
    list(method = "SD", mom_schedule = .5)
  )) {
    expect_error(do.call(make_mize, c(bad, list(line_search = "AdGD"))), "AdGD")
    expect_error(
      do.call(
        make_mize,
        c(bad, list(line_search = "armijo", step_next_init = "BB2"))
      ),
      "BB"
    )
  }
  expect_error(make_mize("SD", line_search = "AdGD"), "step0")
  expect_error(make_mize("SD", line_search = "AdGD", step0 = 0), "step0")
  expect_error(
    make_mize("SD", line_search = "AdGD", step_next_init = 1),
    "step_next_init"
  )
})
