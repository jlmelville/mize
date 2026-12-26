test_that("unit scales leave the fit alone and invalid scales fail before callbacks", {
  fg <- list(fn = function(x) sum(x^2), gr = function(x) 2 * x)
  x <- c(a = 1, b = -1)
  ordinary <- mize(x, fg, store_progress = TRUE)
  expect_identical(
    mize(x, fg, parscale = c(a = 1, b = 1), fnscale = 1, store_progress = TRUE),
    ordinary
  )
  expect_false("scaling" %in% names(ordinary))

  fail <- function(x) stop("unexpected evaluation")
  unused <- list(fn = fail, gr = fail)
  for (bad in list(0, -1, Inf, NA_real_, numeric(), matrix(1), "1")) {
    expect_error(mize(x, unused, parscale = bad), "parscale")
    expect_error(mize(x, unused, fnscale = bad), "fnscale")
  }
  expect_error(mize(x, unused, fnscale = c(1, 2)), "fnscale")
  expect_error(mize(x, unused, parscale = 1:3), "parscale")
  expect_error(mize(x, unused, parscale = c(b = 2, a = 1)), "in order")
})

test_that("scaling agrees with a manual change of variables through a joint search", {
  # f(d * u) / s = sum(u^2) / 2.
  d <- c(2, 0.5)
  s <- 8
  x <- c(4, -1)
  calls <- list()
  record <- function(type, par) {
    calls[[length(calls) + 1L]] <<- list(type, par)
  }
  fn <- function(x) x[1]^2 + 16 * x[2]^2
  gr <- function(x) c(2 * x[1], 32 * x[2])
  fg <- list(
    fn = function(x) {
      record("fn", x)
      fn(x)
    },
    gr = function(x) {
      record("gr", x)
      gr(x)
    },
    fg = function(x) {
      record("fg", x)
      list(fn = fn(x), gr = gr(x))
    }
  )
  fit <- function(x, fg, ...) {
    mize(
      x,
      fg,
      method = "L-BFGS",
      step0 = 0.5,
      grad_tol = 0,
      max_fg = 4,
      store_progress = TRUE,
      ...
    )
  }
  a <- fit(x, fg, parscale = d, fnscale = s)
  b <- fit(x / d, list(fn = function(u) sum(u^2) / 2, gr = identity))
  expect_equal(calls, list(list("fg", x), list("fg", x / 2)))
  expect_equal(c(a$nf, a$ng), c(2, 2))
  expect_equal(a$par, d * b$par)
  expect_equal(a$f, fn(a$par))
  expect_equal(a$best_f, a$f)
  expect_equal(a$best_par, a$par)
  expect_equal(a$g2n, sqrt(sum((gr(a$par) * d / s)^2)))
  expect_equal(a$terminate, b$terminate)
  b$progress$f <- b$progress$f * s
  expect_equal(a$progress, b$progress)
  expect_equal(a$scaling$parscale, d)
  expect_equal(a$scaling$fnscale, s)
})

test_that("fnscale overflow rejects a trial and spends its evaluation", {
  # From zero, the first trial at 8 has a finite penalty of 6.4e307.
  # Only the scaled objective overflows. Halving the step reaches the minimum.
  penalty <- 4e306
  trials <- numeric()
  fn <- function(x) {
    trials <<- c(trials, x)
    (x - 4)^2 / 2 + penalty * max(0, x - 4)^2
  }
  gr <- function(x) x - 4 + 2 * penalty * max(0, x - 4)
  fg <- list(fn = fn, gr = gr)
  fit <- function(search, limit = 2) {
    trials <<- numeric()
    mize(
      0,
      fg,
      method = "SD",
      line_search = search,
      step0 = 0.5,
      fnscale = 0.25,
      ls_max_fn = limit,
      max_iter = 1,
      store_progress = TRUE
    )
  }

  for (search in c("More-Thuente", "bold driver")) {
    result <- fit(search)
    expect_equal(trials, c(0, 8, 4))
    expect_equal(result$par, 4)
    expect_equal(result$nf, 3)
  }

  # With twice the penalty both outputs of the joint trial overflow on scaling.
  penalty <- 8e306
  joint <- numeric()
  fg$fg <- function(x) {
    joint <<- c(joint, x)
    list(fn = fn(x), gr = gr(x))
  }
  result <- fit("More-Thuente")
  expect_equal(trials, c(0, 8, 4))
  expect_equal(joint, c(8, 4))
  expect_equal(c(result$nf, result$ng), c(3, 3))
  expect_identical(result$progress$ls_outcome[2], "wolfe")

  limited <- fit("More-Thuente", 1)
  expect_equal(trials, c(0, 8))
  expect_equal(limited$par, 0)
  expect_equal(c(limited$nf, limited$ng), c(2, 2))
  expect_identical(limited$progress$ls_outcome[2], "no_step")
  expect_error(mize(8, fg, fnscale = 0.25), "scaling objective")
})

test_that("a zero budget does not acquire a loss during rescaling", {
  fail <- function(x) stop("unexpected evaluation")
  a <- mize(
    c(4, 8),
    list(fn = fail, gr = fail),
    max_fg = 0,
    parscale = 2,
    fnscale = 8
  )
  expect_equal(a$par, c(4, 8))
  expect_equal(a$scaling$parscale, c(2, 2))
  expect_false(any(c("f", "last_f", "best_f") %in% names(a)))
})

test_that("absolute loss and displacement tests use solver units", {
  # The first move changes x from 4 to 2, z from 1 to 0.5.
  # The original objective drops by 6 and the scaled objective by 0.375.
  fit <- function(abs_tol = NULL, step_tol = NULL, rel_tol = NULL) {
    mize(
      4,
      list(fn = function(x) x^2 / 2, gr = identity),
      method = "SD",
      line_search = "constant",
      step0 = 0.5,
      parscale = 4,
      fnscale = 16,
      rel_tol = rel_tol,
      abs_tol = abs_tol,
      progress_tol = NULL,
      step_tol = step_tol,
      store_progress = TRUE
    )
  }
  a <- fit(abs_tol = 0.5)
  expect_identical(a$terminate$what, "abs_tol")
  expect_equal(a$terminate$val, 0.375)
  expect_equal(a$progress$f, c(8, 2))
  expect_equal(a$progress$step, c(0, 0.5))
  b <- fit(step_tol = 0.75)
  expect_identical(b$terminate$what, "step_tol")
  expect_equal(b$terminate$val, 0.5)
  expect_equal(b$par, 2)
  # An independent relative test is unchanged by loss units.
  expect_equal(fit(rel_tol = 4)$terminate$val, 3)
})

test_that("a scaled terminal gradient and a restored point have distinct evidence", {
  # In this two-well example the longer second step goes uphill to a
  # stationary point in coordinate one. Coordinate two is still changing.
  d <- c(2, 1 / 32)
  s <- 4
  fg <- list(
    fn = function(x) {
      t <- x[1]
      t^2 * (t - 2)^2 + 0.1 * t^2 * (3 - t) + x[2]^2 / 2
    },
    gr = function(x) {
      t <- x[1]
      c(4 * t * (t - 1) * (t - 2) + 0.3 * t * (2 - t), x[2])
    }
  )
  x <- c(-0.5, 0.01)
  tol <- 1e-4
  fit <- mize(
    x,
    fg,
    parscale = d,
    fnscale = s,
    method = "SD",
    line_search = "armijo",
    nonmonotone_window = 2,
    step0 = -0.4 / fg$gr(x)[1],
    step_next_init = -2.1 / fg$gr(c(-0.1, 0))[1],
    ginf_tol = tol,
    max_gr = 3
  )
  expect_true(fit$converged)
  expect_identical(fit$terminate$what, "ginf_tol")
  expect_match(
    fit$message,
    "Stopped at iteration 2 and returned iteration 1.",
    fixed = TRUE
  )
  expect_equal(c(fit$iter, fit$best_iter), c(2, 1))
  expect_equal(fit$ng, 3)
  expect_equal(fit$f, fg$fn(fit$par))
  expect_equal(fit$last_f, fg$fn(fit$last_par))
  expect_lt(fit$f, fit$last_f)
  expect_equal(fit$terminate$val, max(abs(fg$gr(fit$last_par) * d / s)))
  expect_lte(fit$terminate$val, tol)
  expect_gt(max(abs(fg$gr(fit$last_par))), tol)
  expect_equal(fit$ginfn, max(abs(fg$gr(fit$par) * d / s)))
  expect_gt(fit$ginfn, tol)
})

test_that("scaled Newton directions and preconditioners use original callbacks", {
  h <- matrix(c(4, 1, 1, 2), 2)
  inv <- solve(h)
  x <- c(3, -1)
  fg <- list(fn = function(x) sum(x * (h %*% x)) / 2, gr = function(x) {
    drop(h %*% x)
  })
  run <- function(method, extra, pc = NULL) {
    mize(
      x,
      c(fg, extra),
      method = method,
      preconditioner = pc,
      line_search = "constant",
      step0 = 1,
      max_iter = 1,
      parscale = c(2, 0.5),
      fnscale = 4
    )
  }
  inverse <- function(par) {
    expect_equal(par, x)
    inv
  }
  expect_equal(run("Newton", list(hs = function(par) h))$last_par, c(0, 0))
  expect_equal(run("Newton", list(hi = inverse))$last_par, c(0, 0))
  expect_equal(run("CG", list(hi = inverse), "hi")$last_par, c(0, 0))
  expect_equal(run("CG", list(), inverse)$last_par, c(0, 0))

  product <- function(par, v) {
    expect_equal(par, x)
    expect_equal(v, -x)
    drop(h %*% v)
  }
  pc <- function(par) {
    expect_equal(par, x)
    function(v) drop(inv %*% v)
  }
  a <- run("TN", list(hvp = product), pc)
  expect_equal(a$last_par, c(0, 0))
  expect_equal(c(a$nhvp, a$nhi), c(1, 1))
})

test_that("scaling validates callback shapes before vector arithmetic", {
  fg <- list(fn = function(x) sum(x^2), gr = function(x) 1)
  fit <- function(fg) {
    mize(c(1, 2), fg, method = "L-BFGS", parscale = c(2, 3), max_iter = 1)
  }
  expect_error(fit(fg), "length")
  fg$gr <- function(x) 2 * x
  fg$fg <- function(x) list(fn = sum(x^2), gr = 1)
  expect_error(fit(fg), "length")
})

test_that("repeated Hessian blocks require repeated parameter scales", {
  fg <- list(fn = function(x) sum(x^2) / 2, gr = identity, hs = function(x) {
    diag(2)
  })
  step <- function(d) {
    mize(
      rep(1, 4),
      fg,
      method = "Newton",
      parscale = d,
      line_search = "constant",
      step0 = 1,
      max_iter = 1
    )
  }
  expect_equal(step(c(2, 0.5, 2, 0.5))$last_par, numeric(4))
  expect_error(step(c(2, 0.5, 1, 1)), "matching parscale blocks")
})

test_that("scaling guards against lost values without rejecting negligible tails", {
  unit <- .Machine$double.xmin * .Machine$double.eps
  skip_if(unit == 0, "Requires subnormal arithmetic")
  tiny <- function(x) exp(x - 705)
  fg <- list(fn = tiny, gr = tiny)
  expect_error(mize(0, fg, fnscale = 1e18), "scaling objective")
  fg$fn <- function(x) 1 + sum(tiny(x))
  expect_error(mize(0, fg, fnscale = 1e18, ginf_tol = 0), "scaling gradient")
  fg$gr <- function(x) c(1, unit)
  a <- mize(c(0, 0), fg, fnscale = 2, ginf_tol = 0.5)
  expect_equal(a$ginfn, 0.5)
  fg$gr <- function(x) c(1, 1e-300)
  expect_error(
    mize(c(0, 0), fg, parscale = c(1, 1e-307), fnscale = 1e-24, grad_tol = 0),
    "scaling gradient"
  )
})
