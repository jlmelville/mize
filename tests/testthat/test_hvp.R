test_that("TN solves a quadratic with a supplied product and one gradient", {
  calls <- 0L
  x <- c(1, 2)
  fg <- list(
    fn = function(x) sum(x^2),
    gr = function(x) 2 * x,
    hvp = function(par, v) {
      calls <<- calls + 1L
      expect_equal(par, x)
      expect_equal(v, -2 * x)
      2 * v
    }
  )
  opt <- make_mize(
    method = "TN",
    line_search = "constant",
    step0 = 1,
    max_gr = 1
  )
  opt <- mize_init(opt, x, fg)
  step <- mize_step(opt, x, fg)
  expect_equal(step$par, c(0, 0))
  expect_equal(step$nhvp, 1)
  expect_equal(step$nhvp, calls)
  expect_equal(step$ng, 1)
  expect_equal(step$nh, 0)

  opt <- mize_init(step$opt, x, fg)
  expect_equal(mize_step_summary(opt, x, fg)$nhvp, 1)
})

test_that("the inner solve can use several products at one point", {
  x <- c(1, 0.25)
  weights <- c(1, 4)
  fg <- list(
    fn = function(par) sum(weights * par^2) / 2,
    gr = function(par) weights * par,
    hvp = function(par, v) weights * v
  )
  opt <- make_mize(method = "TN", line_search = "constant", step0 = 1)
  step <- mize_step(mize_init(opt, x, fg), x, fg)
  expect_equal(step$par, c(0, 0), tolerance = 1e-14)
  expect_equal(step$nhvp, 2)
  expect_equal(step$ng, 1)
})

test_that("previous TN directions use the current point for every product", {
  products <- list()
  fg <- list(
    fn = function(x) sum(x^2),
    gr = function(x) 2 * x,
    hvp = function(par, v) {
      products[[length(products) + 1L]] <<- list(par, v)
      2 * v
    }
  )
  x <- c(2, -1)
  fit <- mize(
    x,
    fg,
    method = "TN",
    tn_init = "previous",
    line_search = "constant",
    step0 = 0.5,
    max_iter = 2,
    store_progress = TRUE
  )
  expect_equal(fit$last_par, x / 4)
  expect_equal(products, list(list(x, -2 * x), list(x / 2, -x), list(x / 2, x)))
  expect_equal(fit$nhvp, length(products))
  expect_equal(fit$progress$nhvp, c(0, 1, 3))

  opt <- make_mize(
    method = "TN",
    tn_init = "previous",
    line_search = "constant",
    step0 = 0.5
  )
  opt <- mize_init(opt, x, fg)
  first <- mize_step(opt, x, fg)
  second <- mize_step(unserialize(serialize(first$opt, NULL)), first$par, fg)
  expect_equal(second$par, fit$last_par)
  expect_equal(second$nhvp, fit$nhvp)
  expect_equal(mize_step_summary(second$opt, second$par, fg)$nhvp, fit$nhvp)
})

test_that("TN keeps a previous direction that solves the new equation", {
  # At both x = 2 and x = 1 the Newton direction is -1. At x = 1
  # steepest descent would instead take us to -2.
  fg <- list(
    fn = function(x) x^4 / 4 - 2 * x^3 / 3 + 2 * x^2,
    gr = function(x) x^3 - 2 * x^2 + 4 * x,
    hvp = function(x, v) (3 * x^2 - 4 * x + 4) * v
  )
  fit <- mize(
    2,
    fg,
    method = "TN",
    tn_init = "previous",
    line_search = "constant",
    step0 = 1,
    max_iter = 2
  )
  expect_equal(fit$last_par, 0)
  expect_equal(fit$nhvp, 2)
})

test_that("a denied search retains product counts but no displacement", {
  fg <- list(
    fn = function(x) sum(x^2),
    gr = function(x) 2 * x,
    hvp = function(par, v) 2 * v
  )
  x <- c(-1, 2)
  opt <- make_mize(method = "TN", max_fn = 1)
  step <- mize_step(mize_init(opt, x, fg), x, fg)
  expect_equal(step$par, x)
  expect_equal(step$nhvp, 1)
  expect_equal(step$nf, 1)
  expect_equal(step$ng, 1)
  expect_identical(step$opt$last_step$ls_reason, "budget_exhausted")
})

test_that("only TN consumes an exact, well-formed product callback", {
  x <- c(1, -1)
  fg <- list(
    fn = function(x) sum(x^2),
    gr = function(x) 2 * x,
    hvp_extra = function(...) stop("partial match")
  )
  approx <- mize(x, fg, method = "TN", max_iter = 1)
  expect_equal(approx$nhvp, 0)
  fg$hvp <- 42
  expect_equal(mize(x, fg, max_iter = 1)$nhvp, 0)
  expect_error(mize(x, fg, method = "TN"), "fg\\$hvp must be a function")
  for (bad in list(1, c(TRUE, TRUE), matrix(1:2), c(1, NA_real_), c(1, Inf))) {
    fg$hvp <- function(par, v) bad
    expect_error(mize(x, fg, method = "TN"), "fg\\$hvp.*numeric vector")
  }
  fg$hvp <- function(...) stop("unused")
  expect_equal(mize(c(0, 0), fg, method = "TN", max_iter = 1)$nhvp, 0)
})

test_that("TN falls back before an overflowing first proposal reaches a search", {
  x <- c(0, 0)
  fg <- list(
    fn = function(x) 10 * x[1] + sum(x^4) + 5e-309 * sum(x^2),
    gr = function(x) c(10, 0) + 4 * x^3 + 1e-308 * x,
    hvp = function(x, v) (12 * x^2 + 1e-308) * v,
    hi = function(x) matrix(c(1, 1, 1, 2), 2)
  )
  # Alpha is finite, but alpha * d overflows. With the inverse the second
  # component overflows too, making the slope NaN instead of -Inf.
  for (pc in list(NULL, "hi")) {
    for (exit in c("curvature", "strong")) {
      opt <- make_mize(
        "TN",
        par = x,
        fg = fg,
        preconditioner = pc,
        tn_exit = exit,
        line_search = "constant",
        step0 = 0.1
      )
      step <- mize_step(opt, x, fg)
      expect_equal(step$par, x - 0.1 * fg$gr(x))
      expect_equal(c(step$ng, step$nhvp), c(1, 1))
    }
  }
})

test_that("TN retains a partial solve when the next direction or slope overflows", {
  x <- c(0, 0)
  # The first inner iterate is (-5, -5). The second overflows either
  # in its last component or only in the dot product with the gradient.
  for (tiny in c(1e-308, 1e-307)) {
    weights <- c(4, tiny)
    fg <- list(
      fn = function(x) 10 * sum(x) + sum(weights * x^2) / 2,
      gr = function(x) 10 + weights * x,
      hvp = function(x, v) weights * v
    )
    for (exit in c("curvature", "strong")) {
      opt <- make_mize(
        "TN",
        par = x,
        fg = fg,
        tn_exit = exit,
        line_search = "constant",
        step0 = 1
      )
      step <- mize_step(opt, x, fg)
      expect_equal(step$par, c(-5, -5))
      expect_equal(c(step$ng, step$nhvp), c(1, 2))
    }
  }
})

test_that("TN never requests a product along an overflowing recurrence", {
  x <- c(0, 0)
  fg <- list(
    fn = function(x) x[1] + x[1]^2 / 2 + 1e160 * prod(x),
    gr = function(x) c(1 + x[1] + 1e160 * x[2], 1e160 * x[1]),
    hvp = function(x, v) {
      stopifnot(all(is.finite(v)))
      c(v[1] + 1e160 * v[2], 1e160 * v[1])
    }
  )
  opt <- make_mize("TN", par = x, fg = fg, line_search = "constant", step0 = 1)
  step <- mize_step(opt, x, fg)
  expect_equal(step$par, c(-1, 0))
  expect_equal(step$nhvp, 1)
})

test_that("TN skips a previous direction whose new slope overflows", {
  # At zero the direction is -1e307. Near -1 the gradient is about 100.
  products <- 0
  fg <- list(
    fn = function(x) x + 33 * x^3 + 5e-308 * x^2,
    gr = function(x) 1 + 99 * x^2 + 1e-307 * x,
    hvp = function(x, v) {
      products <<- products + 1
      (198 * x + 1e-307) * v
    }
  )
  opt <- make_mize(
    "TN",
    par = 0,
    fg = fg,
    tn_init = "previous",
    tn_exit = "strong",
    line_search = "constant",
    step0 = 1e-307
  )
  first <- mize_step(opt, 0, fg)
  expect_equal(first$par, -1)
  second <- mize_step(first$opt, first$par, fg)
  expect_equal(products, 1)
  expect_equal(second$nhvp, products)
  expect_equal(second$ng, 2)
})

test_that("a large previous TN direction does not hide a new gradient", {
  # The first move takes y to zero. At the next solve, adding either
  # +1 or -1 to the previous product of -2^55 loses the new gradient.
  # Reusing the line can require reversing the previous direction.
  weights <- c(0.5, 1)
  for (y in c(-1, 1)) {
    target <- c(2^-12, y)
    fg <- list(
      fn = function(x) sum(weights * (x - target)^2) / 2,
      gr = function(x) weights * (x - target),
      hvp = function(x, v) weights * v
    )
    fit <- mize(
      c(0, 2^55),
      fg,
      method = "TN",
      tn_init = "previous",
      step0 = 1
    )

    expect_equal(fit$par, target, tolerance = 1e-12)
    expect_equal(fit$nhvp, 3)
  }
})
