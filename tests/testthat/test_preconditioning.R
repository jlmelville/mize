test_that("hi acts on the first direction and is opt-in", {
  x <- c(1, -2)
  w <- c(1, 8)
  fg <- list(
    fn = function(x) sum(w * x^2) / 2,
    gr = function(x) w * x,
    hvp = function(x, v) w * v,
    hi = function(x) 1 / w
  )
  for (method in c("CG", "TN")) {
    fit <- mize(
      x,
      fg,
      method = method,
      preconditioner = "Hi",
      line_search = "constant",
      step0 = 1,
      max_iter = 1,
      store_progress = TRUE
    )
    expect_equal(fit$last_par, c(0, 0))
    expect_equal(fit$progress$nhi, c(0, 1))
    expect_equal(fit$nhvp, if (method == "TN") 1 else 0)
    for (pc in c("", "L-BFGS")) {
      plain <- mize(x, fg, method = method, preconditioner = pc, max_iter = 2)
      expect_equal(plain$nhi, 0)
    }
  }
})

test_that("CG refreshes hi once per direction and restarts with -Pg", {
  points <- list()
  fg <- list(
    fn = function(x) x^2 / 2,
    gr = function(x) x,
    hi = function(x) {
      points[[length(points) + 1L]] <<- x
      if (x > 0) 2 else 3
    }
  )
  # From 1 to -1. PR+ gives beta = 2 using the current P on both
  # gradients. The proposed direction 3 - 2 * 2 is uphill.
  opt <- make_mize(
    "CG",
    preconditioner = "hi",
    line_search = "constant",
    step0 = 1
  )
  first <- mize_step(mize_init(opt, 1, fg), 1, fg)
  second <- mize_step(unserialize(serialize(first$opt, NULL)), first$par, fg)
  expect_equal(points, list(1, -1))
  expect_equal(second$par, 2)
  expect_equal(second$nhi, 2)

  # With P = 5 the same beta gives a descent direction of 1. Reusing
  # the previous scaled gradient in the denominator would force a restart.
  fg$hi <- function(x) 5
  expect_equal(mize_step(first$opt, first$par, fg)$par, 0)
})

test_that("one hi evaluation serves an entire TN solve, even on rollback", {
  calls <- 0L
  w <- c(1, 8)
  x <- c(1, 1 / 8)
  fg <- list(
    fn = function(x) sum(w * x^2) / 2,
    gr = function(x) w * x,
    hvp = function(x, v) w * v,
    hi = function(x) {
      calls <<- calls + 1L
      c(1, 0.5)
    }
  )
  opt <- make_mize("TN", preconditioner = "hi", max_fn = 1)
  step <- mize_step(mize_init(opt, x, fg), x, fg)
  expect_equal(step$par, x)
  expect_equal(step$nhvp, 2)
  expect_equal(calls, 1)
  expect_equal(step$nhi, calls)
  expect_identical(step$opt$last_step$ls_reason, "budget_exhausted")
  other <- list(
    fn = function(x) x^2 / 2,
    gr = identity,
    hi = function(x) 1,
    hvp = function(x, v) v
  )
  reset <- mize_init(step$opt, 1, other, max_fn = Inf)
  expect_equal(mize_step_summary(reset, 1, other)$nhi, 1)
  expect_equal(mize_step(reset, 1, other)$nhi, 2)
  expect_equal(calls, 1)
})

test_that("a dense inverse mixes coordinates in CG and TN", {
  h <- matrix(c(2, 1, 1, 1), 2)
  fg <- list(
    fn = function(x) sum(x * (h %*% x)) / 2,
    gr = function(x) drop(h %*% x),
    hvp = function(x, v) drop(h %*% v),
    hi = function(x) matrix(c(1, -1, -1, 2), 2)
  )
  for (method in c("CG", "TN")) {
    opt <- make_mize(
      method,
      preconditioner = "hi",
      line_search = "constant",
      step0 = 1
    )
    x <- c(1, 2)
    step <- mize_step(mize_init(opt, x, fg), x, fg)
    expect_equal(step$par, c(0, 0))
    expect_equal(step$nhi, 1)
    if (method == "TN") expect_equal(step$nhvp, 1)
  }
})

test_that("hi preconditioning requires a positive definite inverse", {
  fg <- list(fn = function(x) sum(x^2) / 2, gr = identity, history = identity)
  run <- function() mize(c(1, 2), fg, method = "CG", preconditioner = "hi")
  expect_error(run(), "fg\\$hi must be a function")
  for (bad in list(1, c(1, Inf), matrix(1:4, 2))) {
    fg$hi <- function(x) bad
    expect_error(run(), "fg\\$hi.*finite")
  }
  for (bad in list(c(1, 0), c(-1, 1), matrix(1, 2, 2), diag(c(1, -1)))) {
    fg$hi <- function(x) bad
    expect_error(run(), "fg\\$hi.*positive")
  }
})

test_that("direct preconditioners agree with hi and NULL disables it", {
  w <- c(1, 8)
  x <- c(1, 1 / 8)
  fg <- list(
    fn = function(x) sum(w * x^2) / 2,
    gr = function(x) w * x,
    hvp = function(x, v) w * v,
    hi = function(x) c(1, 0.5)
  )
  for (method in c("CG", "TN")) {
    run <- function(pc) {
      mize(
        x,
        fg,
        method = method,
        preconditioner = pc,
        max_iter = 2,
        store_progress = TRUE
      )
    }
    expect_identical(run(NULL), run(""))
    ref <- run("hi")
    expect_identical(run(fg$hi), ref)
    expect_identical(run(function(x) diag(fg$hi(x))), ref)
    expect_identical(run(function(x) function(v) c(v[1], v[2] / 2)), ref)
    expect_equal(ref$nhi, 2)
  }
})

test_that("a direct operator is prepared once and reused within a TN step", {
  points <- list()
  calls <- 0L
  build <- function(x) {
    points[[length(points) + 1L]] <<- x
    function(v) {
      calls <<- calls + 1L
      c(v[1], v[2] / 2)
    }
  }
  x <- c(1, 1 / 8)
  fg <- list(
    gr = function(x) c(x[1], 8 * x[2]),
    hvp = function(x, v) c(v[1], 8 * v[2]),
    hi = function(x) stop("unused")
  )
  opt <- make_mize(
    "TN",
    preconditioner = build,
    par = x,
    fg = fg,
    line_search = "constant",
    step0 = 0.5
  )
  expect_length(points, 0)
  first <- mize_step(opt, x, fg)
  expect_equal(first$par, x / 2)
  expect_equal(first$nhi, 1)
  expect_equal(calls, 2)
  second <- mize_step(first$opt, first$par, fg)
  expect_equal(points, list(x, first$par))
  expect_equal(second$nhi, 2)
  expect_equal(calls, 4)
})

test_that("only the hi selector follows the problem across reinitialization", {
  fg <- list(gr = identity, hi = function(x) 0.25)
  step <- function(pc) {
    opt <- make_mize(
      "CG",
      preconditioner = pc,
      line_search = "constant",
      step0 = 1,
      par = 1,
      fg = fg
    )
    first <- mize_step(opt, 1, fg)
    saved <- unserialize(serialize(first$opt, NULL))
    other <- list(gr = identity, hi = function(x) 0.5)
    mize_step(mize_init(saved, 1, other), 1, other)
  }
  expect_equal(step("hi")$par, 0.5)
  direct <- step(fg$hi)
  expect_equal(direct$par, 0.75)
  expect_equal(direct$nhi, 2)
})

test_that("direct builders and applications have distinct contracts", {
  x <- c(1, 2)
  fg <- list(fn = function(x) sum(x^2) / 2, gr = identity)
  run <- function(pc) mize(x, fg, method = "CG", preconditioner = pc)
  expect_error(run(function(x) NULL), "preconditioner.*function")
  for (bad in list(1, c(1, Inf), matrix(1:4, 2))) {
    expect_error(run(function(x) bad), "preconditioner.*finite")
  }
  for (bad in list(c(-1, 1), matrix(1, 2, 2))) {
    expect_error(run(function(x) bad), "preconditioner.*positive")
  }
  for (bad in list(1, matrix(1:2), c(1, NA_real_), c(1, Inf))) {
    expect_error(run(function(x) function(v) bad), "operator.*numeric vector")
  }
  expect_error(run(function(x) function(v) -v), "operator.*inner product")
  fg$hi <- function(x) function(v) v
  expect_error(run("hi"), "fg\\$hi.*numeric vector")
})
