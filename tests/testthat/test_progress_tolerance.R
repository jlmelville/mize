test_that("small units and a large offset cannot end a fit on its first drop", {
  # These quadratics halve x on each step. At the first step the
  # unguarded objective tests pass for different reasons.
  fit <- function(scale, offset, ...) {
    mize(
      1,
      list(
        fn = function(x) scale * x^2 / 2 + offset,
        gr = function(x) scale * x
      ),
      method = "SD",
      line_search = "constant",
      step0 = 0.5 / scale,
      ...
    )
  }
  small <- fit(2^-30, 0)
  shifted <- fit(1, 2^25)
  expect_identical(small$terminate$what, "abs_tol")
  expect_equal(small$iter, 14)
  expect_identical(small$terminate$val, 3 * 2^-59)
  expect_lt(shifted$par, 1e-4)

  # On step two the drop is 1/5 of the total. Report the original
  # relative change, even though the progress check also passed.
  second <- fit(1, 2^25, progress_tol = 0.25)
  expect_equal(second$iter, 2)
  expect_identical(second$terminate$what, "rel_tol")
  expect_identical(second$terminate$val, (3 / 32) / (2^25 + 1 / 32))
  plain <- fit(1, 0, progress_tol = 2, max_iter = 1)
  expect_identical(plain$terminate$what, "max_iter")

  old_abs <- fit(2^-30, 0, progress_tol = NULL)
  old_rel <- fit(1, 2^25, progress_tol = NULL)
  expect_identical(old_abs$terminate$what, "abs_tol")
  expect_identical(old_rel$terminate$what, "rel_tol")
  expect_equal(c(old_abs$par, old_rel$par), c(0.5, 0.5))
})

test_that("the first checked loss survives sparse checks and resumption", {
  fg <- list(fn = function(x) x^2, gr = function(x) 2 * x)
  args <- list(
    par = 1,
    fg = fg,
    method = "SD",
    line_search = "constant",
    step0 = 0.25,
    abs_tol = 1,
    rel_tol = NULL,
    progress_tol = 1 / 17,
    step_tol = NULL
  )
  # Checked values are 1, 1/16, 1/256 and 1/4096. The fraction at
  # iteration four is exactly 1/17. Equality must not stop the run.
  fit <- do.call(mize, c(args, list(check_conv_every = 2)))
  expect_equal(fit$iter, 6)
  expect_equal(fit$terminate, list(what = "abs_tol", val = 15 / 4096))
  expect_equal(c(fit$nf, fit$ng), c(4, 6))

  opt <- do.call(make_mize, args)
  x <- 1
  opt <- check_mize_convergence(mize_step_summary(opt, x, fg))
  for (i in 1:6) {
    step <- mize_step(opt, x, fg)
    x <- step$par
    opt <- step$opt
    if (i %% 2 == 0) {
      opt <- check_mize_convergence(mize_step_summary(opt, x, fg))
    }
    if (i == 4) {
      opt <- unserialize(serialize(opt, NULL))
    }
    expect_identical(opt$is_terminated, i == 6)
  }
  expect_equal(opt$terminate, fit$terminate)
  expect_equal(x, fit$par)
  expect_equal(c(opt$counts$fn, opt$counts$gr), c(fit$nf, fit$ng))

  # The first check on a new problem becomes its own starting value.
  opt <- mize_init(opt, x, fg)
  opt <- check_mize_convergence(mize_step_summary(opt, x, fg))
  step <- mize_step(opt, x, fg)
  after <- check_mize_convergence(mize_step_summary(step$opt, step$par, fg))
  expect_false(after$is_terminated)
})

test_that("objective stopping needs a positive net drop, even on a tie", {
  fg <- list(fn = function(x) x^2, gr = function(x) 2 * x)
  fit <- function(alpha, ...) {
    mize(
      1,
      fg,
      method = "SD",
      line_search = "constant",
      step0 = alpha,
      max_iter = 2,
      abs_tol = 10,
      rel_tol = NULL,
      ...
    )
  }
  expect_identical(fit(1)$terminate$what, "max_iter")
  expect_identical(fit(1.1)$terminate$what, "max_iter")
  # A move to the minimizer followed by a tie does have a net drop.
  expect_equal(fit(0.5)$terminate, list(what = "abs_tol", val = 0))
  expect_identical(fit(0.5, ginf_tol = 0)$terminate$what, "ginf_tol")
  expect_identical(fit(0.5, max_fn = 2)$terminate$what, "max_fn")
  expect_identical(fit(0.5, step_tol = 2)$terminate$what, "step_tol")
})
