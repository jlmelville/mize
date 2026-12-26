test_that("a budget stop before the next search cannot repeat its diagnostics", {
  x <- c(1, 0.01)
  calls <- c(0, 0)
  fg <- list(
    fn = function(x) {
      calls[1] <<- calls[1] + 1
      sum(c(1, 100) * x * x) / 2
    },
    gr = function(x) {
      calls[2] <<- calls[2] + 1
      c(1, 100) * x
    }
  )
  args <- list(
    par = x,
    fg = fg,
    method = "TN",
    max_gr = 5,
    step0 = .5,
    step_next_init = .5
  )
  fit <- do.call(mize, c(args, list(store_progress = TRUE)))
  expect_identical(fit$terminate$what, "max_gr")
  expect_equal(calls, c(2, 5))
  expect_equal(fit$progress$alpha, c(0, .5, 0))
  expect_identical(fit$progress$ls_outcome, c(NA, "wolfe", NA))
  expect_equal(fit$last_f, fg$fn(fit$last_par))

  first <- mize_step(do.call(make_mize, args), x, fg)
  before <- calls
  second <- mize_step(first$opt, first$par, fg)
  report <- mize_step_summary(second$opt, second$par, fg, first$par)
  expect_equal(calls - before, c(0, 1))
  expect_equal(report$alpha, 0)
  expect_equal(report$step, 0)
  expect_equal(report$f, first$f)
  expect_false(any(
    c(
      "ls_nf",
      "ls_ng",
      "ls_reason",
      "ls_outcome",
      "alpha_init",
      "slope_init"
    ) %in%
      names(report)
  ))
})

test_that("only exact callback names are used, including optional curvature", {
  fg <- list(
    fn = function(x) x^2 / 2,
    gr = identity,
    fg_debug = function(x) stop("unexpected joint call"),
    history = 1:3,
    hs_extra = function(x) stop("unexpected Hessian")
  )
  expect_false(check_mize_gradient(fg, 1)$fg_consistency$checked)
  expect_equal(mize(1, fg, max_iter = 1)$ng, 2)
  expect_error(mize(1, fg, method = "NEWTON", max_iter = 1), "No hi or hs")
  o <- make_mize("SD", line_search = "constant", step0 = .1, par = 1, fg = fg)
  expect_error(
    mize_step(o, 1, list(gradient = identity)),
    "fg\\$gr must be a function"
  )
  expect_error(
    mize_step_summary(o, 1, list(fn_extra = identity), calc_fn = TRUE),
    "fg\\$fn must be a function"
  )
  expect_equal(mize_step(o, 1, list(gr = identity))$par, .9)
})

test_that("a cached nonfinite gradient cannot generate a direction", {
  fg <- list(fn = sqrt, gr = function(x) .5 / sqrt(x))
  opt <- make_mize(
    "SD",
    line_search = "backtracking",
    step_down = .5,
    step0 = 2,
    par = 1,
    fg = fg
  )
  s <- mize_step(opt, 1, fg)
  expect_equal(s$par, 0)
  observed <- mize_step_summary(s$opt, s$par, fg, calc_gr = TRUE)
  expect_identical(check_mize_convergence(observed)$terminate$what, "gr_inf")
  for (o in list(s$opt, observed$opt)) {
    last <- mize_step(o, s$par, fg)
    expect_identical(last$opt$terminate$what, "gr_inf")
    expect_equal(last$ng, 2)
    expect_equal(last$nf, s$nf)
  }
})

test_that("either objective tolerance requests a value, even at zero", {
  fg <- list(fn = function(x) x^2 / 2, gr = identity)
  calls <- function(...) {
    opt <- make_mize(par = 1, fg = fg, ...)
    mize_step_summary(opt, 1, fg)$nf
  }
  expect_equal(calls(progress_tol = 0.1), 0)
  expect_equal(calls(abs_tol = 0, rel_tol = NULL), 1)
  expect_equal(calls(abs_tol = NULL, rel_tol = 0), 1)
})

test_that("change tests compare distinct checked iterations, including zero", {
  fg <- list(fn = function(x) x^2 / 2, gr = identity)
  args <- list(
    par = 1,
    fg = fg,
    method = "SD",
    line_search = "constant",
    step0 = .1,
    abs_tol = .1,
    rel_tol = NULL,
    progress_tol = NULL,
    step_tol = NULL,
    max_iter = 1
  )
  fit <- do.call(mize, args)
  opt <- do.call(make_mize, args)
  start <- check_mize_convergence(mize_step_summary(opt, 1, fg))
  expect_null(start$terminate)
  s <- mize_step(start, 1, fg)
  end <- mize_step_summary(s$opt, s$par, fg, par_old = 1)
  expect_identical(fit$terminate$what, "abs_tol")
  stopped <- check_mize_convergence(end)
  expect_equal(fit$terminate, stopped$terminate)
  again <- check_mize_convergence(mize_step_summary(stopped, s$par, fg, 1))
  expect_identical(again$terminate, stopped$terminate)
  expect_equal(c(fit$nf, fit$ng), c(2, 1))

  o <- mize_init(opt, 1, fg, abs_tol = 1e-8, max_iter = 5)
  s <- mize_step(o, 1, fg)
  checked <- check_mize_convergence(mize_step_summary(s$opt, s$par, fg, 1))
  expect_null(checked$terminate)
  again <- check_mize_convergence(mize_step_summary(checked, s$par, fg, 1))
  expect_null(again$terminate)
  expect_equal(again$counts, checked$counts)
})
