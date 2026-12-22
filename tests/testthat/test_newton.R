# From https://math.stackexchange.com/questions/1130002/newton-optimization-algorithm-with-non-positive-definite-hessian
# At starting location, Hessian is not positive definite and cholesky fails
# Details of minimization probably aren't important, but it should reach
# the minimum at (3, 0.5) without exploding
test_that("Newton method can survive non-positive definite Hessian", {
  res <- mize(
    c(4, 1),
    tricky_fg(),
    method = "NEWTON",
    c1 = 0.05,
    c2 = 0.1,
    step0 = 1,
    step_next_init = "slope ratio",
    try_newton_step = FALSE,
    ls_max_fn = Inf,
    max_iter = 9
  )

  par <- c(3, 0.5)

  expect_equal(res$par, par, tolerance = 1e-3)
})

test_that("Newton checks descent even after Cholesky failure", {
  fg <- list(
    fn = function(x) sum(x^2) / 2,
    gr = function(x) x,
    hs = function(x) diag(c(1, -1))
  )
  for (par in list(c(1, 1), c(0, 0))) {
    opt <- make_mize(
      "NEWTON",
      line_search = "constant",
      step0 = 1,
      par = par,
      fg = fg
    )
    step <- mize_step(opt, par, fg)
    expect_equal(step$par, c(0, 0))
    info <- mize_step_summary(step$opt, step$par, fg)
    reason <- if (all(par == 0)) {
      "direction_check_fallback"
    } else {
      "cholesky_fallback"
    }
    expect_identical(info$direction_reason, reason)
  }
})
