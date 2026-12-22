# From https://math.stackexchange.com/questions/1130002/newton-optimization-algorithm-with-non-positive-definite-hessian
# At starting location, Hessian is not positive definite and cholesky fails
# Details of minimization probably aren't important, but it should reach
# the minimum at (3, 0.5) without exploding
test_that("Newton method can survive non-positive definite Hessian", {
  opt <- make_opt(
    make_stages(
      gradient_stage(
        direction = newton_direction(),
        step_size = more_thuente_ls(initial_step_length = 1)
      )
    )
  )

  res <- opt_loop(
    opt,
    c(4, 1),
    tricky_fg(),
    9,
    store_progress = TRUE,
    verbose = FALSE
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
