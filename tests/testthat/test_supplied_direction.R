test_that("CG and the next Wolfe search remember the supplied direction", {
  fg <- list(fn = function(x) sum(x^2) / 2, gr = function(x) x)
  x <- c(2, 1)
  for (search in c("HZ", "More-Thuente", "Rasmussen", "Schmidt")) {
    opt <- make_mize(
      "CG",
      cg_update = "FR",
      line_search = search,
      step0 = 0.5,
      step_next_init = "slope ratio",
      par = x,
      fg = fg
    )
    first <- mize_step(opt, x, fg, direction = c(-4L, 0L))
    expect_equal(first$par, c(0, 1))
    saved <- unserialize(serialize(first, NULL))
    second <- mize_step(saved$opt, saved$par, fg)
    info <- mize_step_summary(second$opt, second$par, fg, saved$par)

    # FR beta = 1/5. Using the displacement instead would give -0.4.
    expect_equal((second$par - saved$par) / info$alpha, c(-0.8, -1))
    # The preceding slope was -8, the current slope is -1.
    expect_equal(info$alpha_init, 0.5 * 8)
    expect_equal(info$nf - first$nf, info$ls_nf)
    expect_equal(info$ng - first$ng, info$ls_ng)
  }
})

test_that("SD accepts an intervention and resumes steepest descent", {
  fg <- list(fn = function(x) sum(x^2) / 2, gr = function(x) x)
  x <- c(2, 1)
  opt <- make_mize(
    "SD",
    step0 = 0.5,
    step_next_init = 1,
    c2 = 0.6,
    par = x,
    fg = fg
  )
  first <- mize_step(opt, x, fg)
  branch <- mize_step(first$opt, first$par, fg, direction = c(-1, 0))
  info <- mize_step_summary(branch$opt, branch$par, fg, first$par)
  expect_equal(info$slope_init, -first$par[1])
  expect_equal(branch$par, c(0, 0.5))
  next_step <- mize_step(info$opt, branch$par, fg)
  expect_equal(next_step$par, c(0, 0))
})

test_that("unsupported overrides and malformed vectors fail before callbacks", {
  unused <- function(x) stop("unexpected callback")
  fg <- list(fn = unused, gr = unused)
  x <- c(2, 1)
  for (opt in list(
    make_mize("L-BFGS"),
    make_mize("CG", preconditioner = "L-BFGS"),
    make_mize("CG", preconditioner = unused),
    make_mize("CG", mom_schedule = 0.8),
    make_mize("SD", norm_direction = TRUE),
    make_mize("SD", line_search = "backtracking")
  )) {
    ready <- mize_init(opt, x, fg)
    expect_error(mize_step(ready, x, fg, direction = -x), "direction requires")
  }
  opt <- make_mize("CG", par = x, fg = fg)
  for (d in list(-1, -matrix(x), c(-1, Inf), c(NA, -1), c("a", "b"))) {
    expect_error(mize_step(opt, x, fg, direction = d), "finite numeric vector")
  }
})
