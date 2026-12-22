test_that("HZ+ clips using both Euclidean norms in equation 8", {
  # Direct algebra isolates the safeguard from line-search trajectory changes.
  cases <- list(
    list(g = c(-100, 1), old = c(2, -1), p = c(-10, 0)),
    list(g = c(-0.08, -0.07), old = c(0.003, -0.004), p = c(8, -10))
  )
  for (case in cases) {
    y <- case$g - case$old
    py <- sum(case$p * y)
    beta <- sum((y - 2 * case$p * sum(y^2) / py) * case$g) / py
    lower <- -1 /
      (sqrt(sum(case$p^2)) *
        min(0.01, sqrt(sum(case$old^2))))
    expect_lt(beta, lower)
    expect_equal(hz_update(case$g, case$old, case$p, wm = case$g), beta)
    expect_equal(hz_plus_update(case$g, case$old, case$p, wm = case$g), lower)
  }
  # Also retain an unrestricted negative coefficient when it meets the bound.
  g <- c(-1, 1)
  expect_equal(
    hz_plus_update(g, c(2, -1), c(-10, 0), wm = g),
    hz_update(g, c(2, -1), c(-10, 0), wm = g)
  )
})

test_that("HZ2013 clips large negative coefficients and preserves small ones", {
  # Isolate the floor from the search. Here p'y = 1 before rescaling,
  # the raw coefficient is g[2] * (g[2] - 2) and the floor is -0.4.
  for (scale in c(1, 1e-12)) {
    old <- scale * c(1, 2)
    p <- scale * c(-1, 0)
    g <- scale * c(0, 1)
    expect_equal(hz2013_update(g, old, p, wm = g), -0.4)
    g <- scale * c(0, 1.875)
    expect_equal(hz2013_update(g, old, p, wm = g), -15 / 64)
  }
})

test_that("HZ2013 uses theta one in both CG interfaces", {
  fg <- list(
    fn = function(x) x[1]^2 / 2 + x[2]^2,
    gr = function(x) c(x[1], 2 * x[2])
  )
  x <- c(1, 0.5)
  opt <- make_mize(
    "CG",
    cg_update = "hz2013",
    line_search = "constant",
    step0 = 0.5
  )
  first <- mize_step(mize_init(opt, x, fg), x, fg)
  saved <- unserialize(serialize(first$opt, NULL))
  second <- mize_step(saved, first$par, fg)
  # At (1/2, 0) the coefficient is 1/9.
  expect_equal(second$par, c(7 / 36, -1 / 18))
  fit <- mize(
    x,
    fg,
    method = "CG",
    cg_update = "HZ2013",
    line_search = "constant",
    step0 = 0.5,
    max_iter = 2
  )
  expect_equal(fit$last_par, second$par)
})

test_that("HZ2013 restarts at nonpositive curvature", {
  fg <- list(
    fn = function(x) -x[1]^2 / 2 - x[2]^2,
    gr = function(x) -c(x[1], 2 * x[2])
  )
  fit <- mize(
    c(1, 0.5),
    fg,
    method = "CG",
    cg_update = "HZ2013",
    line_search = "constant",
    step0 = 1,
    max_iter = 2
  )
  # At (2, 1.5) the raw coefficient would be 1/9 despite negative curvature.
  expect_equal(fit$last_par, c(4, 4.5))
})

test_that("HZ2013 requires unpreconditioned CG", {
  for (pc in list("L-BFGS", "hi", function(x) stop("unexpected setup"))) {
    expect_error(
      make_mize("CG", cg_update = "HZ2013", preconditioner = pc),
      "HZ2013.*unpreconditioned"
    )
  }
})
