# On (x - s)^2 / 2 from zero the SD direction is s. Log the trials in
# alpha units so that a tiny parameter or an improving fallback cannot pass.
quadratic_trials <- function(search, s, step0) {
  trials <- numeric()
  fg <- list(
    fn = function(x) {
      trials <<- c(trials, x / s)
      (x - s)^2 / 2
    },
    gr = function(x) x - s
  )
  fit <- mize(
    0,
    fg,
    method = "SD",
    line_search = search,
    step0 = step0,
    ls_max_fn = 2,
    max_iter = 1,
    abs_tol = NULL,
    rel_tol = NULL,
    step_tol = NULL,
    store_progress = TRUE
  )
  list(
    trials = trials,
    outcome = fit$progress$ls_outcome[2],
    counts = c(fit$nf, fit$ng)
  )
}

test_that("scaled quadratics reach the minimum on the last trial", {
  for (s in 2^c(-300, 300)) {
    for (search in c("Schmidt", "More-Thuente", "Rasmussen", "Armijo")) {
      # Armijo would accept the short first step without interpolation.
      starts <- if (search == "Armijo") 3 else c(0.5, 3)
      for (start in starts) {
        result <- quadratic_trials(search, s, start)
        info <- paste(search, s, start)
        expect_equal(result$trials, c(0, start, 1), info = info)
        expected <- if (search == "Armijo") "armijo" else "wolfe"
        expect_identical(result$outcome, expected, info = info)
        expect_equal(result$counts, c(3, 3), info = info)
      }
    }
  }
})

test_that("Schmidt zoom retains a tiny interior fraction of a long interval", {
  result <- quadratic_trials("Schmidt", 1, 2^60)
  expect_equal(result$trials[3], 1, tolerance = 1e-14)
  expect_identical(result$outcome, "wolfe")
})

test_that("More-Thuente preserves the descent sign on a very short interval", {
  # The product of the slope and width rounds to negative zero.
  start <- 2^-500
  result <- quadratic_trials("More-Thuente", 2^-300, start)
  expect_equal(result$trials / start, c(0, 1, 5))
  expect_identical(result$outcome, "no_step")
})

# Check the models directly where a bound or competing proposal can hide
# a wrong root. Each cubic should give the same minimum in either order.
test_that("the Hermite model selects positive curvature in either direction", {
  minimum <- function(x, y) {
    c(propose_cubic_alpha(x, y), propose_cubic_alpha(y, x))
  }
  origin <- list(alpha = 0, value = 0, slope = -1)
  # A genuine cubic with two stationary points and a singular old formula.
  expect_equal(
    minimum(origin, list(alpha = 1, value = -0.5, slope = -2)),
    rep(1 / 3, 2)
  )
  # An almost linear quadratic with a distant but well-defined minimum.
  other <- list(alpha = 1, value = -1 + 2^-52, slope = -1 + 2^-51)
  expect_equal(minimum(origin, other) / 2^51, c(1, 1))

  # The two roots straddle the midpoint. Rounding the discriminant to
  # zero would discard the minimum along with the maximum.
  delta <- 2^-53
  left <- list(alpha = 0, value = -1 + delta, slope = 3)
  right <- list(alpha = 2, value = 1 - delta, slope = 3)
  expect_equal((minimum(left, right) - 1) * 2^27, c(1, 1), tolerance = 1e-7)

  # A line, a stationary inflection, a concave quadratic and a nearly
  # linear cubic whose derivative stays negative.
  for (other in list(
    list(alpha = 0.1, value = -0.1, slope = -1),
    list(alpha = 3, value = -1, slope = 0),
    list(alpha = 1, value = -1.5, slope = -2),
    list(alpha = 3, value = -3 + 2^-51, slope = -1 + 2^-52)
  )) {
    expect_true(all(is.na(minimum(origin, other))))
  }
})

test_that("CG reaches the gradient target on the active direction of linfun_r1z", {
  # The MGH rank-one problem (45 variables, 100 residuals) depends only on
  # t = sum(j * x[j]) / ||j||. Complete the square in the residual sum
  # 2 + sum((i * ||j|| * t - 1)^2) to avoid cancellation in the gradient.
  i <- 1:98
  j <- 2:44
  curvature <- 2 * sum(i^2) * sum(j^2)
  target <- sum(i) / (sum(i^2) * sqrt(sum(j^2)))
  minimum <- 100 - sum(i)^2 / sum(i^2)
  fg <- list(
    fn = function(t) minimum + curvature / 2 * (t - target)^2,
    gr = function(t) curvature * (t - target)
  )
  # From the all-ones start, uncompensated interpolation leaves a gradient
  # above 2e-6 even though the objective rounds to the minimum.
  fit <- mize(
    sum(j) / sqrt(sum(j^2)),
    fg,
    method = "CG",
    line_search = "Rasmussen",
    ginf_tol = 1e-6
  )
  expect_identical(fit$terminate$what, "ginf_tol")
  expect_lte(abs(fg$gr(fit$par)), 1e-6)
})

test_that("Schmidt uses the expansion midpoint on a linear model", {
  point <- list(alpha = 0, value = 0, slope = -1)
  trial <- list(alpha = 0.1, value = -0.1, slope = -1)
  policy <- make_schmidt_wolfe_policy()
  state <- list(previous_point = point)
  expect_equal(policy$propose_expansion(state, trial), 0.5505)
})

test_that("quadratic and secant steps avoid out-of-range products", {
  for (width in 2^c(-600, 600)) {
    first <- list(alpha = 0, value = 0, slope = -1)
    second <- list(alpha = width, value = width / 2, slope = 2 * width)
    expect_equal(propose_quadratic_alpha(first, second) / width, 1 / 3)
    first$slope <- -width
    expect_equal(propose_slope_secant_alpha(first, second) / width, 1 / 3)
  }
  # The slope ratio underflows even though the displacement is normal.
  first <- list(alpha = 0, slope = -2^-600)
  second <- list(alpha = 2^600, slope = 2^600)
  expect_equal(propose_slope_secant_alpha(first, second) * 2^600, 1)
})

test_that("finite initial estimates survive overflow in intermediate values", {
  point <- list(value = -2^1023, slope = -2^1023)
  expect_equal(propose_quadratic_initial_alpha(0, point), 2)
  expect_equal(propose_quadratic_initial_alpha(2^1023, point), 4)
  point$slope <- -2^-600
  expect_equal(
    propose_slope_ratio_alpha(2^-600, -2^600, point, .Machine$double.eps) /
      2^600,
    1
  )
})

test_that("More-Thuente case 3 compares the forward minimum with the secant", {
  # In units of 2^1019 the derivative is -3(t - 2)(t - 4). Multiplying
  # the value difference by three before scaling would overflow.
  scale <- 2^1019
  origin <- list(alpha = 0, value = 0, slope = -24 * scale)
  trial <- list(alpha = 1, value = -16 * scale, slope = -9 * scale)
  policy <- make_more_thuente_policy()
  state <- initialize_more_thuente_search_state(origin, 1, policy)
  advance <- advance_more_thuente_interval(
    state,
    trial,
    list(lower = 0, upper = 5),
    armijo_slope = 0,
    policy = policy
  )
  # The unbracketed search takes the farther proposal (the secant is 1.6).
  expect_equal(advance$state$next_trial_alpha, 2)
})
