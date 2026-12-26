test_that("identical small changes can end a Wolfe search or a fallback", {
  # Both convex objectives have g(0) = 1/16 and the same value at -1/16.
  # Only the first reaches its minimum on the last permitted trial.
  a <- list(
    fn = function(x) {
      z <- 16 * x
      2^20 + (z + z^16 / 16) / 256
    },
    gr = function(x) (1 + (16 * x)^15) / 16
  )
  b <- list(
    fn = function(x) {
      z <- 16 * x
      2^20 + (59 * z + abs(z + 1)^5 - 1) / 16384
    },
    gr = function(x) (59 + 5 * sign(16 * x + 1) * abs(16 * x + 1)^4) / 1024
  )

  # At the default settings, the whole decrease is still in one step.
  expect_identical(mize(0, b, max_fg = 4)$terminate$what, "max_fg")
  without_progress <- function(fg, ...) mize(0, fg, progress_tol = NULL, ...)
  accepted <- without_progress(a, max_fg = 4)
  fallback <- without_progress(b, max_fg = 4)
  expect_identical(accepted$message, "Relative objective change met rel_tol.")
  note <- " (line search used an improving fallback, budget_exhausted)"
  expect_identical(
    fallback$message,
    paste0("Relative objective change met rel_tol", note, ".")
  )
  expect_identical(accepted$par, -1 / 16)
  expect_identical(fallback$terminate$what, "rel_tol")
  expect_true(fallback$converged)
  expect_equal(fallback$nf + fallback$ng, 4)
  accepted$message <- fallback$message
  expect_identical(accepted, fallback)

  # Same local outcome with no global cap or one unused combined call.
  expect_identical(without_progress(b, ls_max_fn = 1), fallback)
  expect_identical(without_progress(b, max_fg = 5), fallback)
  messages <- capture_mize_messages(
    logged <- without_progress(
      b,
      max_fg = 4,
      verbose = TRUE,
      store_progress = TRUE
    )
  )
  expect_length(messages, 2)
  expect_true(endsWith(messages[2], paste0("stop = rel_tol", note)))
  expect_identical(logged$progress$ls_outcome[2], "improving_fallback")
  logged$progress <- NULL
  expect_identical(logged, fallback)

  # Other change tests use the same note, with the actual search reason.
  absolute <- without_progress(b, max_fg = 4, abs_tol = 0.01)
  step <- without_progress(b, ls_max_fn = 1, abs_tol = NULL, step_tol = 0.07)
  expect_true(endsWith(absolute$message, paste0("abs_tol", note, ".")))
  expect_true(endsWith(step$message, paste0("step_tol", note, ".")))
  capped <- without_progress(b, ls_max_alpha = 0.1)
  expect_match(capped$message, "improving fallback, alpha_max")

  # Direct gradient convergence and an earlier fallback stay unannotated.
  gradient <- without_progress(b, max_fg = 4, ginf_tol = 0.06)
  expect_identical(gradient$message, "Gradient infinity norm met ginf_tol.")
  later <- without_progress(b, ls_max_fn = 1, check_conv_every = 2)
  expect_identical(later$message, "Relative objective change met rel_tol.")
})
