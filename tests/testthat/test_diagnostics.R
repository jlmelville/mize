test_that("the final log names the stopping test even if another test fails", {
  fg <- list(fn = function(x) 1e8 + (x - 1)^2 / 2, gr = function(x) x - 1)
  messages <- capture_mize_messages(
    fit <- mize(0, fg, ginf_tol = 1e-6, progress_tol = NULL, verbose = TRUE)
  )
  expect_gt(fit$ginfn, 1e-6)
  expect_identical(fit$terminate$what, "rel_tol")
  expect_identical(fit$message, "Relative objective change met rel_tol.")
  expect_length(messages, 2)
  expect_false(grepl("stop =", messages[1]))
  expect_match(messages[2], "stop = rel_tol$")

  guarded <- mize(0, fg, ginf_tol = 1e-6)
  expect_identical(guarded$terminate$what, "ginf_tol")
  expect_lte(guarded$ginfn, 1e-6)
})

test_that("opt_report prints optional progress fields", {
  step_info <- list(
    iter = 3,
    f = 1.25,
    g2n = 0.5,
    ginfn = 0.25,
    nf = 4,
    ng = 5,
    step = 0.125,
    alpha = 0.75
  )

  messages <- capture_mize_messages(
    opt_report(step_info)
  )

  expect_equal(
    messages,
    paste(
      "iter 3 f = 1.25 g2 = 0.5 ginf = 0.25 nf = 4 ng = 5",
      "step = 0.125 alpha = 0.75"
    )
  )
})
