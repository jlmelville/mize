test_that("the L-BFGS operator agrees with explicit inverse BFGS updates", {
  S <- cbind(c(1L, 0L, 0L), c(1L, 1L, 0L))
  Y <- cbind(c(2L, 1L, 0L), c(3L, 4L, 0L))
  H <- lbfgs_operator(S, Y)

  # Start with the scale from the newest pair and update oldest first.
  inverse <- (7 / 25) * diag(3)
  for (i in 1:2) {
    s <- S[, i]
    y <- Y[, i]
    V <- diag(3) - tcrossprod(s, y) / sum(s * y)
    inverse <- V %*% inverse %*% t(V) + tcrossprod(s) / sum(s * y)
  }
  expect_equal(H(Y[, 2]), S[, 2])
  expect_equal(H(c(0, 0, 1)), c(0, 0, 7 / 25))
  apply_saved <- unserialize(serialize(H, NULL))
  v <- c(2, -3, 4)
  expect_equal(apply_saved(v), drop(inverse %*% v))
})

test_that("a supplied L-BFGS step agrees with a fixed CG preconditioner", {
  fg <- list(fn = function(x) sum(x^2) / 2, gr = function(x) x)
  x <- c(2, 1)
  H <- lbfgs_operator(cbind(c(2, 1)), cbind(c(4, 1)))
  sd <- make_mize("SD", par = x, fg = fg)
  cg <- make_mize("CG", preconditioner = function(par) H, par = x, fg = fg)
  supplied <- mize_step(sd, x, fg, direction = -H(x))
  native <- mize_step(cg, x, fg)
  expect_equal(supplied$par, native$par)
  expect_equal(c(supplied$nf, supplied$ng), c(native$nf, native$ng))
  expect_equal(c(supplied$nhi, native$nhi), c(0, 1))
})

test_that("L-BFGS checks the supplied history and each operand", {
  S <- diag(2)
  expect_error(lbfgs_operator(S, diag(3)), "matching nonempty numeric matrices")
  for (bad in list(1:2, matrix("a"), matrix(numeric(), 2, 0))) {
    expect_error(lbfgs_operator(bad, bad), "matching nonempty numeric matrices")
  }
  for (y in list(c(0, -1), c(1, 1e-12), c(0, 0), c(0, Inf), c(NA, 1))) {
    expect_error(lbfgs_operator(S, cbind(S[, 1], y)), "column 2")
  }
  H <- lbfgs_operator(S, S)
  for (bad in list(1, c(1, Inf), c("a", "b"), matrix(1:2))) {
    expect_error(H(bad), "finite numeric vector")
  }
  scale_two <- lbfgs_operator(matrix(2), matrix(1))
  expect_error(scale_two(1e308), "Non-finite L-BFGS product")

  # Integer inputs should not overflow during the curvature dot product.
  half <- lbfgs_operator(matrix(50000L), matrix(100000L))
  expect_equal(half(100000L), 50000)
})
