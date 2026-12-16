#' Apply an L-BFGS Inverse Hessian Approximation
#'
#' Build a function from curvature pairs you have collected. It applies the
#' same scaled two-loop recursion as L-BFGS in [mize()] without forming a
#' dense inverse Hessian. Choose the history by passing only the columns
#' you want to keep. Rebuild the function when the history changes.
#'
#' For the newest pair `s`, `y`, the initial inverse is the identity scaled
#' by `sum(s * y) / sum(y * y)`. Each pair must pass the package's L-BFGS
#' curvature check. A non-finite pair or one with insufficient positive
#' curvature raises an error identifying the column.
#'
#' @param S Nonempty numeric matrix of parameter changes, one step per
#'   column, oldest first.
#' @param Y Numeric matrix of the same dimensions as `S`. Each column is
#'   the gradient after the corresponding step minus the gradient before it.
#' @return A function `H(v)` that multiplies a finite numeric vector of
#'   length `nrow(S)` by the inverse Hessian approximation. Use `-H(g)`
#'   as a search direction for gradient `g`, or pass
#'   `preconditioner = function(par) H` to [make_mize()] for a fixed
#'   preconditioner.
#' @seealso [mize_step()] to supply a direction for one step.
#' @examples
#' fg <- list(
#'   fn = function(x) (x[1]^2 + 4 * x[2]^2) / 2,
#'   gr = function(x) c(x[1], 4 * x[2])
#' )
#' x <- c(2, 1)
#' opt <- make_mize("SD", par = x, fg = fg)
#' start <- mize_step_summary(opt, x, fg, calc_gr = TRUE)
#' first <- mize_step(start$opt, x, fg)
#' S <- cbind(first$par - x)
#' Y <- cbind(first$g - start$g)
#' H <- lbfgs_operator(S, Y)
#' H(Y[, 1]) # The newest gradient change maps to the corresponding step.
#' second <- mize_step(first$opt, first$par, fg, direction = -H(first$g))
#' second$par
#' @export
lbfgs_operator <- function(S, Y) {
  if (
    !is.matrix(S) ||
      !is.numeric(S) ||
      !is.matrix(Y) ||
      !is.numeric(Y) ||
      !identical(dim(S), dim(Y)) ||
      nrow(S) == 0 ||
      ncol(S) == 0
  ) {
    stop("S and Y must be matching nonempty numeric matrices", call. = FALSE)
  }
  history <- lbfgs_history(ncol(S))
  for (i in seq_len(ncol(S))) {
    history <- lbfgs_memory_update(
      history,
      as.double(Y[, i]),
      as.double(S[, i])
    )
    if (length(history$rhos) < i) {
      stop("Unusable curvature pair in column ", i, call. = FALSE)
    }
  }
  lbfgs_action(history)
}

# Capture just the prepared history, without retaining both input matrices.
lbfgs_action <- function(history) {
  n <- length(history$sms[[1L]])
  function(v) {
    if (!is_finite_vector(v, n)) {
      stop("v must be a finite numeric vector of length nrow(S)", call. = FALSE)
    }
    result <- lbfgs_solve(as.double(v), history, scale_inverse = TRUE)
    if (any(!is.finite(result))) {
      stop("Non-finite L-BFGS product", call. = FALSE)
    }
    result
  }
}
