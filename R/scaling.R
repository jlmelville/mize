# The batch solver sees z = x / d and F(z) = f(d * z) / s. Keep the change
# of variables here so every optimizer uses the same units, including at
# initialization and when restoring an earlier point.
scale_mize_problem <- function(par, fg, parscale, fnscale, preconditioner) {
  valid_scale <- function(x) {
    is.numeric(x) && is.null(dim(x)) && all(is.finite(x)) && all(x > 0)
  }
  n <- length(par)
  if (!valid_scale(fnscale) || length(fnscale) != 1L) {
    stop("fnscale must be a positive finite scalar", call. = FALSE)
  }
  if (
    !valid_scale(parscale) ||
      !length(parscale) ||
      !length(parscale) %in% c(1L, n)
  ) {
    stop(
      "parscale must be a positive finite scalar or one scale per parameter",
      call. = FALSE
    )
  }
  if (
    length(parscale) > 1 &&
      !is.null(names(parscale)) &&
      !identical(names(parscale), names(par))
  ) {
    stop(
      "Named parscale must match the parameter names in order",
      call. = FALSE
    )
  }
  if (fnscale == 1 && all(parscale == 1)) {
    return(list(par = par, fg = fg, preconditioner = preconditioner))
  }

  mize_validate_initial_par(par)
  d <- if (all(parscale == 1)) 1 else rep_len(as.double(parscale), n)
  s <- as.double(fnscale)
  # A nonfinite callback can deliberately mark an infeasible trial. Reject
  # only range losses introduced by our change of units.
  rescale <- function(x, by, label, divide = FALSE, componentwise = TRUE) {
    if (identical(by, 1) && is.double(x)) {
      return(x)
    }
    y <- if (divide) x / by else x * by
    magnitude <- abs(y)
    peak <- max(magnitude)
    if (!is.finite(peak) && any(is.finite(x) & !is.finite(y))) {
      range_error(label)
    }
    # Only subnormal results and zeros can require a round-trip check.
    min_normal <- .Machine$double.xmin
    # For gradients a normal component bounds subnormal rounding error
    # relative to the infinity norm. Keep checking an entirely tiny vector.
    if (!componentwise && is.finite(peak) && peak >= min_normal) {
      return(y)
    }
    if (min(min_normal, magnitude, na.rm = TRUE) < min_normal) {
      tiny <- magnitude < min_normal & x != 0
      if (any(tiny, na.rm = TRUE)) {
        back <- if (divide) y * by else y / by
        if (any(tiny & (!is.finite(back) | back != x), na.rm = TRUE)) {
          range_error(label)
        }
      }
    }
    y
  }
  range_error <- function(label) {
    stop(
      "Out of range while scaling ",
      label,
      ". Check parscale and fnscale.",
      call. = FALSE
    )
  }
  vector_input <- function(v, label) {
    if (!is_finite_vector(v, n)) {
      stop("Expected finite ", label, " of length ", n, call. = FALSE)
    }
  }
  original <- function(z) {
    vector_input(z, "solver parameters")
    rescale(z, d, "parameters")
  }
  z <- rescale(par, d, "initial parameters", divide = TRUE)
  objective <- function(f, trial) {
    if (trial) {
      return(f / s)
    }
    value <- rescale(f, s, "objective", divide = TRUE)
    if (is.finite(f) && !is.finite(value * s)) {
      range_error("objective")
    }
    value
  }
  derivative <- function(g, product = FALSE, trial = FALSE) {
    label <- if (product) "Hessian product" else "gradient"
    # Dividing by s < 1 could amplify a lost intermediate component.
    u <- rescale(g, d, label, componentwise = product || s < 1)
    if (trial) {
      return(u / s)
    }
    rescale(u, s, label, divide = TRUE, componentwise = product)
  }

  # Validate in the caller's units before multiplication can recycle a short
  # vector. Retain separate and joint paths so the solver owns all counts.
  callbacks <- function(trial) {
    scaled <- list(
      fn = function(z) objective(evaluate_fn(fg, original(z)), trial),
      gr = function(z) derivative(evaluate_gr(fg, original(z)), trial = trial)
    )
    if (!is.null(fg[["fg"]])) {
      scaled$fg <- function(z) {
        value <- evaluate_fg(fg, original(z))
        list(
          fn = objective(value[["fn"]], trial),
          gr = derivative(value[["gr"]], trial = trial)
        )
      }
    }
    scaled
  }
  scaled <- callbacks(FALSE)
  # Only s < 1 can overflow on division, and it cannot cause underflow.
  # Let searches reject and count infinite trials. Keep strict checks at
  # the origin and when reporting accepted points.
  if (s < 1) {
    attr(scaled, "mize_trial_callbacks") <- callbacks(TRUE)
  }
  if (!is.null(fg[["hvp"]])) {
    scaled$hvp <- function(z, v) {
      vector_input(v, "Hessian product input")
      u <- rescale(v, d, "Hessian product input")
      product <- problem_callback(fg, "hvp")(original(z), u)
      derivative(
        mize_finite_vector_result(product, n, "fg$hvp(par, v)"),
        product = TRUE
      )
    }
  }
  # H becomes D H D / s. An inverse becomes s D^{-1} H^{-1} D^{-1}.
  curvature <- function(h, label, inverse = FALSE) {
    if (identical(d, 1)) {
      return(rescale(h, s, label, divide = !inverse))
    }
    if (is.matrix(h)) {
      b <- d[seq_len(nrow(h))]
      if (length(b) < n && any(d != rep_len(b, n))) {
        stop(
          "Repeated Hessian blocks require matching parscale blocks",
          call. = FALSE
        )
      }
      factors <- outer(b, b)
    } else {
      factors <- d * d
    }
    if (!is.finite(max(factors)) || min(factors) < .Machine$double.xmin) {
      range_error(label)
    }
    result <- rescale(h, factors, label, divide = inverse)
    rescale(result, s, label, divide = !inverse)
  }
  if (!is.null(fg[["hs"]])) {
    scaled$hs <- function(z) {
      h <- validate_hessian(problem_callback(fg, "hs")(original(z)), n, TRUE)
      curvature(h, "Hessian")
    }
  }
  inverse <- function(h, label) {
    h <- validate_inverse_hessian(h, n, label = label)
    curvature(h, label, inverse = TRUE)
  }
  if (!is.null(fg[["hi"]])) {
    scaled$hi <- function(z) {
      inverse(problem_callback(fg, "hi")(original(z)), "fg$hi(par)")
    }
  }
  # A preconditioner can supply an inverse product without forming a matrix.
  pc <- preconditioner
  if (is.function(pc)) {
    pc <- function(z) {
      h <- preconditioner(original(z))
      if (!is.function(h)) {
        return(inverse(h, "preconditioner(par)"))
      }
      function(v) {
        vector_input(v, "preconditioner input")
        u <- rescale(v, d, "preconditioner input", divide = TRUE)
        w <- mize_finite_vector_result(h(u), n, "preconditioner operator")
        rescale(
          rescale(w, d, "preconditioner product", divide = TRUE),
          s,
          "preconditioner product"
        )
      }
    }
  }
  list(
    par = z,
    fg = scaled,
    preconditioner = pc,
    unscale_par = original,
    scaling = list(
      parscale = rep_len(d, n),
      fnscale = s,
      units = paste(
        "Parameters and objective values in original units.",
        "Gradient norms, steps, slopes and tolerance checks in solver units."
      )
    )
  )
}

trial_callbacks <- function(fg) {
  trial <- attr(fg, "mize_trial_callbacks", exact = TRUE)
  if (is.null(trial)) fg else trial
}

restore_scaled_fit <- function(fit, problem) {
  fit$par <- fit$best_par <- problem$unscale_par(fit$par)
  fit$last_par <- problem$unscale_par(fit$last_par)
  for (field in c("f", "best_f", "last_f")) {
    if (!is.null(fit[[field]])) {
      fit[[field]] <- fit[[field]] * problem$scaling$fnscale
    }
  }
  fit$scaling <- problem$scaling
  fit
}
