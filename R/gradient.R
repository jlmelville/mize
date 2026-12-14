# Various Gradient-based optimization routines: steepest descent, conjugate
# gradient, BFGS etc.

# Gradient Direction -----------------------------------------------------------

# Creates a direction sub stage
make_direction <- function(sub_stage) {
  make_sub_stage(sub_stage, "direction")
}

# The current gradient may already be available from a search or summary.
prepare_gradient <- function(opt, par, fg) {
  if (!has_gr_curr(opt, opt$iter)) {
    obs <- observe_point(opt, par, fg, "gr")
    if (is.null(obs$value)) {
      return(obs$opt)
    }
    opt <- set_gr_curr(obs$opt, obs$value, opt$iter)
  }
  if (any(!is.finite(opt$cache$gr_curr))) {
    opt <- set_mize_termination(opt, list(what = "gr_inf", val = Inf))
  }
  opt
}

# Steepest Descent
#
# normalize - If TRUE, then the returned direction vector is normalized to unit
# length. This can be useful for some adaptive line search methods, so that the
# total step length is purely determined by the line search value, rather than
# the product of the line search value and the magnitude of the direction.
sd_direction <- function(normalize = FALSE) {
  make_direction(list(
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      sub_stage$value <- -get_gr_curr(opt, iter)

      if (sub_stage$normalize) {
        sub_stage$value <- normalize(sub_stage$value)
      }

      list(opt = opt, sub_stage = sub_stage)
    },
    normalize = normalize
  ))
}

# CG and TN prepare one inverse approximation per direction. Only L-BFGS
# history persists. The local function applies P to a vector without negation.
prepare_preconditioner <- function(
  preconditioner,
  opt,
  sub_stage,
  gm,
  par,
  fg
) {
  apply <- NULL
  if (preconditioner$type == "l-bfgs" && !is.null(opt$cache$gr_old)) {
    history <- lbfgs_memory_update(
      sub_stage$preconditioner,
      gm - opt$cache$gr_old,
      opt$cache$update_old
    )
    sub_stage$preconditioner <- history
    apply <- function(v) lbfgs_solve(v, history, scale_inverse = TRUE)
  } else if (preconditioner$type == "hi") {
    curvature <- calc_hi(opt, par, fg)
    opt <- curvature$opt
    apply <- hi_preconditioner(curvature$value, "fg$hi(par)")
  } else if (preconditioner$type == "custom") {
    value <- preconditioner$build(par)
    apply <- custom_preconditioner(value, length(par))
    opt$counts$hi <- opt$counts$hi + 1
  }
  list(opt = opt, sub_stage = sub_stage, apply = apply)
}

# Resolve the representation once, when the direction needs it. The returned
# operator is local to this calculation, even when several vectors need it.
custom_preconditioner <- function(value, n) {
  if (is.function(value)) {
    force(n)
    return(function(v) {
      result <- mize_finite_vector_result(
        value(v),
        n,
        "preconditioner operator"
      )
      check_preconditioned_product(v, result, "preconditioner operator")
    })
  }
  if (!is.numeric(value)) {
    stop(
      "preconditioner(par) must return a numeric vector, matrix or function",
      call. = FALSE
    )
  }
  hi <- validate_inverse_hessian(value, n, label = "preconditioner(par)")
  hi_preconditioner(hi, "preconditioner(par)")
}

# Only preconditioning requires a positive definite inverse approximation.
hi_preconditioner <- function(hi, label) {
  if (is.matrix(hi)) {
    tryCatch(
      chol(hi),
      error = function(e) {
        stop(
          label,
          " must be positive definite for preconditioning",
          call. = FALSE
        )
      }
    )
    multiply <- function(v) as.vector(hi %*% v)
  } else {
    if (any(hi <= 0)) {
      stop(
        label,
        " must have strictly positive entries for preconditioning",
        call. = FALSE
      )
    }
    hi <- as.double(hi)
    multiply <- function(v) hi * v
  }
  function(v) check_preconditioned_product(v, multiply(v), label)
}

check_preconditioned_product <- function(v, result, label) {
  product <- dot(v, result)
  if (!is.finite(product) || (product <= 0 && any(v != 0))) {
    stop(
      label,
      " produced an invalid preconditioned inner product",
      call. = FALSE
    )
  }
  result
}
