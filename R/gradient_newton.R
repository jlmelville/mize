# Newton Method -----------------------------------------------------------

# Newton method. Requires the Hessian to be calculated, via a function hs in fg.
newton_direction <- function(try_safe_chol = FALSE) {
  make_direction(list(
    init = function(opt, stage, sub_stage, par, fg, iter) {
      sub_stage$direction_reason <- NULL
      list(opt = opt, sub_stage = sub_stage)
    },
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      gm <- get_gr_curr(opt, iter)

      if (!is.null(fg[["hs"]])) {
        # B, an approximation to the (or the exact) Hessian
        # We now need to solve Bp = -g for p
        curvature <- calc_hs(opt, par, fg, allow_vector = TRUE)
        opt <- curvature$opt
        bm <- curvature$value

        if (methods::is(bm, "matrix")) {
          if (try_safe_chol) {
            rm <- safe_chol(bm)
          } else {
            chol_result <- try(
              {
                # O(N^3)
                rm <- chol(bm)
              },
              silent = TRUE
            )
            if (methods::is(chol_result, "try-error")) {
              rm <- NULL
            }
          }

          if (is.null(rm)) {
            # message("Hessian is not positive-definite, resetting to SD")
            pm <- -gm
            direction_reason <- "cholesky_fallback"
          } else {
            # Forward and back solving is "only" O(N^2)
            pm <- hessian_solve(rm, gm)
            direction_reason <- "hessian_solve"
          }
        } else {
          # vector: assume it's a diagonal approximation of B
          pm <- -(1 / bm) * gm
          direction_reason <- "hessian_diagonal"
        }
      } else if (!is.null(fg[["hi"]])) {
        # H, an approximation to (or exact) inverse of the Hessian
        curvature <- calc_hi(opt, par, fg)
        opt <- curvature$opt
        hm <- curvature$value
        if (methods::is(hm, "matrix")) {
          pm <- as.vector(-hm %*% gm)
          direction_reason <- "inverse_hessian_multiply"
        } else {
          # vector: assume it's a diagonal approximation of H
          pm <- -hm * gm
          direction_reason <- "inverse_hessian_diagonal"
        }
      } else {
        stop("No hi or hs function available for Hessian information")
      }

      descent <- dot(gm, pm)
      if (any(!is.finite(pm)) || !is.finite(descent) || descent >= 0) {
        pm <- -gm
        direction_reason <- "direction_check_fallback"
      }
      sub_stage$value <- pm
      sub_stage$direction_reason <- direction_reason
      list(opt = opt, sub_stage = sub_stage)
    }
  ))
}

# A Partial Hessian approach: calculates the Cholesky decomposition of the
# Hessian (or some approximation) on the first iteration only. Future steps
# solve using this Hessian and the current gradient.
partial_hessian_direction <- function() {
  make_direction(list(
    init = function(opt, stage, sub_stage, par, fg, iter) {
      curvature <- calc_hs(opt, par, fg, allow_vector = FALSE)
      opt <- curvature$opt
      hm <- curvature$value
      sub_stage$rm <- chol(hm)
      list(opt = opt, sub_stage = sub_stage)
    },
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      gm <- get_gr_curr(opt, iter)
      rm <- sub_stage$rm
      pm <- hessian_solve(rm, gm)

      descent <- dot(gm, pm)
      if (any(!is.finite(pm)) || !is.finite(descent) || descent >= 0) {
        pm <- -gm
      }
      sub_stage$value <- pm
      list(opt = opt, sub_stage = sub_stage)
    }
  ))
}

# Solves U'Ux = b
# U is upper triangular; need to solve U'(Ux) = b
# Step 1: Solve U'y = b which is a forwardsolve
# Step 2: Solve Ub = y which is a backsolve
# Can avoid explicit transpose in Step 1
# by passing the transpose argument to backsolve
upper_solve <- function(um, bm) {
  backsolve(um, backsolve(um, bm, transpose = TRUE))
}

# Given the upper triangular cholesky decomposition of the hessian (or an
# approximation), U, and the gradient vector, g, solve Up = -g
hessian_solve <- function(um, gm) {
  # This monkeying with dimensions is a tiny hack for the case of a repeated
  # block diagonal Hessian, so that you only need to provide the N x N block.
  nucol <- ncol(um)
  ngcol <- length(gm) / nucol
  dim(gm) <- c(nucol, ngcol)
  pm <- upper_solve(um, -gm)
  dim(pm) <- NULL
  pm
}


# Attempts to ensure a safe Cholesky decomposition of a Hessian by detecting
# a failure, rebuilding the Hessian by flooring eigenvalues below eps, and then
# trying again. Not a fast procedure!
#
# Suggested by
# https://www.r-bloggers.com/fixing-non-positive-definite-correlation-matrices-using-r-2/
# Refs:
# Brissette, F. P., Khalili, M., & Leconte, R. (2007).
# Efficient stochastic generation of multi-site synthetic precipitation data.
# Journal of Hydrology, 345(3), 121-133.
# https://www.etsmtl.ca/getattachment/Unites-de-recherche/Drame/Publications/Brissette_al07---JH.pdf
#
# Rebonato, R., & Jaeckel, P. (2011).
# The most general methodology to create a valid correlation matrix for risk
# management and option pricing purposes.
# doi 10.21314/JOR.2000.023
safe_chol <- function(hm, eps = 1e-10) {
  rm <- NULL
  chol_result <- try(
    {
      # O(N^3)
      rm <- chol(hm)
    },
    silent = TRUE
  )
  if (methods::is(chol_result, "try-error")) {
    # Also O(N^3)
    eig <- eigen(hm, symmetric = TRUE)
    eig$values[eig$values < eps] <- eps
    hm <- eig$vectors %*% (eig$values * t(eig$vectors))
    hm <- (hm + t(hm)) / 2
    chol_result <- try(
      {
        rm <- chol(hm)
      },
      silent = TRUE
    )
  }
  rm
}


# Truncated Newton --------------------------------------------------------

# Truncated Newton, aka "Line Search Newton-CG"
# See Nocedal & Wright Chapter 7, algorithm 7.1
# L-BFGS preconditioner suggested e.g. by Hager & Zhang (2006)
# also implemented in minfunc
tn_direction <- function(
  init = 0,
  exit_criterion = "curvature",
  preconditioner = "",
  memory = 5
) {
  force(init)
  force(exit_criterion)
  if (preconditioner == "l-bfgs") {
    force(memory)
  } else {
    memory <- NULL
  }
  make_direction(list(
    uses_history = preconditioner == "l-bfgs",
    init = function(opt, stage, sub_stage, par, fg, iter) {
      if (preconditioner == "l-bfgs") {
        sub_stage$preconditioner <- lbfgs_history(memory)
      }

      # The previous inner solution and curvature history belong to this run.
      sub_stage$value <- NULL
      list(opt = opt, sub_stage = sub_stage)
    },
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      gm <- get_gr_curr(opt, iter)

      precondition_fn <- NULL
      # In the context of non-linear CG, Hager and Zhang (2006) mention
      # using the approximation of the inverse Hessian as a preconditioner P
      # replacing g with Pg and using L-BFGS specifically.
      # In linear CG, use r instead of g
      if (preconditioner == "l-bfgs" && !is.null(opt$cache$gr_old)) {
        lbfgs <- sub_stage$preconditioner
        ym <- gm - opt$cache$gr_old
        sm <- opt$cache$update_old
        lbfgs <- lbfgs_memory_update(lbfgs, ym, sm)
        precondition_fn <- function(rm) {
          # This solves Bp = r for p => p = Hr which is what we want,
          # so don't take negative (as needed for L-BFGS solution of pm)
          lbfgs_solve(rm, lbfgs, scale_inverse = TRUE)
        }

        sub_stage$preconditioner <- lbfgs
      }

      if (init == 0) {
        # A zero initial direction gives residual g without a product.
        zm <- 0
      } else {
        # "previous", i.e. use the result from the last iteration
        # Martens (2010)
        if (!is.null(sub_stage$value)) {
          zm <- sub_stage$value
        } else {
          zm <- 0
        }
      }
      inner_res <- tn_inner_cg(
        opt,
        fg,
        par,
        gm,
        precondition_fn,
        zm = zm,
        exit_criterion = exit_criterion
      )
      opt <- inner_res$opt
      pm <- inner_res$zm

      descent <- dot(gm, pm)
      if (descent >= 0) {
        # message("TN: Not a descent direction")
        pm <- -gm
      }
      sub_stage$value <- pm
      list(opt = opt, sub_stage = sub_stage)
    }
  ))
}

# Linear CG inner loop of truncated Newton
# Inner loop from Nocedal & Wright Chapter 7, Algo 7.1
# with modification for preconditioner as in Chapter 5, Algo 5.3
# Gives up when negative curvature or convergence occurs
# returns a list with opt (containing updated callback counts)
# and zm, the final estimate of pm solving Bp = -g
# max_iter Maximum number of iterations for the inner CG loop. With exact
#  arithmetic, we would expect the loop to terminate in N steps at most,
#  but rounding errors can prevent that and we want to stop way before that
#  anyway. Default is from TNPACK (Xie and Schlick 1999).
# exit_criterion: either "curvature" (check negative curvature) or "descent",
#  a comparison of descent direction used in TNPACK (Xie and Schlick 1999)
tn_inner_cg <- function(
  opt,
  fg,
  par,
  gm,
  preconditioner = NULL,
  zm = 0,
  exit_criterion = "curvature",
  max_iter = 40
) {
  gn <- norm2(gm)
  if (!is.finite(gn) || gn == 0) {
    return(list(
      opt = opt,
      zm = rep(0, length(gm))
    ))
  }

  eps <- min(0.5, sqrt(gn)) * gn

  if (length(zm) == 1 && zm == 0) {
    rm <- gm
  } else {
    initial <- tn_product(opt, fg, par, zm, gm)
    opt <- initial$opt
    if (is.null(initial$value)) {
      return(list(opt = opt, zm = -gm))
    }
    rm <- initial$value + gm
    # A zero residual means the previous direction already solves Bp = -g.
    if (all(rm == 0)) {
      return(list(opt = opt, zm = zm))
    }
  }
  if (!is.null(preconditioner)) {
    ym <- preconditioner(rm)
  } else {
    ym <- rm
  }

  dm <- -ym
  dot_rm_ym <- dot(rm, ym)
  if (!is.finite(dot_rm_ym) || dot_rm_ym <= 0) {
    return(list(
      opt = opt,
      zm = -gm
    ))
  }

  j <- 0
  while (j < max_iter) {
    product <- tn_product(opt, fg, par, dm, gm)
    opt <- product$opt
    if (is.null(product$value)) {
      return(list(opt = opt, zm = if (j == 0) -gm else zm))
    }
    Bd <- product$value
    dBd <- dot(dm, Bd)
    if (!is.finite(dBd) || dBd <= 0) {
      # -ve or unusable curvature, bail out
      if (j == 0) {
        # Use steepest descent if the initial Bd estimate is unusable
        zm <- -gm
      }
      break
    }

    alpha <- dot_rm_ym / dBd
    if (!is.finite(alpha)) {
      if (j == 0) {
        zm <- -gm
      }
      break
    }
    # only used in the strong curvature criterion
    zm_old <- zm
    zm <- zm + alpha * dm
    if (exit_criterion == "strong") {
      # alternative exit criterion used in TNPACK
      if (dot(gm, zm) >= dot(gm, zm_old) + 1e-15) {
        if (j == 0) {
          zm <- -gm
        } else {
          zm <- zm_old
        }

        break
      }
    }

    rm <- rm + alpha * Bd
    rm_norm <- norm2(rm)
    if (!is.finite(rm_norm) || rm_norm < eps) {
      break
    }

    if (!is.null(preconditioner)) {
      ym <- preconditioner(rm)
    } else {
      ym <- rm
    }

    dot_rm_ym_new <- dot(rm, ym)
    beta <- dot_rm_ym_new / dot_rm_ym

    dm <- beta * dm - ym
    dot_rm_ym <- dot_rm_ym_new
    j <- j + 1
  }

  list(
    opt = opt,
    zm = zm
  )
}

# Both the initial residual and CG iterations need H(par) v. Only a
# difference consumes a gradient. NULL means the budget blocked that call.
tn_product <- function(opt, fg, par, v, gm) {
  if (!is.null(fg[["hvp"]])) {
    hvp <- problem_callback(fg, "hvp")
    value <- mize_finite_vector_result(
      hvp(par, v),
      length(par),
      "fg$hvp(par, v)"
    )
    opt$counts$hvp <- opt$counts$hvp + 1
    return(list(opt = opt, value = value))
  }

  terminate <- callback_budget_termination(opt, "gr")
  if (!is.null(terminate)) {
    return(list(opt = set_mize_termination(opt, terminate), value = NULL))
  }
  result <- bd_approx(fg, par, v, gm)
  if (result$gr_evaluated) {
    opt$counts$gr <- opt$counts$gr + 1
  }
  list(opt = opt, value = result$value)
}

# Finite difference approximation of the Hessian-vector product, Bd
# The default step size, h, is suggested by
# Andrei, N. (2009). Accelerated conjugate gradient algorithm with finite
# difference Hessian/vector product approximation for unconstrained
# optimization. Journal of Computational and Applied Mathematics, 230(2),
# 570-582.
# Found in:
# http://timvieira.github.io/blog/post/2014/02/10/gradient-vector-product/
# Something similar is used in minfunc
# Returns both the approximation and whether the gradient callback was invoked.
bd_approx <- function(
  fg,
  par,
  dm,
  gm,
  h = NULL
) {
  if (is.null(h)) {
    h <- bd_approx_step(par, dm)
  }
  if (!is.finite(h) || h <= 0) {
    return(list(
      value = rep(0, length(dm)),
      gr_evaluated = FALSE
    ))
  }

  step <- h * dm
  trial <- par + step
  if (any(!is.finite(trial))) {
    return(list(
      value = rep(0, length(dm)),
      gr_evaluated = FALSE
    ))
  }

  g_fwd <- evaluate_gr(fg, trial)
  bd <- (g_fwd - gm) / h
  if (any(!is.finite(bd))) {
    bd <- rep(0, length(dm))
  }

  list(
    value = bd,
    gr_evaluated = TRUE
  )
}

bd_approx_step <- function(par, dm) {
  par_norm <- norm2(par)
  if (!is.finite(par_norm)) {
    par_norm <- norm_inf(par)
  }
  if (!is.finite(par_norm)) {
    return(NA_real_)
  }

  dm_norm <- norm2(dm)
  if (!is.finite(dm_norm) || dm_norm <= 0) {
    dm_norm <- norm_inf(dm)
  }
  if (!is.finite(dm_norm) || dm_norm <= 0) {
    return(NA_real_)
  }

  2 * sqrt(.Machine$double.eps) * (1 + par_norm) / dm_norm
}
