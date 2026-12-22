# Curvature validation ----------------------------------------------------

is_valid_curvature_matrix <- function(
  curvature,
  n,
  allow_repeated_blocks,
  symmetry_tol = sqrt(.Machine$double.eps)
) {
  if (!is.matrix(curvature) || !is.numeric(curvature)) {
    return(FALSE)
  }

  curvature_dim <- nrow(curvature)
  valid_dimension <- curvature_dim > 0 &&
    ncol(curvature) == curvature_dim &&
    if (allow_repeated_blocks) {
      n %% curvature_dim == 0
    } else {
      curvature_dim == n
    }

  valid_dimension &&
    all(is.finite(curvature)) &&
    isTRUE(isSymmetric(
      curvature,
      tol = symmetry_tol,
      check.attributes = FALSE
    ))
}

validate_inverse_hessian <- function(
  hm,
  n,
  symmetry_tol = sqrt(.Machine$double.eps),
  label = "fg$hi(par)"
) {
  valid_vector <- is.numeric(hm) && is.null(dim(hm)) && length(hm) == n
  valid_matrix <- is_valid_curvature_matrix(
    hm,
    n,
    allow_repeated_blocks = FALSE,
    symmetry_tol = symmetry_tol
  )

  if (
    (!valid_vector && !valid_matrix) ||
      (valid_vector && any(!is.finite(hm)))
  ) {
    stop(
      label,
      " must return a finite numeric vector of length ",
      n,
      " or a finite symmetric numeric ",
      n,
      " x ",
      n,
      " matrix",
      call. = FALSE
    )
  }

  hm
}

validate_hessian <- function(
  bm,
  n,
  allow_vector,
  symmetry_tol = sqrt(.Machine$double.eps)
) {
  valid_vector <- allow_vector &&
    is.numeric(bm) &&
    is.null(dim(bm)) &&
    length(bm) == n &&
    all(is.finite(bm))
  valid_matrix <- is_valid_curvature_matrix(
    bm,
    n,
    allow_repeated_blocks = TRUE,
    symmetry_tol = symmetry_tol
  )

  if (!valid_vector && !valid_matrix) {
    vector_requirement <- if (allow_vector) {
      paste0("a finite numeric vector of length ", n, " or ")
    } else {
      ""
    }
    phess_requirement <- if (allow_vector) {
      ""
    } else {
      "; vectors are not supported by PHESS"
    }
    stop(
      "fg$hs(par) must return ",
      vector_requirement,
      "a finite symmetric square numeric matrix whose dimension divides ",
      n,
      phess_requirement,
      call. = FALSE
    )
  }

  bm
}

# BFGS --------------------------------------------------------------------

# The Broyden Fletcher Goldfarb Shanno method
# scale_inverse - if TRUE, scale the inverse Hessian approximation on the first
#   step.
bfgs_direction <- function(scale_inverse = FALSE) {
  force(scale_inverse)
  make_direction(list(
    init = function(opt, stage, sub_stage, par, fg, iter) {
      n <- length(par)
      sub_stage$value <- rep(0, n)

      if (!is.null(fg[["hi"]])) {
        curvature <- calc_hi(opt, par, fg)
        opt <- curvature$opt
        hm <- curvature$value
        if (!is.matrix(hm)) {
          # Allow for just a vector to be passed, representing a diagonal
          # approximation to the Hessian inverse. But we'll store it as the
          # full matrix.
          hm <- diag(hm, nrow = n, ncol = n)
        }
        sub_stage$hm <- hm
      } else {
        sub_stage$hm <- diag(1, n)
      }

      list(opt = opt, sub_stage = sub_stage)
    },
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      gm <- get_gr_curr(opt, iter)
      gm_old <- opt$cache$gr_old
      if (!is.null(gm_old)) {
        sm <- opt$cache$update_old
        hm <- sub_stage$hm

        ym <- gm - gm_old

        sub_stage$hm <- bfgs_update(
          hm,
          sm,
          ym,
          scale_inverse = iter == 2 && scale_inverse
        )
      }
      pm <- as.vector(-(sub_stage$hm %*% gm))

      descent <- dot(gm, pm)
      if (any(!is.finite(pm)) || !is.finite(descent) || descent >= 0) {
        pm <- -gm
      }

      sub_stage$value <- pm
      list(opt = opt, sub_stage = sub_stage)
    },
    uses_history = TRUE
  ))
}

# H - inverse Hessian
# s - difference in iterates x
# y - difference in gradient of x
bfgs_update <- function(hm, sm, ym, scale_inverse = FALSE) {
  pair <- bfgs_pair(sm, ym)
  if (is.null(pair)) {
    return(hm)
  }

  previous <- hm
  sm <- pair$s
  ym <- pair$y
  rho <- pair$rho
  if (scale_inverse) {
    hm <- pair$gamma * hm
  }
  hym <- as.vector(hm %*% ym)
  yhy <- dot(ym, hym)

  updated <- hm -
    rho * (outer(hym, sm) + outer(sm, hym)) +
    rho * (1 + rho * yhy) * outer(sm, sm)
  if (all(is.finite(updated))) updated else previous
}

# Multiplying both vectors by a common factor leaves the secant equation
# unchanged. Keep extreme pairs in range for products of dot products.
positive_curvature_pair <- function(sm, ym, eps_curv = 1e-8) {
  scale <- max(abs(sm), abs(ym))
  if (!is.finite(scale) || scale == 0) {
    return(NULL)
  }
  if (scale < .Machine$double.xmin^0.25 || scale > .Machine$double.xmax^0.25) {
    sm <- sm / scale
    ym <- ym / scale
  }
  ys <- dot(ym, sm)
  if (!is.finite(ys) || ys <= eps_curv * norm2(ym) * norm2(sm)) {
    return(NULL)
  }

  list(s = sm, y = ym, ys = ys)
}

bfgs_pair <- function(sm, ym, eps_curv = 1e-8) {
  pair <- positive_curvature_pair(sm, ym, eps_curv)
  if (is.null(pair)) {
    return(NULL)
  }
  sm <- pair$s
  ym <- pair$y
  ys <- pair$ys
  # An absolute epsilon here can dominate a valid small curvature pair.
  rho <- 1 / ys
  gamma <- ys / dot(ym)
  if (!is.finite(rho) || !is.finite(gamma) || gamma <= 0) {
    return(NULL)
  }
  list(s = sm, y = ym, rho = rho, gamma = gamma)
}

# SR1 ---------------------------------------------------------------------

# The Symmetric-Rank-1 Update. See section 6.2 of Nocedal and Wright.
# A Broyden-class Quasi Newton method, like BFGS, but using a rank-1 matrix
# to update the inverse Hessian approximation (i.e. the outer product of a
# vector).
# The good news: SR1 updates are sometimes better approximations to the Hessian
#  than BFGS (according to Nocedal and Wright).
# The bad news: SR1 updates can contain a division by zero.
# The less-bad news: we can detect this and use the last Hessian approximation
#  in these cases.
# The bad news 2: SR1 updates are not guaranteed to result in a positive
#  definite Hessian, i.e. you won't always get a descent direction. As a result,
#  Nocedal & Wright suggest using it with a trust-region approach rather than
#  line search. Here we simply replace the SR1 update with the BFGS version to
#  ensure a descent direction.
sr1_direction <- function(
  scale_inverse = FALSE,
  skip_bad_update = TRUE,
  tol = 1e-8,
  try_bfgs = TRUE
) {
  force(scale_inverse)
  make_direction(list(
    init = function(opt, stage, sub_stage, par, fg, iter) {
      n <- length(par)
      sub_stage$value <- rep(0, n)

      if (!is.null(fg[["hi"]])) {
        curvature <- calc_hi(opt, par, fg)
        opt <- curvature$opt
        hm <- curvature$value
        if (!is.matrix(hm)) {
          # Allow for just a vector to be passed, representing a diagonal
          # approximation to the Hessian inverse. But we'll store it as the
          # full matrix.
          hm <- diag(hm, nrow = n, ncol = n)
        }
        sub_stage$hm <- hm
      } else {
        sub_stage$hm <- diag(1, n)
      }

      list(opt = opt, sub_stage = sub_stage)
    },
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      gm <- get_gr_curr(opt, iter)
      gm_old <- opt$cache$gr_old
      has_secant_pair <- !is.null(gm_old)
      if (has_secant_pair) {
        sm <- opt$cache$update_old
        hm <- sub_stage$hm

        ym <- gm - gm_old

        if (iter == 2 && scale_inverse) {
          pair <- bfgs_pair(sm, ym)
          if (!is.null(pair)) hm <- pair$gamma * hm
        }

        shy <- as.vector(sm - hm %*% ym)
        up_den <- dot(shy, ym)

        # Skip rule based on 6.26 in Nocedal & Wright
        # Their version uses strict < rather than <=, but we want to catch
        # the case where one of shy or ym is exactly zero
        if (skip_bad_update && abs(up_den) <= tol * norm2(shy) * norm2(ym)) {
          # message("SR1: skipping bad update")
          sub_stage$hm <- hm
        } else {
          sub_stage$hm <- hm + outer(shy, shy) / up_den
        }
      }
      pm <- as.vector(-(sub_stage$hm %*% gm))

      descent <- dot(gm, pm)
      if (!is.finite(descent) || descent >= 0) {
        if (try_bfgs && has_secant_pair) {
          # message("SR1 iter ", iter, " not a descent direction, trying BFGS")
          hm_bfgs <- bfgs_update(hm, sm, ym)
          pm <- as.vector(-(hm_bfgs %*% gm))
          descent <- dot(gm, pm)
          if (!is.finite(descent) || descent >= 0) {
            # This should never happen: BFGS H should always be pd.
            pm <- -gm
          } else {
            # Only store the BFGS H for next iteration if it's a descent
            sub_stage$hm <- hm_bfgs
          }
        } else {
          pm <- -gm
        }
      }

      sub_stage$value <- pm
      list(opt = opt, sub_stage = sub_stage)
    },
    uses_history = TRUE
  ))
}

# L-BFGS ------------------------------------------------------------------

# CG and TN need only the curvature pairs and memory limit. The enclosing
# direction can manage its own history independently of the step rule.
lbfgs_history <- function(memory) {
  list(memory = memory, rhos = NULL, sms = NULL, yms = NULL)
}

lbfgs_init <- function(opt, stage, sub_stage, par, fg, iter) {
  n <- length(par)
  sub_stage$value <- rep(0, n)

  sub_stage$rhos <- c()
  sub_stage$sms <- c()
  sub_stage$yms <- c()

  list(opt = opt, sub_stage = sub_stage)
}
# Initial guess for solving Bp = q for p by using an approximation
# for H, the inverse of B, and calculating Hq directly.
# You can provide an inverse Hessian approximation, which may be a matrix
# (although if it's dense that's not a great idea), or a vector representing a
# diagonal matrix.
# Or you can set scale_inverse to TRUE and the usual L-BFGS guess for H as
# given by Nocedal and Wright is used. rho and ym may not be NULL in that case.
# Or you can set scale_inverse = FALSE and you will get q back directly, i.e.
# Assume use H = I, which is also used when scale_inverse = TRUE on the first
# iteration anyway
lbfgs_guess <- function(
  qm,
  scale_inverse = TRUE,
  rho = NULL,
  ym = NULL,
  hi = NULL
) {
  # User-defined Hessian inverse approximations
  if (!is.null(hi)) {
    if (is.matrix(hi)) {
      # Full matrix: not necessarily a great idea for memory usage
      pm <- as.vector(hi %*% qm)
    } else {
      # It's a vector representing a diagonal matrix
      pm <- hi * qm
    }
  } else {
    # The usual L-BFGS guess
    if (!is.null(rho) && !is.null(ym) && scale_inverse) {
      # Eqn 7.20 in Nocedal & Wright
      gamma <- (1 / rho) / dot(ym)
      pm <- gamma * qm
    } else {
      # Effectively H = I
      # This will happen on the first iteration
      pm <- qm
    }
  }
  pm
}

# Solve Bp = q for p by the two-loop recursion. If hi is non-NULL, it is used to
# initialize the initial guess for p. Otherwise, if scale_inverse = TRUE, the
# usual L-BFGS guess is used. Otherwise, q is used.
# Note that we usually want to find p = -Hg, so usually take the negative of
# the return value
lbfgs_solve <- function(
  qm,
  lbfgs_state,
  scale_inverse,
  hi = NULL
) {
  sms <- lbfgs_state$sms
  yms <- lbfgs_state$yms
  rhos <- lbfgs_state$rhos

  if (length(rhos) == 0) {
    return(lbfgs_guess(
      qm,
      scale_inverse = scale_inverse,
      hi = hi
    ))
  }

  alphas <- rep(0, length(rhos))
  # loop backwards latest values first
  for (i in rev(seq_along(rhos))) {
    alphas[i] <- rhos[[i]] * dot(sms[[i]], qm)
    qm <- qm - alphas[[i]] * yms[[i]]
  }

  # Choose estimate of inverse Hessian approximation
  pm <- lbfgs_guess(
    qm,
    scale_inverse,
    rhos[[length(rhos)]],
    yms[[length(yms)]],
    hi
  )

  # loop forwards
  for (i in seq_along(rhos)) {
    beta <- rhos[[i]] * dot(yms[[i]], pm)
    pm <- pm + sms[[i]] * (alphas[[i]] - beta)
  }

  pm
}

# L-BFGS stores only s, y and rho. The two-loop solve computes its own scale.
lbfgs_pair <- function(sm, ym, eps_curv = 1e-8) {
  if (is.vector(sm, "double") && is.vector(ym, "double")) {
    ss <- crossprod(sm)[1L]
    yy <- crossprod(ym)[1L]
    # Keep the norm product, reciprocal and inverse scale in range.
    if (is.finite(ss + yy) && min(ss, yy) >= 1e-120 && max(ss, yy) <= 1e120) {
      # Preserve the summation order for rho. Near the cutoff let the
      # original scaled norms decide, including pairs just above it.
      ys <- dot(ym, sm)
      if (is.finite(ys) && ys > (1 + 1e-6) * eps_curv * sqrt(ss * yy)) {
        return(list(s = sm, y = ym, rho = 1 / ys))
      }
    }
  }
  bfgs_pair(sm, ym, eps_curv)
}

# Append an accepted pair, dropping the oldest one when memory is full.
lbfgs_memory_update <- function(lbfgs_state, ym, sm) {
  pair <- lbfgs_pair(sm, ym)
  if (is.null(pair)) {
    return(lbfgs_state)
  }

  rhos <- lbfgs_state$rhos
  sms <- lbfgs_state$sms
  yms <- lbfgs_state$yms

  # append latest values to memory
  sms <- c(sms, list(pair$s))
  yms <- c(yms, list(pair$y))
  rhos <- c(rhos, list(pair$rho))

  # discard oldest values if we've exceeded the memory limit
  if (length(sms) > lbfgs_state$memory) {
    keep <- seq.int(length(sms) - lbfgs_state$memory + 1L, length(sms))
    sms <- sms[keep]
    yms <- yms[keep]
    rhos <- rhos[keep]
  }

  lbfgs_state$sms <- sms
  lbfgs_state$yms <- yms
  lbfgs_state$rhos <- rhos

  lbfgs_state
}

# The Limited Memory BFGS method
#
# memory - The number of previous updates to store.
# scale_inverse - if TRUE, scale the inverse Hessian approximation at each step.
lbfgs_direction <- function(
  memory = 5,
  scale_inverse = FALSE
) {
  force(scale_inverse)
  if (memory < 1) {
    stop("memory must be > 0")
  }
  make_direction(list(
    memory = memory,
    k = 0,
    init = lbfgs_init,
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      gm <- get_gr_curr(opt, iter)
      gm_old <- opt$cache$gr_old

      hi <- NULL
      if (!is.null(fg[["hi"]])) {
        curvature <- calc_hi(opt, par, fg)
        opt <- curvature$opt
        hi <- curvature$value
      }

      if (is.null(gm_old)) {
        # First iteration do steepest descent unless we have home-brew
        # H approximation in fg
        pm <- lbfgs_guess(-gm, hi = hi)
      } else {
        # Update the memory
        # y_{k-1}, s_{k-1} using notation in Nocedal and Wright
        ym <- gm - gm_old
        sm <- opt$cache$update_old
        sub_stage <- lbfgs_memory_update(sub_stage, ym, sm)

        # Solve Bp = -g with updated memory
        # lbfgs_solve returns Hg, so take negative of result
        pm <- -lbfgs_solve(
          gm,
          sub_stage,
          scale_inverse,
          hi = hi
        )
      }

      descent <- dot(gm, pm)
      if (any(!is.finite(pm)) || !is.finite(descent) || descent >= 0) {
        pm <- -gm
      }

      sub_stage$value <- pm
      list(opt = opt, sub_stage = sub_stage)
    },
    uses_history = TRUE
  ))
}
