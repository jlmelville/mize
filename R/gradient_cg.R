# Conjugate Gradient ------------------------------------------------------

# Conjugate gradient
#
# cg_update - Function to generate the next direction using a method of e.g.
#   Fletcher-Reeves or Polak-Ribiere. Pass one of the cg_update functions
#   below, e.g. pr_plus_update
cg_direction <- function(
  cg_update = pr_plus_update,
  preconditioner = preconditioner_config(),
  memory = 5,
  eps = .Machine$double.eps
) {
  memory <- if (preconditioner$type == "l-bfgs") memory
  make_direction(list(
    cg_update = cg_update,
    eps = eps,
    init = function(opt, stage, sub_stage, par, fg, iter) {
      if (preconditioner$type == "l-bfgs") {
        sub_stage$preconditioner <- lbfgs_history(memory)
      }
      sub_stage$value <- rep(0, length(par))
      sub_stage$pm_old <- rep(0, length(par))

      list(opt = opt, sub_stage = sub_stage)
    },
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      gm <- get_gr_curr(opt, iter)
      gm_old <- opt$cache$gr_old
      pm_old <- sub_stage$pm_old

      pc <- prepare_preconditioner(preconditioner, opt, sub_stage, gm, par, fg)
      sub_stage <- pc$sub_stage
      wm <- if (is.null(pc$apply)) gm else pc$apply(gm)
      pm <- -wm
      if (!is.null(gm_old)) {
        beta <- sub_stage$cg_update(
          gm,
          gm_old,
          pm_old,
          sub_stage$eps,
          wm = wm,
          preconditioner = pc$apply
        )
        # Keep the historical unscaled restart for L-BFGS.
        restart_gradient <- if (preconditioner$type == "l-bfgs") gm else wm
        if (!is.finite(beta)) {
          pm <- -restart_gradient
        } else {
          pm <- pm + (beta * pm_old)
          descent <- dot(gm, pm)
          if (!is.finite(descent) || descent >= 0) {
            pm <- -restart_gradient
          }
        }
      }

      sub_stage$value <- pm

      list(opt = pc$opt, sub_stage = sub_stage)
    },
    # A momentum restart only resets momentum. FR, for example, uses
    # this direction again even when the complete proposal was vetoed.
    finish = function(sub_stage, step, stage) {
      sub_stage$pm_old <- sub_stage$value
      sub_stage
    },
    uses_history = TRUE
  ))
}


# CG update formulae, grouped according to their numerators similar to the
# discussion in Hager and Zhang's survey paper
#
# The FR, CD and DY updates are all susceptible to "jamming": they can end up
# with very small step sizes and make little progress.
#
# Preconditioned expressions are based off those given by the Hager-Zhang
# CG survey (2006), L-CG_DESCENT paper (2013) and damped CG paper by
# Al-Baali, Caliciotti, Fasano and Roma (2017), except for preconditioned
# LS, DY and PR-FR which I haven't seen explicitly written down, but which
# it is easy to derive from the other examples.

# Fletcher-Reeves update.
fr_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  if (!is.null(preconditioner)) {
    if (is.null(wm)) {
      wm <- preconditioner(gm)
    }
    wm_old <- preconditioner(gm_old)
  } else {
    if (is.null(wm)) {
      wm <- gm
    }
    wm_old <- gm_old
  }
  dot(gm, wm) / (dot(gm_old, wm_old) + eps)
}

# Conjugate Descent update due to Fletcher.
cd_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  if (!is.null(preconditioner)) {
    if (is.null(wm)) {
      wm <- preconditioner(gm)
    }
  } else {
    if (is.null(wm)) {
      wm <- gm
    }
  }
  dot(-gm, wm) / (dot(pm_old, gm_old) + eps)
}

# The Dai-Yuan update.
dy_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  ym <- gm - gm_old
  if (!is.null(preconditioner)) {
    if (is.null(wm)) {
      wm <- preconditioner(gm)
    }
  } else {
    if (is.null(wm)) {
      wm <- gm
    }
  }
  dot(gm, wm) / (dot(pm_old, ym) + eps)
}

# HS, PR and LS share a numerator. According to Hager and Zhang, they
# perform better in practice than the FR, CD and DY updates, despite less
# being known about their provable global convergence properties.

# The Hestenes-Stiefel update.
hs_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  ym <- gm - gm_old
  if (!is.null(preconditioner)) {
    if (is.null(wm)) {
      wm <- preconditioner(gm)
    }
  } else {
    wm <- gm
  }
  dot(ym, wm) / (dot(pm_old, ym) + eps)
}

# An "HS+" modification of Hestenes-Stiefel, in analogy to the "PR+" variant of
# Polak-Ribiere suggested by Powell. As far as I can tell, Hager and Zhang
# suggested this modification.
# Hager, W. W., & Zhang, H. (2006).
# A survey of nonlinear conjugate gradient methods.
# *Pacific journal of Optimization*, *2*(1), 35-58.
hs_plus_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  beta <- hs_update(
    gm,
    gm_old,
    pm_old,
    eps,
    wm = wm,
    preconditioner = preconditioner
  )
  max(0, beta)
}

# The Polak-Ribiere method for updating the CG direction. Also known as
# Polak-Ribiere-Polyak (PRP)
pr_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  ym <- gm - gm_old
  if (!is.null(preconditioner)) {
    if (is.null(wm)) {
      wm <- preconditioner(gm)
    }
    wm_old <- preconditioner(gm_old)
  } else {
    if (is.null(wm)) {
      wm <- gm
    }
    wm_old <- gm_old
  }
  dot(wm, ym) / (dot(gm_old, wm_old) + eps)
}

# The "PR+" update due to Powell. Polak-Ribiere update, but if negative,
# restarts the CG from steepest descent. Prevents a possible lack of
# convergence when using a Wolfe line search.
pr_plus_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  beta <- pr_update(
    gm,
    gm_old,
    pm_old,
    eps,
    wm = wm,
    preconditioner = preconditioner
  )
  max(0, beta)
}

# Liu-Storey update
ls_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  ym <- gm - gm_old
  if (!is.null(preconditioner)) {
    if (is.null(wm)) {
      wm <- preconditioner(gm)
    }
  } else {
    if (is.null(wm)) {
      wm <- gm
    }
  }
  dot(-ym, wm) / (dot(pm_old, gm_old) + eps)
}

# Hager-Zhang update as used in CG_DESCENT, theta = 2
hz_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  ym <- gm - gm_old
  if (!is.null(preconditioner)) {
    vm <- preconditioner(ym)
    if (is.null(wm)) {
      wm <- preconditioner(gm)
    }
  } else {
    vm <- ym
    if (is.null(wm)) {
      wm <- gm
    }
  }
  ipy <- 1 / (dot(pm_old, ym) + eps)
  (dot(ym, wm) * ipy) - 2 * dot(ym, vm) * ipy * dot(pm_old, gm) * ipy
}

# "Restricted" Hager-Zhang update as used in CG_DESCENT to ensure
# convergence. Analogous to the PR+ and HS+ updates, but dynamically adjusts
# the lower bound as convergence occurs. Choice of eta is from the CG_DESCENT
# paper
hz_plus_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  beta <- hz_update(
    gm,
    gm_old,
    pm_old,
    eps,
    wm = wm,
    preconditioner = preconditioner
  )
  eta <- 0.01
  eta_k <- -1 / (norm2(pm_old) * min(eta, norm2(gm_old)))
  max(eta_k, beta)
}

# Hager and Zhang (2013), (2.8) and (2.10) with P = I, theta = 1
# and eta = 0.4. An additive epsilon would change beta for small gradients.
hz2013_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  ym <- gm - gm_old
  py <- dot(pm_old, ym)
  pp <- dot(pm_old)
  if (!is.finite(py) || py <= 0 || !is.finite(pp) || pp <= 0) {
    return(NA_real_)
  }
  beta <- (dot(ym, gm) - dot(ym) * (dot(pm_old, gm) / py)) / py
  lower <- 0.4 * dot(pm_old, gm_old) / pp
  if (!is.finite(beta) || !is.finite(lower)) {
    return(NA_real_)
  }
  max(beta, lower)
}

# The PR-FR update suggested by Gilbert and Nocedal (1992)
prfr_update <- function(
  gm,
  gm_old,
  pm_old,
  eps = .Machine$double.eps,
  wm = NULL,
  preconditioner = NULL
) {
  bpr <- pr_update(
    gm,
    gm_old,
    pm_old,
    eps = eps,
    wm = wm,
    preconditioner = preconditioner
  )
  bfr <- fr_update(
    gm,
    gm_old,
    pm_old,
    eps = eps,
    wm = wm,
    preconditioner = preconditioner
  )
  if (!is.finite(bpr) || !is.finite(bfr)) {
    # Let the direction builder restart without comparing NaN coefficients.
    return(NA_real_)
  }
  if (bpr < -bfr) {
    beta <- -bfr
  } else if (abs(bpr) <= bfr) {
    beta <- bpr
  } else if (bpr > bfr) {
    beta <- bfr
  } else {
    stop("Problem in PR-FR Update")
  }
  beta
}
