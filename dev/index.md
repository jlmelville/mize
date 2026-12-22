# mize

[![R-CMD-check](https://github.com/jlmelville/mize/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jlmelville/mize/actions/workflows/R-CMD-check.yaml)
[![codecov](https://codecov.io/github/jlmelville/mize/graph/badge.svg?token=v14HaDPD2g)](https://codecov.io/github/jlmelville/mize)
[![CRAN
status](https://www.r-pkg.org/badges/version/mize)](https://cran.r-project.org/package=mize)
[![CRAN monthly
downloads](https://cranlogs.r-pkg.org/badges/mize)](https://cran.r-project.org/package=mize)
[![CRAN total
downloads](https://cranlogs.r-pkg.org/badges/grand-total/mize)](https://cran.r-project.org/package=mize)
[![Last
commit](https://img.shields.io/github/last-commit/jlmelville/mize)](https://github.com/jlmelville/mize)

Unconstrained numerical optimization algorithms implemented in R.

`mize` can be used as a standalone optimizer like
[`stats::optim()`](https://rdrr.io/r/stats/optim.html), or it can be
integrated into other packages by creating a stateful optimizer and
handling iterations, convergence, and logging externally.

`mize` includes Broyden-Fletcher-Goldfarb-Shanno (BFGS), limited-memory
BFGS (L-BFGS), symmetric rank-one (SR1), conjugate gradient (CG),
truncated Newton, and momentum methods such as Nesterov accelerated
gradient (NAG). CG and truncated Newton support preconditioning. The
development version also offers spectral steps for steepest descent.

## Installation

``` r

install.packages("mize")
```

Install the development version from GitHub with:

``` r

# install.packages("pak")
pak::pak("jlmelville/mize")
```

## Quick Start

``` r

library(mize)

rosenbrock_fg <- list(
  fn = function(x) {
    100 * (x[2] - x[1] * x[1])^2 + (1 - x[1])^2
  },
  gr = function(x) {
    c(
      -400 * x[1] * (x[2] - x[1] * x[1]) - 2 * (1 - x[1]),
      200 * (x[2] - x[1] * x[1])
    )
  }
)

res <- mize(c(-1.2, 1), rosenbrock_fg, method = "L-BFGS")
res$par
res$f
```

For stateful optimization, retain the updated optimizer and stop when it
reports a terminal state:

``` r

par <- c(-1.2, 1)
opt <- make_mize(
  method = "L-BFGS",
  par = par,
  fg = rosenbrock_fg,
  max_iter = 30
)

while (!opt$is_terminated) {
  par_old <- par
  step <- mize_step(opt, par, rosenbrock_fg)
  opt <- step$opt
  par <- step$par
  if (opt$is_terminated) {
    break
  }

  step_info <- mize_step_summary(
    opt,
    par,
    rosenbrock_fg,
    par_old = par_old
  )
  opt <- step_info$opt
  if (opt$is_terminated) {
    break
  }

  opt <- check_mize_convergence(step_info)
}

opt[c("status", "converged", "terminate")]
```

## Documentation

The [package website](https://jlmelville.github.io/mize/) covers the
CRAN release. Start with these guides and the function reference.

- [Getting
  started](https://jlmelville.github.io/mize/articles/mize.html)
- [Choosing methods and
  tuning](https://jlmelville.github.io/mize/articles/methods.html)
- [Convergence](https://jlmelville.github.io/mize/articles/convergence.html)
- [Stateful
  optimization](https://jlmelville.github.io/mize/articles/stateful.html)
- [Metric MDS](https://jlmelville.github.io/mize/articles/mmds.html)
- [Function
  reference](https://jlmelville.github.io/mize/reference/index.html)

The CRAN package also includes the main vignettes.

If you installed from GitHub, use the [development
documentation](https://jlmelville.github.io/mize/dev/). It includes
guides to [spectral
steps](https://jlmelville.github.io/mize/dev/articles/spectral.html) and
[preconditioning CG and truncated
Newton](https://jlmelville.github.io/mize/dev/articles/preconditioning.html),
plus [what to try when a fit looks
wrong](https://jlmelville.github.io/mize/dev/articles/troubleshooting.html).

## See also

The Wolfe line searches use conversions of Mark Schmidt’s [minFunc
routines](https://www.cs.ubc.ca/~schmidtm/Software/minFunc.html), Carl
Edward Rasmussen’s [Matlab
code](https://gaussianprocess.org/gpml/code/matlab/doc/), and Dianne
O’Leary’s Matlab translation of the [More-Thuente line
search](https://www.cs.umd.edu/users/oleary/software/) algorithm from
[MINPACK](https://www.netlib.org/minpack/).

I also maintain the
[funconstrain](https://github.com/jlmelville/funconstrain) package,
which contains test problems for numerical optimization.

## License

[BSD 2-Clause](https://opensource.org/licenses/BSD-2-Clause).

## Acknowledgments

I am grateful to Hans Werner Borchers, who provided assistance and
encouragement in getting mize onto CRAN.
