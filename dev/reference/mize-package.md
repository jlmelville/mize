# mize: Unconstrained Numerical Optimization Algorithms

Unconstrained optimization in R using conjugate gradient (CG),
Broyden-Fletcher-Goldfarb-Shanno (BFGS), limited-memory BFGS (L-BFGS),
symmetric rank-one (SR1), truncated Newton and momentum methods.
Supports spectral steps and preconditioning for CG and truncated Newton.
Run a complete optimization or control individual iterations.

## Details

Supply an objective function and its gradient to
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md) to
run a complete optimization. For a worked example, including how to
check the gradient with
[`check_mize_gradient()`](https://jlmelville.github.io/mize/dev/reference/check_mize_gradient.md),
see
[`vignette("mize", package = "mize")`](https://jlmelville.github.io/mize/dev/articles/mize.md).

To control the iterations yourself, pass `par` and `fg` to
[`make_mize()`](https://jlmelville.github.io/mize/dev/reference/make_mize.md)
or initialize the optimizer later with
[`mize_init()`](https://jlmelville.github.io/mize/dev/reference/mize_init.md).
Use
[`mize_step()`](https://jlmelville.github.io/mize/dev/reference/mize_step.md)
to advance one iteration. Keep the updated optimizer and parameters
together between steps. See
[`vignette("stateful", package = "mize")`](https://jlmelville.github.io/mize/dev/articles/stateful.md)
for the full loop.

See
[`vignette("methods", package = "mize")`](https://jlmelville.github.io/mize/dev/articles/methods.md)
for help choosing a method and line search. For more on step sizes and
search directions, see
[`vignette("spectral", package = "mize")`](https://jlmelville.github.io/mize/dev/articles/spectral.md)
and
[`vignette("preconditioning", package = "mize")`](https://jlmelville.github.io/mize/dev/articles/preconditioning.md).

If the optimizer stops at a poor fit, the [troubleshooting
guide](https://jlmelville.github.io/mize/dev/articles/troubleshooting.html)
shows how to check convergence and scale the parameters and objective.

## See also

Useful links:

- <https://jlmelville.github.io/mize/>

- <https://github.com/jlmelville/mize>

- Report bugs at <https://github.com/jlmelville/mize/issues>

## Author

**Maintainer**: James Melville <jlmelville@gmail.com>

Authors:

- James Melville <jlmelville@gmail.com>
