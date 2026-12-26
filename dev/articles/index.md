# Articles

### Package guides

- [Getting
  started](https://jlmelville.github.io/mize/dev/articles/mize.md):

- [Choosing methods and
  tuning](https://jlmelville.github.io/mize/dev/articles/methods.md):

- [Gauss-Newton for nonlinear least
  squares](https://jlmelville.github.io/mize/dev/articles/gauss-newton.md):

  Use the Jacobian of the residuals to supply curvature to mize. See how
  diagonal damping can improve a growth curve fit and make tomorrow’s
  forecast worse.

- [Spectral
  steps](https://jlmelville.github.io/mize/dev/articles/spectral.md):

- [Preconditioning CG and truncated
  Newton](https://jlmelville.github.io/mize/dev/articles/preconditioning.md):

- [Convergence](https://jlmelville.github.io/mize/dev/articles/convergence.md):

- [What to try when a fit looks
  wrong](https://jlmelville.github.io/mize/dev/articles/troubleshooting.md):

  Diagnose a nearly flat Poisson fit, choose parameter and objective
  scales from the data, and check the predictions returned by mize.

- [Stateful
  optimization](https://jlmelville.github.io/mize/dev/articles/stateful.md):

- [Metric MDS](https://jlmelville.github.io/mize/dev/articles/mmds.md):

### Background notes

- [Composing optimizers with
  mize](https://jlmelville.github.io/mize/dev/articles/composing-optimizers.md):

  Try two search directions from the same point on Wood’s function. Then
  use the steps taken by conjugate gradient to start L-BFGS in a
  subspace and take a preconditioned step back out, as in L-CG_DESCENT.

- [Nesterov Accelerated Gradient and
  Momentum](https://jlmelville.github.io/mize/dev/articles/nesterov.md):

  Background notes on Nesterov accelerated gradient and its relationship
  to momentum methods.

- [Quasi-Hyperbolic
  Momentum](https://jlmelville.github.io/mize/dev/articles/qhm.md):

  Background notes connecting quasi-hyperbolic momentum to classical and
  Nesterov momentum.
