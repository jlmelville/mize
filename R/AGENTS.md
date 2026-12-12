# Extending the optimizer

Start with the state machine in [R/life_cycle.R](life_cycle.R).
Both the batch loop and stateful callers use [mize_step()](mize_state.R).
A step may run without a summary. Keep callback accounting and validity of
cached observations independent of logging and convergence checks.

- Add numerical choices in [the factory](mize_factory.R). A step rule
  can request the previous gradient and displacement with `uses_history`.
  Keep a method's modes in its own direction or step-size component.
- Use `calculate()` for a proposal and `finish()` for changes that depend on
  acceptance. A restart restores the point and resets momentum. A hard stop
  skips `finish()`. Both retain spent evaluations.
- [test_lifecycle.R](../tests/testthat/test_lifecycle.R) has a two-mode example
  and illegal transitions. If an error points to a component, check its
  result and the state it received before changing the shared transition.
  Exercise the method through its factory, including restart or budget
  exhaustion and a checkpoint when it carries history.
