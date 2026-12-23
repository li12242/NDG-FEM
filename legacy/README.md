# Legacy code

This folder archives superseded implementations that are kept for reference
only. They are NOT added to the MATLAB path by `NdgSetup` and are no longer
maintained.

- `SWE1D/` — the original standalone 1-D shallow-water solver suite
  (`@swe1d`, `@swe1d_fpb`, `@swe1d_trihump`, `@swe1d_tsunami`). It has been
  replaced by `Application/SWE/SWE1d/` in the current framework.
- `Conv1d/`, `Conv2d/`, `NConv2D/` — the original convection/diffusion
  benchmark suites (`@conv1d*`, `@conv2d*`, `@nconv2d*` and the
  `Convection1d_*` driver scripts). All of them build on the retired
  `ndg_lib`/`StdRegions`/`MultiRegions`/`Utilities.NetcdfClass` framework
  and can no longer run; their benchmarks have been replaced by the
  classes under `Application/Advection/Advection1d`/`Advection2d`. The
  convergence-study driver that used to sit next to them lives on as
  `Application/Advection/Advection2d/Benchmark/runAdvRotationConvergence.m`.
