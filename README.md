# NDG-FEM

## Introduction

This software uses Nodal Discontinuous Galerkin Finite Element Methods (NDG-FEM) to solve various hydraulic problems. 
The software is written in Matlab and C languages and uses OpenMP for parallelizing.
The simulation results are stored in the NetCDF files, while the visualization is also supported by Matlab.

## Install

Part of the software codes are written in C Mex functions.
Before the users start their simulation, these C functions need to be compiled first.
Running `NdgSetup.m` compiles all mex files and adds the required folders to the
search path; run `NdgClear.m` to undo both.

### 1. Linux

* install GCC with OpenMP support
* configure `gcc` as the default C compiler for Matlab (`mex -setup C`)
* run script `NdgSetup.m`

### 2. Windows

* Install TDM-GCC software, including OpenMP package
* configure TDM-GCC as the default compiler for Matlab
* run script `NdgSetup.m`

### 3. OS X

* Install Intel C compiler
* configure `icc` as the default compiler for Matlab
* run script `NdgSetup.m`

## Usages

Change the working directory to the repository root and run `NdgSetup` once.
Use following commands to run and visualize a two-dimensional advection problem

```
adv = ConstAdvUniformMesh2d( 1, 60, enumStdCell.Quad );
adv.matSolve();
visual = makeVisualizationFromNdgPhys( adv );
visual.drawResult( adv.fphys{1}(:, :, 1) );
```

The results of `matSolve` are also written to NetCDF files (`<case>.<m>-<N>/`),
which can be read back for post-processing, e.g.

```
pos = makeNdgPostProcessFromNdgPhys( adv );
err2 = pos.evaluateNormErr2( adv.fphys, adv.evaluateExactField(adv.ftime) );
```

### Shallow water equations

The `Application/SWE` layer provides 1-D and 2-D shallow-water solvers
in two formulations: the conventional one (with wet/dry capability) and
the pre-balanced (well-balanced) one. The dam-break family on rotating
uniform channels is the natural entry point:

```
% conventional formulation: wet bed (shock over h1 = 2) or dry bed
wet = DamBreakWetUniformMesh2d( 2, 8, enumStdCell.Tri, 0 );   % runs to t = 20
dry = DamBreakDryUniformMesh2d( 2, 8, enumStdCell.Tri, 0 );   % runs to t = 20
% pre-balanced formulation: planar or separated wet regions
plan = DamBreakPlanUniformMesh2d( 2, 8, enumStdCell.Tri );    % runs to t = 2
sep  = DamBreakSepUniformMesh2d( 2, 8, enumStdCell.Tri );    % runs to t = 6
wet.matSolve();
```

All four 2-D variants — and their 1-D counterparts
`DamBreakWetUniformMesh1d( 2, 200 )` and
`DamBreakDryUniformMesh1d( 2, 200 )` — share the exact Riemann
solution of `getExactDamBreak1d` through their `getExactFunction`
method, so a run can be validated against it directly.

Wet/dry fronts are stabilized by three safeguards in the
conventional formulation: the positivity scaling of the depth in
`matEvaluatePostFunc`, a velocity cap at the local characteristic
speed on dry-front nodes, and Kurganov–Petrova desingularized
velocities in the flux evaluation (exactly `q/h` for wet nodes,
vanishing smoothly as the depth approaches the dry threshold).

### Slope limiters

The available slope limiters depend on the mesh dimension: 1-D meshes
support TVB (which requires the `limiterParameter` option) and BJ,
2-D meshes support Vert (the default for the dam-break family) and
BJ, and 3-D meshes currently support no limiter besides `None`.
Unsupported combinations raise a descriptive error at setup time
instead of failing with an undefined-class message.

## Tests

Two regression entry points are provided (run them from anywhere with
`run( fullfile( <repo>, <entry point> ) )`):

- `NdgTest.m` — the full regression: every unit-test suite plus a 1d
  end-to-end smoke test, including the SWE application layer.
- `NdgQuickTest.m` — the quick regression of the core framework only
  (standard cells, meshes, edges, limiters, advection weak form, mesh
  utilities; no SWE), which completes in well under a minute.

The core mex extensions all ship pure-MATLAB fallbacks alongside the
compiled binaries, so both regressions run on installations with and
without the mex builds; when the binaries are present they take
precedence.

A local `pre-push` hook that runs the quick regression before every
push (and blocks the push on failure) can be installed with

```
cp .githooks/pre-push .git/hooks/pre-push && chmod +x .git/hooks/pre-push
```

## Documentation

The `doc/` folder holds the Chinese-language guides:

* [doc/main.md](doc/main.md) - overview and index
* [doc/ndg_mesh_intro.md](doc/ndg_mesh_intro.md) - `NdgMesh` object and properties
* [doc/ndg_postprocess.md](doc/ndg_postprocess.md) - `NdgPostProcess` post-processing chain
* [doc/ndg_nesting_obc.md](doc/ndg_nesting_obc.md) - one-way nesting workflow (ChannelOBC benchmark)

An API reference can be generated with Doxygen (requires the m2cpp filter
shipped in `thirdParty/doxygenMatlab`):

```
 doxygen doxyfileNDGFEM
```

which writes the HTML pages to `doc/html` (git-ignored).

## Acknowledgment

This software is inspired by _Nodal Discontinuous Galerkin Methods Algorithms, Analysis, and Applications Texts in Applied Mathematics_ (Hesthaven and Tim Warburton, 2008), please refer to [NodalDG](http://www.caam.rice.edu/~timwar/Book/NodalDG.html) for more details.
