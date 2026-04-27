# Embedded Poisson Examples with Basilisk

This repository contains small [Basilisk](http://basilisk.fr/) examples for
solving a Poisson/Laplace problem in a domain with an embedded circular solid.
The examples show both a two-dimensional Cartesian setup and an axisymmetric
setup using Basilisk's embedded-boundary and multigrid Poisson solvers.

## Files

- `embedPoisson2D.c` - Cartesian two-dimensional embedded-boundary Poisson
  solve.
- `embedPoissonAxi.c` - Axisymmetric embedded-boundary Poisson solve with mesh
  adaptation.
- `Makefile` - Build rules using Basilisk's `Makefile.defs`.

## Problem Setup

Both examples solve a homogeneous Poisson problem,

```text
div(alpha grad(phi)) = 0
```

with an embedded circular solid represented through Basilisk volume fractions.
The boundary conditions are:

- `phi = 0` on the top, left, and right outer boundaries.
- `d phi / dn = 0` on the bottom boundary.
- `phi = 1` on the embedded circular boundary.

The 2D example uses Cartesian embedded fractions directly as metric fields. The
axisymmetric example includes `axi.h` and rebuilds the cell and face metrics
after initialization and after every adaptive mesh update.

## Requirements

Install Basilisk and make sure the `BASILISK` environment variable points to the
Basilisk source directory. A typical shell setup is:

```sh
export BASILISK=$HOME/basilisk/src
export PATH=$BASILISK:$PATH
```

The examples are compiled with:

- optimization enabled (`-O2`)
- dimensional checks disabled (`-disable-dimensions`)
- Jacobi smoothing selected for the multigrid solver (`-DJACOBI=1`)

## Building and Running

From the repository directory:

```sh
make embedPoisson2D
./embedPoisson2D
```

or:

```sh
make embedPoissonAxi
./embedPoissonAxi
```

You can also remove generated binaries and Basilisk build products with:

```sh
make clean
```

## Outputs

Each run writes:

- `fields.dat` - final embedded solid fraction and solution field.
- `phi.png` - rendered view of the final scalar field and embedded boundary.

The axisymmetric run also writes:

- `line.dat` - sampled values of `phi` along `x = 0`, starting at the embedded
  boundary radius and moving outward in the radial direction.

## Notes

These scripts advance only over a short pseudo-time interval. The relevant
solution is obtained from the elliptic Poisson solve performed during the event
loop, not from a transient evolution equation.
