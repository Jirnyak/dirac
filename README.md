# dirac

One electron obeying the time-dependent Dirac equation

    i hbar dPsi/dt = [ c alpha.p + beta m c^2 + V(r) ] Psi

in a periodic Cartesian box, in one, two or three dimensions (an axis with a
single grid point is switched off). Four components, no second quantisation,
no spin-orbit term put in by hand. What is assumed and what follows is in
`docs/theory.pdf`.

## Build and check

    cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
    cmake --build build
    ./build/dirac_test        # prints every measured number next to its limit

## Run

    ./build/dirac_sim --help

    # electron at rest, physical c, 1D: the packet spreads, nothing else moves
    ./build/dirac_sim

    # the same with empty lower components: carries the Zitterbewegung sector
    ./build/dirac_sim --packet naive

    # moving packet, spin down
    ./build/dirac_sim --k0 0 0 2 --spin 0 0 -1 --r0 0 0 -20 --dt 0.02 --steps 800

    # 2D: packet passing a round well; spin up and down are deflected oppositely
    ./build/dirac_sim --n 64 32 1 --L 32 16 1 --c 10 --r0 -6 0 0 --k0 2 0 0 \
        --pot gauss V0=-0.1 w=1.5 --steps 6000 --every 1000

    # 3D: helical channel with a detector slab behind it
    ./build/dirac_sim --n 32 32 64 --L 16 16 32 --c 10 \
        --pot helix V0=-4 w=1.5 R=2 pitch=16 --r0 2 0 0 --sigma 0.6 1 1 \
        --k0 0 0.618 0.786 --spin 1 0 0 --probe z 6 14

The time series goes to stdout as CSV (or `--series FILE`); `--snap FILE`
writes the final density, current, spin density and potential on the grid.

The potential is a sum of named terms, `--pot SHAPE name=value ...`, repeated
as often as needed; `--help` lists the shapes and their parameters. For
example a helical channel crossed by a potential step (an axial dipole layer):

    --pot helix V0=-4 w=1.5 R=2 pitch=16 --pot slab V0=0.15 w=0.5 s0=7.5 len=10

A new shape is one function and one row of the table `kShapes` in
`src/potential.hpp`; nothing else changes.

## What is measured

Every output row carries, besides norm, energy, position, width and velocity:

| columns | meaning |
|---|---|
| `sx sy sz` | `<Sigma>`; its direction also moves with the momentum distribution |
| `mx my mz` | mean spin (rest-frame spin of every momentum component): use this to follow a spin rotation |
| `lx ly lz` | orbital angular momentum about `--origin`; `L + Sigma/2` is what the equation conserves |
| `ox oy oz` | spin precession rate that first-order (Pauli) theory predicts for this wave function |
| `soc_factor` | relativistic reduction of the spin-orbit coefficient for the momenta present |
| `p_minus` | weight of negative-energy solutions; the one-electron reading holds while it is small |

## Numerical experiments

- `examples/ring_current.sh` - an electron on the p-like state of a round well
  (a ring current, `--vortex 1`): the spin-orbit rate of the full equation
  against first-order theory as the well becomes relativistic.
- `examples/helix_spin.sh` - an electron guided along a helical channel with
  its spin across the motion, for several values of `c`, both handednesses and
  a straight channel as control: does the rate scale as `1/c^2`?
- `examples/helix_width.sh` - the same helix made narrower and narrower, on a
  finer grid, with the packet shaped as a cigar along the channel (`--cigar`).

## Layout

| file | content | on a GPU |
|---|---|---|
| `src/core.hpp` | complex number, parameters, grid, four-component field | data layout |
| `src/split.hpp` | split-operator step, exact free evolution (main integrator) | two pointwise kernels + FFT |
| `src/fft.hpp` | Fourier transform over the active axes | replaced by cuFFT |
| `src/rhs.hpp` | finite-difference right-hand side | stencil kernel |
| `src/rk4.hpp` | Runge-Kutta 4 (cross-check of the main integrator) | pointwise kernels |
| `src/observe.hpp` | densities, expectation values, mean spin, angular momentum, Pauli rate, detector | reductions (+ FFT) |
| `src/init.hpp` | initial wave packet | host |
| `src/potential.hpp` | potential as a sum of named shapes (table `kShapes`) | host |
| `src/main.cpp` | command line, time loop, output | host |
| `tests/test_dirac.cpp` | checks against independent references | - |

All memory is allocated before the time loop.

## Time step

- Split-operator, `V = 0`: exact for any step.
- Split-operator, `V != 0`: the error scales as `(2 m c^2 dt / hbar)^2`; the
  default keeps that phase at 0.2.
- RK4: damps the negative-energy components by `x^6/72` per step,
  `x = 2 m c^2 dt / hbar`; the program prints the expected loss.

At the physical `c = 137.036` this means `dt ~ 5e-6` atomic units. Lowering
`c` enlarges all relativistic effects and is the natural scan parameter.
