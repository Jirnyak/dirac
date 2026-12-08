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

The simulator needs nothing but a C++17 compiler. The window is optional:

    cmake -S . -B build -G Ninja -DDIRAC_GUI=ON     # needs SDL2 and OpenGL;
    cmake --build build                             # fetches Dear ImGui and ImPlot

## A run is a config file

Every number that defines a run has a name. A config file is a list of
`name = value` lines; the same names are the options of the command line,
which override the file:

    ./build/dirac_sim --help                        # every parameter, with its default
    ./build/dirac_sim configs/well.cfg              # run a file
    ./build/dirac_sim configs/well.cfg --c 5 --spin 0 0 -1 --save mine.cfg

    # configs/well.cfg
    n = 64 64 1                     # points per axis; 1 switches the axis off
    L = 32 32 1                     # box lengths
    c = 10
    r0 = -6 0 0
    k0 = 2 0 0
    spin = 0 0 1
    packet = gauss sx=1.5 sy=1.5    # the envelope of the initial packet
    pot = gauss V0=-0.1 w=1.5       # a term of the potential; repeat to add terms
    span = 6                        # total time
    rows = 60                       # output rows
    probe_axis = y                  # a detector slab, 3 <= y < 8
    probe_lo = 3
    probe_hi = 8

The time series goes to stdout as CSV (or to the file named by `series`);
`snap` names a file for the final density, current, spin density and potential
on the grid. The exact configuration of a run is repeated at the top of its
log (stderr), in the same form.

Ready-made runs are in `configs/`:

| file | what it shows |
|---|---|
| `free.cfg` | a free electron at rest, physical `c`, 1D: the packet spreads |
| `zitterbewegung.cfg` | a packet with empty lower components at `c = 1`: the trembling and its cause |
| `well.cfg` | 2D, a packet passing through a shallow round well: spin up and down are deflected oppositely |
| `flyby.cfg` | 2D, a packet hitting a narrow deep well, with a detector |
| `ring_current.cfg` | 2D, the stationary p-like state of a round well (energy filter) |
| `ring_core.cfg` | 2D, a ring current in a soft-core Coulomb potential |
| `helix_spin.cfg` | 3D, an electron guided along a helical channel |
| `helix_width.cfg` | 3D, the same channel made narrow, on a finer grid (slow) |

The run has three ingredients, and the code keeps them apart:

- **the initial state** - a packet: where it is, how it moves, its spin, and
  an envelope chosen from the table `kEnvelopes` in `src/packet.hpp`;
- **the local term** `V(r)` - a sum of terms, each a shape from the table
  `kShapes` in `src/potential.hpp` with its own numbers;
- **the kinetic operator** `T = c alpha.p + (beta - 1) m c^2` - one fixed
  kernel, `src/kinetic.hpp`.

A new envelope or a new shape of potential is one function and one row of its
table; the command line, the config files, the help text and the window pick
it up from there.

## The window

    ./build/gui/dirac_gui configs/well.cfg          # from the top of the repository

On the left, every parameter of the run, drawn from the same tables as the
command line, and the same config files, loaded and saved. On the right, the
wave function of the run - any of `rho`, `j`, `s`, `V` on the line of a 1D
grid, the plane of a 2D grid, or a plane through a 3D grid (cut at a point or
integrated across) - and two plots of the observables against time.
`Run` starts a run of the parameters as they stand; with `keep earlier runs`
the rows of the runs before stay in the plots, each named by what it changed.
A plot showing a single observable tells the runs apart by colour.

The window keeps the wave function of every output row (the film), so the
run can be looked at again while it goes on and when it is over. The strip
under the picture shows the time of the picture: drag it to any moment of the
run, or step with the arrow keys; `Play` shows the run from its beginning in
the number of seconds set at the right, once or in a loop. A line in the plots
of observables marks the moment shown. The field and the plane can be changed
at any moment of the film. The film takes up to 1 GB; of a run too large for
that, equally spaced rows are kept. The space bar pauses the run while it is
going and plays or stops the film afterwards.

The run lives on a thread of its own and is the same sequence of engine calls
as `dirac_sim` makes, so the numbers are the same; `series` and `snap` are
written when the run is over. `dirac_gui a.cfg b.cfg --run --shot fig.bmp`
runs the files one after another, keeps them all in the plots, writes the
window to a picture and leaves.

## What is measured

Every output row carries (columns are named in the first line of the CSV):

| columns | meaning |
|---|---|
| `energy`, `kinetic`, `potential` | energy counted from `m c^2`; the kinetic part is exact (Fourier space) |
| `x y z`, `wx wy wz`, `vx vy vz` | mean position, rms widths, `<c alpha>` |
| `sx sy sz` | `<Sigma>`; its direction also moves with the momentum distribution |
| `mx my mz` | mean spin (rest-frame spin of every momentum component): use this to follow a spin rotation |
| `lx ly lz` | orbital angular momentum about `origin`; `L + Sigma/2` is what the equation conserves |
| `rate_x rate_y rate_z` | spin precession rate that first-order (Pauli) theory predicts for this wave function |
| `turn_*`, `first_*` | angle by which the mean spin has turned so far, and the time integral of `rate_*`; their ratio compares the full equation with first order |
| `soc_factor` | relativistic reduction of the spin-orbit coefficient for the momenta present |
| `lower`, `p_minus` | weight of the lower components; weight of negative-energy solutions - the one-electron reading holds while the latter is small |
| `probe_norm`, `probe_s*`, `flux_lo`, `flux_hi` | the detector slab: probability inside, spin inside, current through its two faces |

`filter_tau` first turns the packet into a stationary state of the potential
(its part within `hbar / filter_tau` of its own mean energy), using only the
time evolution; see `src/filter.hpp`.

## Numerical experiments

Each script runs one of the config files above for a set of values of `c`,
depths, widths or spins, and prints a table.

- `examples/flyby.sh` - an electron flying past a narrow deep well: how
  unequally spin up and spin down are scattered to the two sides, against the
  depth of the well and against `c`.
- `examples/ring_current.sh` - an electron on the p-like level of a round well
  (a ring current): the exact spin-orbit splitting of that level, from the
  energies of the two stationary states, against first-order theory.
- `examples/ring_core.sh` - the same ring current in a potential with a core
  that keeps getting steeper (soft-core Coulomb).
- `examples/helix_spin.sh` - an electron guided along a helical channel with
  its spin across the motion, for several values of `c`, both handednesses and
  a straight channel as control.
- `examples/helix_width.sh` - the same helix made narrower and narrower, on a
  finer grid (slow on one processor).

## Layout

| file | content | on a GPU |
|---|---|---|
| `src/core.hpp` | complex number, parameters, grid, four-component field | data layout |
| `src/kinetic.hpp` | the kinetic operator `T` in Fourier space and its exponential | pointwise kernel |
| `src/potential.hpp` | the local term `V` as a sum of named shapes (table `kShapes`) | host |
| `src/packet.hpp` | the initial packet; its envelopes (table `kEnvelopes`) | host |
| `src/split.hpp` | split-operator step, exact free evolution (main integrator) | two pointwise kernels + FFT |
| `src/fft.hpp` | Fourier transform over the active axes | replaced by cuFFT |
| `src/rhs.hpp` | finite-difference right-hand side | stencil kernel |
| `src/rk4.hpp` | Runge-Kutta 4 (cross-check of the main integrator) | pointwise kernels |
| `src/observe.hpp` | densities, expectation values, mean spin, angular momentum, Pauli rate, detector | reductions (+ FFT) |
| `src/filter.hpp` | energy filter: stationary states from the time evolution | pointwise kernel |
| `src/params.hpp` | every parameter, described once: the table behind the command line, the config files, the help and the window | host |
| `src/run.hpp` | the engine: one run from a configuration to rows of observables | host |
| `src/main.cpp` | `dirac_sim`: command line and output | host |
| `gui/session.hpp` | a run on a thread of its own, and the film of its rows | host |
| `gui/main.cpp` | `dirac_gui`: the window | host |
| `tests/test_dirac.cpp` | checks against independent references | - |
| `tests/test_session.cpp` | the run on a thread against the loop of `dirac_sim` | - |

All memory of a run is allocated before its time loop. The engine never stops
the program on bad input: a run that cannot be made is refused with the reason
in words, which `dirac_sim` prints and the window shows.

## Time

A run lasts `span` and writes `rows` rows, equally spaced. One number sets
the step: the phase by which the fastest oscillation that the integrator
treats approximately advances per step, `phase` (0.2 unless given), so
`dt <= phase * hbar / (2 m c^2 + max|V|)` for the split-operator. The step is
then shortened so that a whole number of steps fits between two rows. `dt`
may be given instead; it is shortened in the same way.

- Split-operator, `V = 0`: exact for any step, so one step per row is taken.
- Split-operator, `V != 0`: the error scales as `phase^2`; halving the step
  divides it by four.
- RK4: damps the negative-energy components by `x^6/72` per step,
  `x = 2 m c^2 dt / hbar`; the program prints the expected loss.

At the physical `c = 137.036` this means `dt ~ 5e-6` atomic units. Lowering
`c` enlarges all relativistic effects and is the natural scan parameter.
