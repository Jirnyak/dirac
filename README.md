# dirac

One electron obeying the time-dependent Dirac equation

    i hbar dPsi/dt = [ c alpha.p + beta m c^2 + V(r) ] Psi

in a periodic Cartesian box, in one, two or three dimensions (an axis with a
single grid point is switched off). Four components, no second quantisation,
no spin-orbit term put in by hand. The same run can be made by the
Schroedinger equation instead (`equation = schroedinger`): same grid, same
potential, same initial wave function. What is assumed and what follows is in
`docs/theory.pdf`.

## Build and check

    cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
    cmake --build build
    ./build/dirac_test        # prints every measured number next to its limit
    ./build/dirac_norm budget configs/barrier.cfg    # where the norm of a run goes, to the last digit

The simulator needs nothing but a C++17 compiler. The window is optional:

    cmake -S . -B build -G Ninja -DDIRAC_GUI=ON     # needs SDL2 and OpenGL;
    cmake --build build                             # fetches Dear ImGui and ImPlot

## A run is a config file

Every number that defines a run has a name. A config file is a list of
`name = value` lines; the same names are the options of the command line,
which override the file:

    ./build/dirac_sim --help                        # every parameter, with its default
    ./build/dirac_sim configs/well.cfg              # run a file
    ./build/dirac_sim configs/well.cfg --c 5 --spinor 0 1 0 0 --save mine.cfg

    # configs/well.cfg
    n = 64 64 1                     # points per axis; 1 switches the axis off
    L = 32 32 1                     # box lengths
    c = 10
    r0 = -6 0 0                     # where the packet is (x y z)
    k0 = 2 0 0                      # its mean wavevector (x y z)
    spinor = 1 0 0 0                # the four amplitudes of the wave function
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
| `moving.cfg` | the same packet with a momentum of 1 atomic unit: it moves and spreads |
| `barrier.cfg` | 1D, a moving packet at physical `c` meeting a smooth Gaussian barrier; with `--equation schroedinger` the same by the Schroedinger equation |
| `square.cfg` | the same packet meeting a square barrier, with a detector behind it |
| `fast.cfg` | a free packet with momentum `m c`: velocity, spreading and energy differ between the two equations |
| `fast_barrier.cfg` | that packet meeting a barrier between its two kinetic energies: reflected by the Dirac equation, passed by Schroedinger's |
| `klein.cfg` | that packet meeting a step higher than its energy plus `m c^2`: part of it enters by the Dirac equation (Klein), none by Schroedinger's |
| `zitterbewegung.cfg` | a packet with empty lower components at `c = 1`: the trembling and its cause |
| `two_packets.cfg` | one electron in two packets running into each other: fringes where they meet, none if their spins are opposite |
| `well.cfg` | 2D, a packet passing through a shallow round well: spin up and down are deflected oppositely |
| `flyby.cfg` | 2D, a packet hitting a narrow deep well, with a detector |
| `ring_current.cfg` | 2D, the stationary p-like state of a round well (energy filter) |
| `ring_core.cfg` | 2D, a ring current in a soft-core Coulomb potential |
| `helix_spin.cfg` | 3D, an electron guided along a helical channel |

The run has three ingredients, and the code keeps them apart:

- **the initial state** - one function of position (an envelope chosen from
  the modules in `src/packets/`, placed at `r0`, carrying the
  wavevector `k0`) times four amplitudes, the `spinor`; or a sum of such
  packets;
- **the local term** `V(r)` - a sum of terms, each a shape from the modules
  in `src/potentials/` with its own numbers;
- **the kinetic operator** `T`, which is the equation: `c alpha.p +
  (beta - 1) m c^2` for `equation = dirac`, `p^2 / 2m` for
  `equation = schroedinger` - one kernel each, `src/kinetic.hpp`.

A new envelope or a new shape of potential is one file in `src/packets/` or
`src/potentials/` and one line of the list beside it (`src/packets.hpp`,
`src/potentials.hpp`); the command line, the config files, the help text and
the window pick it up from there.

## The initial condition

The equation is of first order in time, so the wave function at `t = 0` is all
the initial data there is: four complex functions of position. A run builds
them as

    Psi_a(r, 0) = f(r) w_a,   a = 1..4,     f(r) = envelope(r - r0) exp(i k0.(r - r0)) / |envelope|

`r0`, `k0` and the widths in `packet` have three numbers each because they are
vectors in space; `spinor` has four because the wave function has four
components. The amplitudes are complex (`1`, `-0.5`, `i`, `1+2i`); for one
packet only their ratios matter: the wave function is normalised afterwards.

| `spinor` | with `basis = energy` (the default) |
|---|---|
| `1 0 0 0` | an electron with spin up |
| `0 1 0 0` | spin down |
| `1 1 0 0`, `1 i 0 0` | spin along x, along y; `cos(theta/2)` and `sin(theta/2) e^(i phi)` point it anywhere |
| `0 0 1 0` | a packet of negative energy, spin up: it moves against its momentum |

`basis` says what the four numbers are amplitudes of. With `energy` they are
the amplitudes of the four free solutions of every momentum: positive energy
with spin up and down, then negative energy with spin up and down. With
`components` they are the components `psi1..psi4` themselves; `1 0 0 0` is
then the first component alone, which is not an electron at rest or in uniform
motion but a mixture with negative-energy solutions (`zitterbewegung.cfg`):
its mean velocity and kinetic energy start at zero whatever `k0` is.

There is no separate initial velocity. The packet carries the momentum
`hbar k0`, and its velocity follows from the equation: `c^2 p / E` for the
Dirac equation, `p / m` for the Schroedinger equation (in atomic units and far
below `c` both are numerically `k0`). The log of a run prints it, the window
shows it under `k0`, and the columns `vx vy vz` give the mean velocity the
state really has.

The equation is linear, so a sum of packets is a wave function too. `plus`
adds a packet; the lines that follow it describe the new one:

    packet = gauss sz=1.5           # packet 1
    r0 = 0 0 -10
    k0 = 0 0 2
    spinor = 1 0 0 0
    plus = gauss sz=1.5             # packet 2: Psi = (packet 1 + packet 2) / N
    r0 = 0 0 10
    k0 = 0 0 -2
    spinor = 1 0 0 0

It is one electron, in a superposition of being in each packet. Each envelope
is normalised, so `|w|^2` of a packet is its weight where the packets do not
overlap, and the phase of `w` is its phase at its centre; where they overlap
they interfere (`two_packets.cfg`). On the command line, `--r0`, `--spinor`
and the other packet options act on the last packet; `plus = none` keeps the
first one only. In the window, `add a packet` and `remove` do the same.

## The same system by the Schroedinger equation

`equation = schroedinger` solves `i hbar dpsi/dt = (p^2 / 2m + V) psi` for the
two-component wave function (spin up, spin down; the last two amplitudes of
the spinor must be zero) on the same grid, with the same potential, envelope,
`r0`, `k0`, spin and time step. Only the kinetic kernel differs, so the two
runs can be laid over each other row by row:

    ./build/dirac_sim configs/barrier.cfg --series dirac.csv
    ./build/dirac_sim configs/barrier.cfg --equation schroedinger --series schroedinger.csv

In the window: run, switch `equation`, run again with `keep earlier runs`.
The two components do not mix, so the spin does not move; whatever the spin
does in the Dirac run is absent here. The columns keep their meaning:
`kinetic` is `<p^2 / 2m>`, `vx vy vz` is `<p> / m`, the current density is
`(hbar / m) Im psi^+ grad psi`; `lower`, `p_minus`, `n3`, `n4` are zero and
`soc_factor` is one. The Dirac current also contains the current that
circulates about the spin, which the Schroedinger current lacks: pictures of
`jx jy jz` differ by it, the flux through the detector does not. `stepper =
rk4` integrates the Dirac equation only.

## The window

    ./build/gui/dirac_gui configs/well.cfg          # from the top of the repository

On the left, every parameter of the run, drawn from the same tables as the
command line, and the same config files, loaded and saved. On the right, the
wave function of the run - any of `rho`, `j`, `s`, the densities `rho1..rho4`
of the four components, or `V`, on the line of a 1D
grid, the plane of a 2D grid, or a plane through a 3D grid (cut at a point or
integrated across) - and two plots of the observables against time. With
`components` the densities of the four components, which add up to `rho`, are
drawn beside the picture on the same points (under a line, to the right of a
plane): each on a scale of its own and named with its weight, `n1..n4`. At the
start the plots show the conservation laws: the norm and the energy, each as
its change since `t = 0` (the box `change since t = 0`; `columns` puts any
other observable there).
`Run` starts a run of the parameters as they stand; with `keep earlier runs`
the rows of the runs before stay in the plots, each named by what it changed.
A plot showing a single observable tells the runs apart by colour. On a 1D
grid the earlier runs stay in the picture of the wave function as well: each
is drawn in its colour at the frame of its film nearest to the moment shown,
its potential under it.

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
| `norm` | the integral of `Psi^+ Psi`. The step is unitary and its factors are held to modulus one beyond double precision, so it stays 1 within the rounding of the arithmetic: `6e-14` after `2e5` steps of `barrier.cfg` (it was `8e-12`), `7e-13` after `3.8e6`. It is an observable: never rescaled |
| `energy`, `kinetic`, `potential` | energy counted from `m c^2`; the kinetic part is exact (Fourier space) |
| `x y z`, `wx wy wz`, `vx vy vz` | mean position, rms widths, mean velocity (`<c alpha>`; `<p> / m` for Schroedinger) |
| `sx sy sz` | `<Sigma>`; its direction also moves with the momentum distribution |
| `mx my mz` | mean spin (rest-frame spin of every momentum component): use this to follow a spin rotation |
| `lx ly lz` | orbital angular momentum about `origin`; `L + Sigma/2` is what the equation conserves |
| `rate_x rate_y rate_z` | spin precession rate that first-order (Pauli) theory predicts for this wave function |
| `turn_*`, `first_*` | angle by which the mean spin has turned so far, and the time integral of `rate_*`; their ratio compares the full equation with first order |
| `soc_factor` | relativistic reduction of the spin-orbit coefficient for the momenta present |
| `n1 n2 n3 n4` | weight of each of the four components; they add up to 1 |
| `lower`, `p_minus` | weight of the lower components, `n3 + n4`; weight of negative-energy solutions - the one-electron reading holds while the latter is small |
| `probe_norm`, `probe_s*`, `flux_lo`, `flux_hi` | the detector slab: probability inside, spin inside, current through its two faces |

`filter_tau` first turns the packet into a stationary state of the potential
(its part within `hbar / filter_tau` of its own mean energy), using only the
time evolution; see `src/filter.hpp`.

## Numerical experiments

Each script runs one of the config files above for a set of values of `c`,
depths, widths or spins, and prints a table.

- `examples/compare.sh` - the 1D runs `free`, `moving`, `barrier`, `square`,
  `fast`, `fast_barrier`, each by the Dirac and by the Schroedinger equation,
  side by side with the change of norm and energy; then a free packet for
  momenta from `0.01 m c` to `3 m c`: where the two equations begin to differ.
- `examples/klein.sh` - Klein's step for five widths, from a seventh of the
  Compton length to twice it, against the exact closed form.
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

## Layout

| file | content | on a GPU |
|---|---|---|
| `src/core.hpp` | complex number, numbers of modulus one (`Unit`), parameters, grid, four-component field | data layout |
| `src/kinetic.hpp` | the kinetic operator `T` of each equation in Fourier space and its exponential | pointwise kernel |
| `src/potential.hpp` | the local term `V` as a sum of terms: the form of a shape module, and filling `V` on the grid | host |
| `src/potentials/*.hpp`, `src/potentials.hpp` | one shape of `V` per file (`gauss`, `tube`, `helix`, `coulomb`, `slab`), and their list | host |
| `src/packet.hpp` | the initial condition: the form of an envelope module, and filling `Psi` = a sum of envelopes times spinors | host |
| `src/packets/*.hpp`, `src/packets.hpp` | one envelope per file (`gauss`, `ring`), and their list | host |
| `src/split.hpp` | split-operator step (main integrator) | two pointwise kernels + FFT |
| `src/fft.hpp` | Fourier transform over the active axes, its factors held as `Unit` | this one, or cuFFT with a norm that drifts: open |
| `src/rhs.hpp` | finite-difference right-hand side | stencil kernel |
| `src/rk4.hpp` | Runge-Kutta 4 (cross-check of the main integrator) | pointwise kernels |
| `src/observe.hpp` | densities, current, expectation values, mean spin, angular momentum, Pauli rate, detector | reductions (+ FFT) |
| `src/filter.hpp` | energy filter: stationary states from the time evolution | pointwise kernel |
| `src/params.hpp` | every parameter, described once: the table behind the command line, the config files, the help and the window | host |
| `src/run.hpp` | the engine: one run from a configuration to rows of observables | host |
| `src/main.cpp` | `dirac_sim`: command line and output | host |
| `gui/session.hpp` | a run on a thread of its own, and the film of its rows | host |
| `gui/main.cpp` | `dirac_gui`: the window | host |
| `tests/test_dirac.cpp` | checks against independent references | - |
| `tests/test_session.cpp` | the run on a thread against the loop of `dirac_sim` | - |
| `tools/norm.cpp` | `dirac_norm`: the norm of a run summed without rounding, by factor of the step and over an ensemble | - |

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

A `dt` given by hand may be longer than the period `2 pi hbar / 2 m c^2`
(`1.67e-4` atomic units) when the potential is smooth, but not near a whole
number of such periods: there the error of the step adds up instead of
averaging out. In `barrier.cfg` the energy is conserved to `2e-11` with
`dt = 1e-4` and to `4e-10` with `dt = 4.18e-4` (2.5 periods), but only to
`6e-7` with `dt = 5e-4` (2.99 periods). The Schroedinger run takes the same
step as the Dirac run, so that their rows fall on the same times.
