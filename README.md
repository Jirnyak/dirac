# dirac

One electron obeying the time-dependent Dirac equation

    i hbar dPsi/dt = [ c alpha.p + beta m c^2 + V(r, t) ] Psi

in a periodic Cartesian box, in one, two or three dimensions (an axis with a
single grid point is switched off). Four components, no second quantisation,
no spin-orbit term put in by hand. The same run can be made by the
Schroedinger equation instead (`equation = schroedinger`): same grid, same
potential, same initial wave function. What is assumed and what follows is in
`docs/theory.pdf`. Where the core is going, and what a module may be, is in
`docs/KERNEL.md` (a draft).

## Build and check

    cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
    cmake --build build --target check     # builds every program, then runs the tests
    ./build/dirac_test                    # prints every measured number next to its limit

A change is judged in this order, the strongest first:

1. the compiler: lists that have to agree (the names of the columns and their
   values, the words of a choice and the numbers they are stored as, the names
   of the parameters of a module and their count) are held together by
   `static_assert`, and what breaks them does not build;
2. `ctest`, one line a case: every shipped config is accepted and is written
   back as it was read; what the grammar means; what is refused, and why;
3. the instruments, which give numbers and no verdict:

       sh tools/same.sh          # the runs of the last commit against those of the working tree
       sh tools/same.sh units    # every run against itself with hbar, m and the energies doubled
       ./build/dirac_norm budget configs/barrier.cfg    # where the norm of a run goes, to the last digit

   A change of form leaves every number of every run as it was; a change of the
   physics moves them by an amount that can be named. In other units the runs
   are the same to the last digit;
4. the test program: laws of the equation and closed forms, each measured on a
   run (`docs/theory.pdf`, Step 17).

`sh tools/mutate.sh` puts one wrong line at a time into a copy of the tree and
says which of these saw it.

The simulator needs nothing but a C++17 compiler. The window is optional:

    cmake -S . -B build -G Ninja -DDIRAC_GUI=ON     # needs SDL2 and OpenGL;
    cmake --build build                             # fetches Dear ImGui and ImPlot

## The kernel

`kernel/` is the core that is to take the place of `src/`, built beside it and judged by it
(`docs/KERNEL.md` says what it is and how far it is). It is run by a program of its own:

    ./build/dirac kernel/configs/barrier.cfg                               # the answers go to standard output
    ./build/dirac kernel/configs/barrier.cfg span=2 hill.height=0.7        # a line after a file wins over it
    ./build/dirac kernel/configs/barrier.cfg kernel/configs/schroedinger.cfg   # the same by the Schroedinger equation
    ./build/dirac kernel/configs/well.cfg axes=3                           # a plane problem in space
    ./build/dirac kernel/configs/pair_on_a_line.cfg                        # two electrons on a line, one function of both places
    ./build/dirac kernel/configs/helix_spin.cfg keep=helix.kept            # kept as it goes; stopped, it goes on by the same command
    ./build/dirac kernel/configs/barrier.cfg maps=a.csv                    # what is seen, point by point, at the end
    ./build/dirac kernel/configs/barrier.cfg "hill = @a.csv column=hill"   # a function given by the numbers of a file
    ./build/dirac kernel/configs/helix_spin.cfg threads=8                  # by eight threads, the same to the last bit
    ./build/dirac kernel/configs/ring_current.cfg span=0 claims=ring.claim  # what a program claims to be a level, as numbers
    ./build/dirac_check ring.claim                                         # judged by a program that shares nothing with the kernel
    ./build/dirac --help                                                   # the functions and programs there are

A config is the equation in words: names for numbers and for functions of a point, and phrases made
of them, `H = kinetic + hill`, `psi = energy packet column`, `see density = 1`. The state at the start is a function
of the point, one number at each, times a column, any four numbers: `column = 1 0 0 0`. They are coordinates, and
their basis is always named: `energy`, `standard`, `weyl`, or a line of your own. A line
`see` is a question to the state; its answer is one number at every row, or a density over places or wave vectors.
The language stands at the head of `kernel/shell.hpp`, the names of the Dirac equation in `kernel/configs/dirac.cfg`.
What a run says of itself (norm, energy, the share at the seam of the box and on the shortest wave of
the grid, how far a longer step moves the answers) goes to standard error.

    ./build/dirac_window kernel/configs/barrier.cfg     # the window, built with -DDIRAC_GUI=ON: a panel is a question,
                                                        # the basis it is read in and over what it is asked
    sh tools/against.sh                                 # every run of tools/suite.txt by both cores, column by column
    sh tools/walls.sh                                   # who may include what

The rest of this file is about `src/`.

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
    basis = energy                  # and what they are amplitudes of
    packet = gauss wx=1.5 wy=1.5    # the envelope of the initial packet
    pot = gauss height=-0.1 w=1.5   # a term of the potential; repeat to add terms
    span = 6                        # total time
    rows = 60                       # output rows
    probe = slab height=1 w=1 axis=y s0=5.5 len=5   # a detector: any shape, 1 inside, 0 outside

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
| `moving_barrier.cfg` | a potential that depends on time: the square barrier coming at the packet at rest, by the Schroedinger equation the same experiment as `square.cfg` |
| `fast.cfg` | a free packet with momentum `m c`: velocity, spreading and energy differ between the two equations |
| `fast_barrier.cfg` | that packet meeting a barrier between its two kinetic energies: reflected by the Dirac equation, passed by Schroedinger's |
| `klein.cfg` | that packet meeting a step higher than its energy plus `m c^2`: part of it enters by the Dirac equation (Klein), none by Schroedinger's |
| `wall.cfg` | the same step as a scalar potential: a wall that nothing enters |
| `absorber.cfg` | an absorbing layer where the periodic box closes: the packet leaves instead of coming back in |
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
- **the local term**, a matrix at every point, `M(r, t) = V + beta S - i W` -
  three kinds of real field (the electrostatic, the scalar and the
  absorbing potential), each a sum of terms; a
  term is a shape from the modules in `src/potentials/` with its own numbers,
  any of which may follow a law of time from the modules in `src/laws/`. A
  run with terms of `V` alone is the electron in an electrostatic potential;
- **the kinetic operator** `T`, which is the equation: `c alpha.p +
  (beta - 1) m c^2` for `equation = dirac`, `p^2 / 2m` for
  `equation = schroedinger` - one kernel each, `src/kinetic.hpp`.

A new envelope, a new shape of potential or a new law of time is one file in
`src/packets/`, `src/potentials/` or `src/laws/` and one line of the list
beside it (`src/packets.hpp`, `src/potentials.hpp`, `src/laws.hpp`); the
command line, the config files, the help text and the window pick it up from
there.

## The initial condition

The equation is of first order in time, so the wave function at `t = 0` is all
the initial data there is: four complex functions of position. A run builds
them as

    Psi_a(r, 0) = f(r) w_a,   a = 1..4,     f(r) = envelope(r - r0) exp(i k0.(r - r0)) / |envelope|

`r0`, `k0` and the widths in `packet` have three numbers each because they are
vectors in space; `spinor` has four because the wave function has four
components. The amplitudes are complex (`1`, `-0.5`, `i`, `1+2i`); for one
packet only their ratios matter: the wave function is normalised afterwards.

| `spinor` | with `basis = energy` |
|---|---|
| `1 0 0 0` | an electron with spin up |
| `0 1 0 0` | spin down |
| `1 1 0 0`, `1 i 0 0` | spin along x, along y; `cos(theta/2)` and `sin(theta/2) e^(i phi)` point it anywhere |
| `0 0 1 0` | a packet of negative energy, spin up: it moves against its momentum |

`basis` says what the four numbers are amplitudes of. The state is one, and a basis
is a way to write it: no physics hangs on the choice. But four numbers alone do not
say which way they are written, so `basis` has no default, and a packet without it is
refused, one added by `plus` too. With `energy` they are
the amplitudes of the four free solutions of every momentum: positive energy
with spin up and down, then negative energy with spin up and down. With
`components` they are the components `psi1..psi4` themselves; `1 0 0 0` is
then the first component alone, which is not an electron at rest or in uniform
motion but a mixture with negative-energy solutions (`zitterbewegung.cfg`):
its mean velocity and kinetic energy start at zero whatever `k0` is.

A basis is a way to write the wave function down and to read it; the step knows
nothing of it. The same table (`src/basis.hpp`) serves both, so a run says what it
is in either: the columns `n1..n4` are the weights of the components, `e1..e4` those
of the free solutions. One packet has the weights `|w_a|^2 / |w|^2` in the basis it is
given in. The electron at rest of `spinor = 1 0 0 0`, a packet two Compton lengths
wide, is `1 0 0 0` in the energy basis and `0.986 0 0.014 0` in the components: one
state, read twice. The free solutions are those of the equation without a potential,
not its levels; where a potential acts, `e1..e4` change.

There is no separate initial velocity. The packet carries the momentum
`hbar k0`, and its velocity follows from the equation: `c^2 p / E` for the
Dirac equation, `p / m` for the Schroedinger equation (in atomic units and far
below `c` both are numerically `k0`). The log of a run prints it, the window
shows it under `k0`, and the columns `vx vy vz` give the mean velocity the
state really has.

`m = 0` is a particle without mass (`c^2 p / E` is then `c`): a Weyl fermion, or the
electrons of graphene with their speed in place of `c`. The columns `rate_*` and
`first_*` divide by `m^2` and are not numbers there; the Schroedinger equation
divides by the mass itself and needs `m > 0`.

The equation is linear, so a sum of packets is a wave function too. `plus`
adds a packet; the lines that follow it describe the new one:

    packet = gauss wz=1.5           # packet 1
    r0 = 0 0 -10
    k0 = 0 0 2
    spinor = 1 0 0 0
    basis = energy
    plus = gauss wz=1.5             # packet 2: Psi = (packet 1 + packet 2) / N
    r0 = 0 0 10
    k0 = 0 0 -2
    spinor = 1 0 0 0
    basis = energy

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
`(hbar / m) Im psi^+ grad psi`; the two bases are one, `n3`, `n4`, `e3`, `e4` are zero and
`soc_factor` is one. The Dirac current also contains the current that
circulates about the spin, which the Schroedinger current lacks: pictures of
`jx jy jz` differ by it, the flux through the detector does not.

## The local term: three kinds of potential

Everything that acts on the electron at a point enters the equation as a
matrix on the four components that is local in `r`,

    M(r, t) = V + beta S - i W

- `V`, the electrostatic potential energy, multiplies the four components by
  the same number;
- `S`, a scalar potential, is added to the rest energy, `beta (m c^2 + S)`:
  inside it the electron is heavier. Unlike `V` it does not shift the
  negative energies up against the positive ones, so a high `S` is a wall
  that nothing enters, where a `V` above `2 m c^2` is transparent (Klein);
- `W >= 0`, an absorbing potential, takes the wave function away where it is
  positive: the density falls there at the rate `2 W / hbar`.

A term of the sum goes to the part its line names, and `vary` acts on a term
of any part:

    pot    = gauss height=-0.1 w=1.5        # V
    scalar = slab height=60000 w=0.002 ...  # S
    absorb = slab height=3 w=3 s0=40 len=20 # W: a layer where the box closes

A part without terms is zero and costs nothing: a run whose terms are all
`pot` is made exactly as before. Each key has its own `none`.

The step is the same, `e^{-i M dt/2hbar} e^{-i T dt/hbar} e^{-i M dt/2hbar}`.
The matrix is diagonal, so the local factor is a phase for each component -
of `V + S` for the upper two, of `V - S` for the lower two - times the real
factor `e^{-W dt/2hbar}`. The phases are unitary; the factor of `W` is not:
with it the norm falls, by design, and the column `absorbed` counts what
each step takes.

The Schroedinger equation has one local energy, `V + S`, and `W`.
The energy filter takes no absorber. The columns `rate_*`, `first_*` (the
first-order spin precession) are those of `V - S`: the lower components see
the local term as `V - S`, so a scalar potential turns the spin the opposite
way to an electrostatic one of the same shape, and `V = S` not at all.

`configs/wall.cfg` is the step of `klein.cfg` as a scalar term: nothing
enters (`9e-14` against `0.469`). `configs/absorber.cfg` puts an absorbing
layer where the periodic box closes on itself: the packet leaves instead of
coming back in at the other side, `norm = 9e-8` at the end with
`norm + absorbed = 1` to `5e-14`.

## A potential that depends on time

A term of the potential depends on time through its parameters. `vary` makes
a parameter of the term above it follow a law of time: its value at time `t`
is the number given in the term plus the law.

    pot = slab height=0.6 w=0.15 s0=0 len=3
    vary = s0 line rate=-1              # s0(t) = 0 - 1 t: the slab moves
    vary = height cos amp=0.1 omega=2   # height(t) = 0.6 + 0.1 cos(2 t): and its height oscillates

The laws are `line` (`rate t`), `cos` (`amp cos(omega t + phase)`), `pulse`
(a Gaussian pulse `amp exp(-(t - t0)^2 / 2T^2)`) and `ramp` (a smooth switch
from 0 to `to`, beginning at `t0` and taking the time `T`); a height that
follows one is a potential switched on or oscillating, a position that
follows one is a potential that moves. `vary` may be repeated, on one
parameter too (the laws add up), and `vary = none` forgets the laws of the
term. A term without laws does not change: every run without `vary` is made
exactly as before.

Each of the two half-steps of `V` in a step takes it at its own moment, the
start and the end of the step, and so does a row of observables: the step
stays unitary and of second order in `dt`. The energy is then not conserved:
`d<H>/dt = <dV/dt>`, the work done on the electron. With `dt = auto` the step
is set by the largest `|V|` at the moments the run takes it, the ends of the
steps: the rule of the step holds however short the time in which a potential
rises. The energy filter takes a potential that does not change in time. In
the window, `vary a parameter in
time` under a term of the potential adds a law, and the film shows the
potential of the moment shown.

`configs/moving_barrier.cfg` is `square.cfg` seen by an observer who moves
with the packet: the packet is at rest and the barrier comes at it. By
Galilean invariance the Schroedinger density is the same, moved; the part
that has passed is `0.3182` in both runs. For the Dirac equation a moving
scalar potential alone is a model and not the same experiment in motion: a
moving charge also makes a vector potential, which this program does not have.

## The window

    ./build/gui/dirac_gui configs/well.cfg          # from the top of the repository

On the left, every parameter of the run, drawn from the same tables as the
command line, and the same config files, loaded and saved. On the right, the
wave function of the run - any of `rho`, `j`, `s`, the squares of the four
amplitudes (`rho1..rho4` of the components, `rho_e1..rho_e4` in the energy basis),
or a part of the local term (`V`, `S`, `W`), on the line of a 1D
grid, the plane of a 2D grid, or a plane through a 3D grid (cut at a point or
integrated across) - and two plots of the observables against time. With
`amplitudes` the squares of the four are drawn beside the picture on the same
points (under a line, to the right of a plane), in the basis chosen next to it: each
on a scale of its own, named by its weight and by what it is. A run begins with the
basis its first packet is given in; the basis can be changed at any moment of the
film. The squares of the components add up to `rho` at every point; those of the
energy basis have the same total, but are moved by about a Compton length. At the
start the plots show the conservation laws: the norm and the energy, each as
its change since `t = 0` (the box `change since t = 0`; `columns` puts any
other observable there).
`Run` starts a run of the parameters as they stand; with `keep earlier runs`
the rows of the runs before stay in the plots, each named by what it changed.
A plot showing a single observable tells the runs apart by colour. On a 1D
grid the earlier runs stay in the picture of the wave function as well: each
is drawn in its colour at the frame of its film nearest to the moment shown,
its potential under it. Under the picture of a 1D run stand the parts of the
local term that have terms, each as a line; in the list of terms, `in` says
which part a term adds to.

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
| `norm` | the integral of `Psi^+ Psi`. The step is unitary and its factors are held to modulus one beyond double precision, so it stays 1 within the rounding of the arithmetic: `2e-14` after `2e5` steps of `barrier.cfg` (with cos and sin as stored it was `8e-12`), `1e-13` after `3.8e6`. It is an observable: never rescaled |
| `energy`, `kinetic`, `potential` | energy counted from `m c^2`; the kinetic part is exact (Fourier space); `potential` is the mean of the local term without its absorbing part, `<V + beta S>` |
| `absorbed` | the part of the norm taken by the absorbing potential so far, counted from the factor of every step: `norm + absorbed` stays 1 within rounding (zero without an absorbing term) |
| `x y z`, `wx wy wz`, `vx vy vz` | mean position, rms widths, mean velocity (`<c alpha>`; `<p> / m` for Schroedinger) |
| `sx sy sz` | `<Sigma>`; its direction also moves with the momentum distribution |
| `mx my mz` | mean spin (rest-frame spin of every momentum component): use this to follow a spin rotation |
| `lx ly lz` | orbital angular momentum about `origin`; `L + Sigma/2` is what the equation conserves |
| `rate_x rate_y rate_z` | spin precession rate that first-order (Pauli) theory predicts for this wave function, `<grad (V - S) x p> / 2 m^2 c^2` |
| `turn_*`, `first_*` | angle by which the mean spin has turned so far, and the time integral of `rate_*`; their ratio compares the full equation with first order |
| `soc_factor` | relativistic reduction of the spin-orbit coefficient for the momenta present |
| `n1 n2 n3 n4` | weight of each of the four components; they add up to 1, and `n3 + n4` is the weight of the lower ones |
| `e1 e2 e3 e4` | the same for the energy basis: the free solutions with `E > 0`, spin up and down, then `E < 0`, up and down. `e3 + e4` is the weight of negative energy: the one-electron reading holds while it is small |
| `probe_norm`, `probe_s*`, `probe_flux` | the detector, a weight `D` that nothing feels: the probability inside `<D>`, its spin `<D Sigma>`, and what comes in, `<grad D . v>`, which is the rate of change of `probe_norm` while the detector stands still. Its edge is part of it: give it two grid spacings or more |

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
| `src/basis.hpp` | the bases in which the four amplitudes are written and read: their list, and turning a wave function from one to the other | pointwise kernel + FFT |
| `src/form.hpp` | the form of a module: its name and its named parameters with their defaults, the same for shapes, envelopes and laws | host |
| `src/potential.hpp` | the local term: its parts `V`, `S`, `W`, each a sum of terms; the form of a shape module, the laws of time on its parameters, and filling a part on the grid at a given time | host |
| `src/potentials/*.hpp`, `src/potentials.hpp` | one shape per file (`gauss`, `tube`, `helix`, `coulomb`, `slab`, `uniform`), and their list | host |
| `src/law.hpp`, `src/laws/*.hpp`, `src/laws.hpp` | a law of time for a parameter of a term: its form, one law per file (`line`, `cos`, `pulse`, `ramp`), and their list | host |
| `src/packet.hpp` | the initial condition: the form of an envelope module, and filling `Psi` = a sum of envelopes times spinors | host |
| `src/packets/*.hpp`, `src/packets.hpp` | one envelope per file (`gauss`, `ring`), and their list | host |
| `src/split.hpp` | split-operator step (the time integrator), and the exponential of the local term at a point | pointwise kernel + FFT |
| `src/fft.hpp` | Fourier transform over the active axes, its factors held as `Unit` | this one, or cuFFT with a norm that drifts: open |
| `src/observe.hpp` | densities, current, expectation values, mean spin, angular momentum, Pauli rate, detector | reductions (+ FFT) |
| `src/filter.hpp` | energy filter: stationary states from the time evolution | pointwise kernel |
| `src/params.hpp` | every parameter, described once: the table behind the command line, the config files, the help and the window | host |
| `src/run.hpp` | the engine: one run from a configuration to rows of observables | host |
| `src/main.cpp` | `dirac_sim`: command line and output | host |
| `gui/session.hpp` | a run on a thread of its own, and the film of its rows | host |
| `gui/picture.hpp` | a field of a run on a line or a plane: the run is read, never written | host |
| `gui/main.cpp` | `dirac_gui`: the window | host |
| `tests/test_dirac.cpp` | checks against independent references | - |
| `tests/test_session.cpp` | the run on a thread against the loop of `dirac_sim` | - |
| `tools/norm.cpp` | `dirac_norm`: the norm of a run summed without rounding, by factor of the step and over an ensemble, for any local term (what an absorbing part is meant to take is set apart from rounding) | - |
| `tools/same.sh`, `tools/suite.txt` | a list of runs made twice and compared number by number: another commit against the working tree, or every run against itself in other units | - |
| `tools/mutate.sh`, `tools/mutations.txt` | a list of wrong lines, each put into a copy of the tree: which check sees it | - |

All memory of a run is allocated before its time loop. The engine never stops
the program: a run that cannot be made, for lack of memory too, is refused
with the reason in words, which `dirac_sim` prints and the window shows.

## Time

A run lasts `span` and writes `rows` rows, equally spaced. One number sets
the step: the phase by which the fastest oscillation that the step treats
approximately advances per step, `phase` (0.2 unless given), so
`dt <= phase * hbar / (2 m c^2 + max|V|)`. The step is
then shortened so that a whole number of steps fits between two rows. `dt`
may be given instead; it is shortened in the same way.

- `V = 0`: the step is exact whatever its length, so one step per row is taken.
- `V != 0`: the error scales as `phase^2`; halving the step divides it by four.

At the physical `c = 137.036` this means `dt ~ 5e-6` atomic units. Lowering
`c` enlarges all relativistic effects and is the natural scan parameter.

A `dt` given by hand may be longer than the period `2 pi hbar / 2 m c^2`
(`1.67e-4` atomic units) when the potential is smooth, but not near a whole
number of such periods: there the error of the step adds up instead of
averaging out. In `barrier.cfg` the energy is conserved to `2e-11` with
`dt = 1e-4` and to `4e-10` with `dt = 4.18e-4` (2.5 periods), but only to
`6e-7` with `dt = 5e-4` (2.99 periods). The Schroedinger run takes the same
step as the Dirac run, so that their rows fall on the same times.
