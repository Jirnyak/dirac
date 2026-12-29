# The kernel

A draft that is still discussed. The kernel grows in kernel/, beside the core in src/ that
judges it; what is built there says so.

A small core that is trusted, and modules that are not. The core knows one table,
one equation and one check. It holds the statement; anything may look for the
answer; the core checks what was found. A module is data or a pure function; it
cannot reach the state. Whoever writes one does not have to be right for the core
to stay right.

Everything is for the Dirac equation. The Schroedinger equation is its limit and
one entry of the same table; nothing is built for it alone.

## 1. Axioms

**A1. State.** N wave functions psi_n(r, t), 2^p complex components each (p = 2 for
the Dirac equation), on one periodic uniform grid. The dimension is the number
of its axes that are on, up to six, and no axis is unlike another. Each function has a
kinetic operator with its own parameters (the mass is one) and an occupation f_n, any
real number. Nothing else evolves: a field follows a law of
time or is computed from the psi_n of the moment. The psi_n and the number of the
step hold the run. A point of the grid is the place of one particle or the
coordinates of several.

**A2. Table and operator.** The 4^p products of p matrices, each the unit or one of
Pauli's three. Every matrix of 2^p rows is a combination of them with complex
coefficients, so the table is complete. For p = 2 they are sixteen, products of
rho_i (upper and lower pair) and sigma_j (spin), Dirac-Pauli representation,
gamma5 = rho_1:

| row | matrix | as a field | as a density |
|---|---|---|---|
| V | 1 | electrostatic energy q Phi | density |
| S | beta = rho_3 | scalar potential, mass | scalar density |
| A x3 | alpha = rho_1 sigma | -q c A | current / c |
| P | i beta gamma5 = -rho_2 | pseudoscalar | pseudoscalar density |
| B x3 | Sigma = sigma | exchange, Zeeman field | spin density |
| B0 | gamma5 = rho_1 | axial potential | chirality |
| M x3 | beta Sigma = rho_3 sigma | anomalous moment, magnetic part | |
| E x3 | i beta alpha = -rho_2 sigma | anomalous moment, electric part | |

The names are those of the Dirac equation; q stands in a name, the kernel knows
energies. For another kinetic operator the rows are the same matrices with another
meaning. A *function of a point* is pure: from the displacement to its centre and
its parameters it gives complex coefficients on the rows it names. An operator is a
sum of products of them, of r and of k in any order, the last one acting first, each
as it is or its adjoint: P(r) Q(k), or B(k) Sigma B(k)^+. *(built)*

Out of the core go the numbers < psi_m | O | psi_n > and nothing else. Such a number is a
question O put to the state, and the answer is taken whole, or point by point of r or of k. *(built)*

*Reading.* psi is 2^p complex functions, and which ones is a choice. A *basis* is no
notion of the kernel: it is a function of a point whose matrix B is unitary, a factor in a
product like any other. It writes a packet, psi = B^+ w f, and reads a run, B^+ O B; the
step never sees it. The state is one and a basis only a way to write it: a run made wholly in
another basis and taken back is the same run. *(checked: 1e-13 inside Klein's step,
1e-12 after 6000 steps in a well)* Numbers alone do not say which way they are
written, so a packet names its basis, and there is no default: `energy`, `standard`,
`weyl` are three lines of `dirac.cfg`, and none is special. `standard`, B = 1, names
the signs of beta and Sigma_z: |psi_a|^2 is a quarter of the sum of the rows 1, beta,
Sigma_z and beta Sigma_z, each with its sign. `energy` names the signs of the kinetic energy
and of the mean spin. "An electron with its spin up" is a word of that
basis and no notion of the kernel: where a field acts, its weight changes. The
weights add up to one in every basis; the squares add up to |psi(k)|^2 at every k,
and to the density at every r only where B does not depend on k.
*(built, for any B; a run made wholly in the chiral basis is the same run to 1e-15)*

**A3. Equation.** One, for every run:

    i hbar d(psi_n)/dt = [ eps_n(k) + phi_n(r, t) + F(r, t) ] psi_n
    F = sum_ab Gamma_a G_ab rho_b,      rho_b(r, t) = sum_m f_m psi_m^+ Gamma_b psi_m

- **eps_n** the kinetic operator, a sum of functions of the point k: for Dirac m c^2 on
  beta - 1 and c hbar (k - kappa) on alpha. The centre kappa may follow a law of time:
  a uniform vector potential, the wave vector of a crystal.
- **phi_n** the given fields, a sum of functions of the point r. A part of either names the
  functions it acts on; if it names none, all. A part may be a product within one point. *(built)* A coefficient may be complex:
  V - iW takes the norm away where W > 0; the other sign, or an imaginary part on
  another row, makes it grow. There is no separate absorber and no refusal of gain.
- **G** the force at a point, a table of real numbers, G_ab = G_ba. It has no index
  of the function: it sees the densities of the point, sixteen for p = 2, not whose
  they are.
  Its energy, 1/2 rho G rho, exists by construction.

*What it is.* Without G the equation is linear: one electron, or functions that do
not act on each other. With G it is a field acting on itself, and the numbers say
which. A bare table is N classical Dirac fields: a function alone acts on itself,
which makes a soliton and which an electron does not do. Exchange is Pauli's principle
written in: from the action g is taken the same action with the two functions exchanged,

    G_cd = g_cd - (x / 4^p) sum_ab g_ab Re tr(Gamma_a Gamma_c Gamma_b Gamma_d).

With x = 1 it is one determinant, and a function alone feels nothing, whatever g; n
kinds in equal states are x = 1/n. *(checked at a point for a full table g: 1e-16
against the sum over pairs)* The core does not know which is meant; the passport prints
the share of self-action.

Particles without a mean field are a given field on the grid of their coordinates:
two on a line are one function on a 2D grid with p = 2, three on a line one on a
3D grid with p = 3. *(two: checked in a throwaway core)* It ends where the
memory ends, and is the oracle for the rest.

**A4. Step.** A product of factors, each the exact flow of its part: the free one
in k, the local one at each point by itself. A table of numbers (a, b) orders them.
*(built)*

- Each sort of factor has a clock. A factor takes its terms, eps and phi alike, at the
  time the other sort has reached: it is then exact, and a table of any order keeps it.
  *(built; orders 2 and 4 with a hill, a mass and kappa that all follow time, given by
  numbers so dense that their cubic is smooth within a step)*
- With a force the local factor is the equation of one point, closed in the
  matrices D = sum_n f_n psi_n psi_n^+ of that point, one for every set of functions in the
  same fields: they are turned by the same matrix. It is solved to rounding by a power series, the factor
  cut until the last term is rounding: no transform, nothing that can fail to settle.
  *(checked at one point for p = 2, not in a run: 1e-14 up to a turn of 3 radians,
  at the price of the averaged field it replaces)*
- The first factor of step n turns psi by n^2 radians more, the last takes them back: no
  step meets the numbers of another, so no state is rounded the same way every time.
- A factor is a series carried to its end in values and corrections, about 1e-31, and
  rounded once. *(built)* Where the rows in use fall into sets, those of one set
  anticommuting pair by pair and those of two sets commuting, no series is needed: the
  square of the matrix of a set is a number r^2, and its factor is cos(r tau) - i M sin(r tau) / r. The
  digits of the rows say it, no equation is named; Dirac, Weyl, Pauli and any number of such
  particles fall so. *(built; the two bodies against Taylor's series in twice the digits,
  below one rounding; the norm of six cases within 2.1 standard errors of a random walk)*
- The wave numbers of an axis are -n/2 to n/2 - 1 times 2 pi / L, without an exception.

**A5. Check.** A program may look for its answer in any way. A *claim* is a
function of time P(t). The core puts it into A3: its jumps, its ends and the
integral of |i hbar dP/dt - H P| / hbar bound its distance from the solution on
this grid. Where a coefficient makes the norm grow, the bound grows with it. The
core prints the bound; `dt` is set by hand.

- *a level*: P = psi e^{-iEt/hbar}, psi of norm one, leaves r = |H psi - E psi|; where
  the coefficients are real a level of this grid lies within r of E. It does not say
  that no level is missing.
- *a run*: P is a curve through stored moments, whatever made them; the curve
  belongs to the claim. Taken through the part of positive energy it gives 1 to 40
  times the error of a linear run of slow electrons *(measured by two engines)*,
  10^2 to 10^5 times for Klein's step. With a force it is an estimate, printed
  with the exponent of field times time. A law of time is a table of numbers, so
  the step and the check read the same law; the passport prints how far the curve through
  all of them lies from the one through every second.
- A claim goes to a file as numbers, `claims = FILE`: psi, and the functions of the equation at the points, taken from
  their modules anew and not asked of the core. A second program that shares no line with the kernel, `dirac_check`,
  multiplies them with matrices and a transform of its own and computes the same residual, with the rounding there can
  be in it. It knows no formula of a module. *(built for a level, tools/check.cpp: one problem in 1D, 2D and 3D each, a pair,
  Schroedinger, fields from a file; of thirteen cores that were spoilt where H psi is made it saw every one)*
  Neither says that a module is the physics that was meant.

## 2. Doors

| door | does |
|---|---|
| `advance(set, t, dt, n)` | n steps for the functions named; the others stand still |
| `apply(i, a, b, O, j, t)` | psi_i <- a psi_i + b O psi_j; H is such an O |
| `measure(O, i, j, t)` | < psi_i \| O \| psi_j >, a complex number |
| `claim(n, P, i hbar dP/dt, t)` | the length of i hbar dP/dt - H_n P over that of P, the core's own judgement of an answer |
| `keep(file)` | the run to a file, from which it goes on |

A program calls these five and nothing else, and leaves a state and the energy it claims for
it; whoever ran it calls `claim`. *(built; `keep` for the shell, a line of the config)* Only the first two change psi. Beside
them stand two doors that only read, for the shell: a picture, psi_m^+ O psi_n kept along some
axes, and all psi as numbers. The window looks at a second core, into which those numbers are
put: it cannot touch the run. *(built)* The core computes what is written, physical or not;
it refuses, with a reason, only what cannot be computed, a value that is not a number
among it.

Below them stand the doors of the machine, the only code that knows on what it runs
*(built for the threads of one machine, `threads = 8`, without cuts and copies; a sum along
kept axes is still a loop of the core)*:

    take(bytes per point)              memory
    loop(space, planes, n, f)          f writes at its own point only; space is r or k
    sum(space, n, M, axes, f, out)     M numbers at once; the axes named are kept (lines, maps); a tree
                                       over rows and planes, so the bits do not depend on how the
                                       grid is cut
    most(space, n, M, f, out)          the loop, and of M numbers that every point says the largest
    transform(field, n, direction)
    copy(to, from)                     card, host, another part, file

One rule for any machine: a part is a set of functions times a slab of the grid.
Contraction of a product and a sum is off in every compiler.

## 3. Language

| kind | what it gives | serves as |
|---|---|---|
| function of a point | `(x or k, p) -> up to 4^p complex numbers`; names the rows it fills, or gives one number and the line names them | field, kinetic operator, region, basis, form of the initial state |
| program | doors in order and arithmetic on what they return; it ends in a claim | stationary states, spectra, self-consistency |

A function of a point is pure and sees no door; a program adds no term to A3. All else is
lines of text. *(built)* A line gives a name to a number, to a law, a list (t, value) read as a
cubic through the four nearest, or to a function put somewhere with its numbers; and one kind of
phrase, the operator of A2, says all the rest:

    packet = gauss w=2.12 k=1 x=-10          a name: a function, its width, wave vector, centre
    hill   = gauss height=0.6 w=1.5
    hill.x = 0:3 20:-17                      a number of it follows time

    column = 1 0 0 0                         a column, any 2^p numbers
    psi = energy packet column                 the state at the start: basis, function of the point, column, all named
    H   = kinetic + hill - 3i edge           the equation; the last one catches what comes to the edge
    see density = 1, basis w1 basis', ..     a question: over time the norm, over r or k the density, whole, and the share
                                             that each number of the state has in it, in each of `bases`
    see inflow = -2i D eps / hbar            what comes into the shape D, no gradient and no velocity
    see spin = B1, B2, B3                    an arrow, one question of three parts

What is asked is of two kinds. A *quantity* is an operator, and its answer the mean of it: a number or an
arrow, the eight lines of the table in A2, and no basis is a part of it, for the mean is the same in all.
The *record* is the numbers psi is written in; their shares in the density are those of the vectors of a basis, on
each of which some quantities have one value for certain. So sum_a (value of Q on a) |psi_a|^2 is < Q >
for the quantities that name the basis. Sigma and B Sigma B^+ are two quantities, not one in two bases:
the spin, and with `energy` the spin in the frame of the electron.
Which part, and over what, time, places or wave vectors, is chosen by whoever looks; the window asks a run
that is over as well, since its film is psi itself. *(built; asked later, a question has the bits it has
when the run is asked)* Beside the questions stands what is there itself and is no mean, seen over
places: every function that the equation is made of, by its own name, whatever row it stands on, and psi, the real and
the imaginary part of its numbers in each of `bases`. *(built)*

An operator stands between two sides, and a side is a function psi_n or a column, the same 2^p numbers at every
point: the start is `basis function` put to a column, and a number of psi is a column on the left. No column is
special to the core, and it has none of its own. *(built)*

All that one state is asked shares one transform of it, and each product is summed over the points where
it ends, r or k. *(built; against twice the digits both ways are right to the last one)*

A field, a kinetic operator, a region, an absorber, a basis, an equation are no notions of the
shell: each is a name in a phrase. The names of the table (V, S, A1, B3) are lines of a file too.
A later line of a name takes the place of the earlier one, so a problem changes its equation by one more file:

    dirac barrier.cfg schroedinger.cfg       the same problem by the Schroedinger equation with spin

and two particles are written as they are on paper, with no word of the kernel for the second one:

    H = first + second + mass + force        kernel/configs/pair_on_a_line.cfg; three_on_a_line.cfg has three

The number of axes is a number. What every axis has, a width, a centre, the points of the box, is
given once for all of them or as a list: `dirac well.cfg axes=3` is the round well in space.

There is no arithmetic on measured numbers in a line: an answer is < O > itself, not divided by the
norm, and a mean, a width, an angle belong to whoever reads it. Where the numbers of a law come
from is not the kernel's business.

A function of a point may be given by its numbers at the points of the grid, `cloud = @file on=S`: a field,
a kinetic operator over k, a state. It stands in a phrase like any other, and `pulse cloud` makes it follow
time. The file is what `maps` writes, places and columns, so the answer of one run is a field of the next. Each line
belongs to the nearest point; a file that has not every point once is refused, and how far its places lie from the
points is printed and not judged. Nothing is interpolated: another grid wants another file. *(built; a field, a
kinetic operator and a formula of the same numbers are the same run, bit for bit)*

A run is psi, the number of its step and what it has told; the core holds nothing else from step to step. The line
`keep = FILE` keeps it at every row and where it is told to stop, and the same command goes on with it. A run
of another problem is refused, with the line that differs.

What a region has caught in all is a sum over time, and a program keeps it: the rate at
every step, right to dt^2. *(checked: 3e-6 at the step of the run, 5 % of its time)* A shape D that
catches with the rate gamma takes away 2 gamma < D > / hbar, on its edge as well: what is in it
changes by what comes in less 2 gamma < D D > / hbar. The core holds nothing but the psi_n and the
number of the step.

One module is one file and one line of a list. x is the displacement from
the centre of the term, in r the shortest way round the box, in k the plain
difference. The author writes it for one point; the core calls it for a block of them. A function that gives several
numbers has a row for each, and a line may name others one for one: the same basis for either of two particles. A narrow
optimisation is a second body of a door, chosen by the rows in use and never by
the name of an equation; it is admitted when it agrees with the first body, which
stays as the reference. What nobody asked is not computed.

**What it reaches.** Of 72 papers drawn by a rule fixed beforehand the code of
c90ae69 posed 6 and this draft poses 36, a 37th with the energy density that is
put off (one reader). Five of them need a force, each at a point.

## 4. What holds it

| law | to be held by |
|---|---|
| a module sees the language and nothing else | `tools/walls.sh`: who may include what; no `#define`, `extern`, `static`, `const_cast` *(built)* |
| a module runs on a card as well | the same file compiled for the device, no undefined name |
| a module can be computed | a tool calls it at points of its own choice, k = 0 among them: finite, follows its units, its jumps printed; a velocity given with a kinetic operator against the differences of that operator |
| a module is what was asked for | its ask |
| the core does not change under a module | `tools/against.sh`, run by run against src/ *(built)* |
| the core is right | a turned problem gives the turned run; exact laws and closed forms, the asks of its own rows; the second checker, tools/check.cpp *(built)* |

An **ask** is one line, written before the module by somebody else: a question, its
closed form, the ranges of the parameters, the printed source. A tool picks the
numbers, refines the grid to find its own error, and then spoils the module: twice
as large, the other sign. The ask has to turn red each time. A commit holds asks or
modules, never both. An exact law (energy, norm) is no ask: it holds for the wrong
module too. An ask and a module that are wrong in the same way pass.

Includes go down only: modules see the language; machine < core < shell see it too,
and the shell joins modules to the core. The window hangs on the shell. *(built)* Asks and
their tools live outside the core.

## 5. Passport

Printed by every run, computed and not declared: the weight on the shortest wave of the
grid and at the seam of the box (signs, not proofs, that the grid is fine enough and the
box large enough); the change of norm and energy; how far a law lies from the curve through
every second of its numbers; the fingerprint of modules and config; for every program the
residual of what it claims; how far the answers lie from those of the same problem with a longer step,
which goes beside the run. *(built)* That is a sign of the error and no bound. The step is longer
by the golden ratio and not by two: at a step that turns the phase of 2 m c^2 a whole number of times
a step twice as long is wrong by the same amount *(measured: 6.5e-4 in an energy, where a step twice as long
lets expect 5e-11 and this one 6.5e-4)*. With rung 6 the bound of A5, or its estimate; with rung 7
the share of self-action and the density in the fullest cell (a force at a point depends on
the spacing there).

## 6. Ladder

src/ stays untouched as the judge until rung 5. A number differs from it only with the
reason named. Good solutions stay.

| # | rung | closed when |
|---|---|---|
| 1 | the table of 4^p in r and k, complex; the step as a table; N functions; the doors; the level *(built)* | the factor against its series in extended precision for p = 0 to 3; no drift; five runs of src/ to rounding; orders 2 and 4; two levels found by a program and judged by the core; five spoilt cores seen |
| 2 | the shell: configs, questions, the passport; the window on it *(built)* | every line of tools/suite.txt agrees with src/, each difference with its reason named and tried (kernel/configs/suite.txt); the pair and the three on a line posed by a config alone |
| 3 | the state in a file: `keep = FILE`; a function of a point given by numbers from a file *(built)* | n + n steps equal 2n bit for bit, stopped anywhere, with a law, a program before the run and an absorber; numbers in place of a formula give the same run (tests/test_keep.cpp) |
| 4 | the second checker *(built, for a level)* | both checkers judge a level alike, and see a spoilt core |
| 5 | src/ goes, its window with it | each of its good solutions is carried over or let go by name; its last commit stays the judge of the later rungs |
| 6 | the bound on a run | it is nowhere below the error where the answer is known (a resonance, a pulse, Klein's step); halving the step divides it by 2 to the order of the table, down to a floor that is printed |
| 7 | the force at a point | functions mixed by a unitary matrix and then run are the run and then mixed; two functions under exchange against their closed form; Soler's soliton through every row; the order of the table is kept; no drift |
| 8 | one card, then several | every cut of the grid gives the same bits; the runs agree within a bound named beforehand |

A closed rung is run again at every later one. If rung 7 disappoints, the rest stays whole.

## 7. Limits, and what comes later

**Limits.** The box is periodic: what leaves returns, unless a region catches it.
The grid is uniform: a smooth nucleus of charge Z needs a spacing of about 0.2/Z,
and all electrons of a neutral atom fit 1024^3 up to Z of about 10. One function
of four components at 1024^3 is 69 GB and a few atomic units of time a week on
one card (derived); the check of such a run needs 0.4 to 0.9 TB, so it is printed
as not checked. A force at a point that attracts through V collapses in 2D and 3D as
the grid is refined; through S it has a standing soliton in 3D (Soler's). A filled
negative sea that acts on itself is not posed in 2D and 3D. A joint function takes an
axis for every coordinate: two particles in a plane take four *(checked: 2e-15 against
the product of two runs)*, two electrons in 3D six, 4 GB at 16 points an axis.
Second quantisation, curved coordinates and graphics are outside.

**Later, each a rung of its own.**
- *Range.* Between points only V acts at once, phi_V = G(k) rho_V: the unit matrix
  changes no density, so the factor stays exact and nothing is repeated. With it
  come kinds of functions (one more index on the densities) and the isolated
  charge (a part of G given in r).
- *Waves.* Everything else that has a range travels: the transverse A, an
  attracting S. V stays at once: with a memory of its own it heats matter.
- *A third factor*, a sum of projectors: pseudopotentials, exchange at a range.
- *Products of r and k* in the equation: a velocity that depends on the place.
- *An energy density* of the densities of the point; the table G is its quadratic
  case.
- *A search for the step* whose bound fits a tolerance.

**Self-consistency needs no notion of its own.** A program that looks for a state
making its own field keeps the functions of its last rounds beside it: they stand still,
each with a share of the occupation, and their densities are the mixture. The claim is
judged in the field its own functions make, with the mixture gone.

**Open.** A net magnetic flux through the box.
