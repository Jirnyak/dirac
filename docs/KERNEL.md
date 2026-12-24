# The kernel

A draft that is still discussed. Nothing here is built unless it says so.

A small core that is trusted, and modules that are not. The core knows one table,
one equation and one check. It holds the statement; anything may look for the
answer; the core checks what was found. A module is data or a pure function; it
cannot reach the state. Whoever writes one does not have to be right for the core
to stay right.

Everything is for the Dirac equation. The Schroedinger equation is its limit and
one entry of the same table; nothing is built for it alone.

## 1. Axioms

**A1. State.** N wave functions psi_n(r, t), 2^p complex components each (p = 2 for
the Dirac equation), on one periodic uniform grid in 1, 2 or 3 dimensions. Each
has a kinetic operator with its own parameters (the mass is one) and an
occupation f_n, any real number. Nothing else evolves: a field follows a law of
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
its parameters it gives complex coefficients on the rows it names. An operator is

    O = sum_s P_s(r) Q_s(k),      P_s and Q_s functions of a point.

Out of the core go the numbers < psi_m | O | psi_n > and nothing else. A column is
a formula of a few of them.

*Reading.* psi is 2^p complex functions, and which ones is a choice. A *basis* is a
function of the point k whose matrix B is unitary, with a name for every amplitude
of B psi. It writes a packet, psi = B^+ w f, and reads a run; the step never sees
it. The state is one and a basis only a way to write it: a run made wholly in
another basis and taken back is the same run. *(checked: 1e-13 inside Klein's step,
1e-12 after 6000 steps in a well)* Numbers alone do not say which way they are
written, so a packet names its basis, and there is no default. B = 1 names the signs of beta and Sigma_z: |psi_a|^2 is a quarter of the sum of
the rows 1, beta, Sigma_z and beta Sigma_z, each with its sign. The free solutions
name the signs of the energy and of the mean spin. "An electron with its spin up"
is a word of that second basis and no notion of the kernel: where a field acts,
its weight changes. The weights add up to one in every basis; the squares add up to
|psi(k)|^2 at every k, and to the density at every r only where B does not depend on
k. *(built for these two, one table for writing and reading; checked: 4e-16 of the
peak over k, up to 0.18 over r inside Klein's step)*

**A3. Equation.** One, for every run:

    i hbar d(psi_n)/dt = [ eps_n(k) + phi(r, t) + F(r, t) ] psi_n
    F = sum_ab Gamma_a G_ab rho_b,      rho_b(r, t) = sum_m f_m psi_m^+ Gamma_b psi_m

- **eps_n** the kinetic operator, a function of the point k: for Dirac m c^2 on
  beta and c hbar (k - kappa) on alpha. The centre kappa may follow a law of time:
  a uniform vector potential, the wave vector of a crystal.
- **phi** the given fields, functions of the point r. A coefficient may be complex:
  V - iW takes the norm away where W > 0; the other sign, or an imaginary part on
  another row, makes it grow. There is no separate absorber and no refusal of gain.
- **G** the force at a point, a table of real numbers, G_ab = G_ba. It has no index
  of the function: it sees the densities of the point, sixteen for p = 2, not whose
  they are.
  Its energy, 1/2 rho G rho, exists by construction.

*What it is.* Without G the equation is linear: one electron, or functions that do
not act on each other. With G it is a field acting on itself, and the numbers say
which. A bare table is N classical Dirac fields: a function alone acts on itself,
which makes a soliton and which an electron does not do. With exchange written in,
G_bb = g_b - (x / 2^p) sum_a s_ab g_a (s_ab = +1 or -1 as Gamma_a and Gamma_b commute
or not), it is one determinant for x = 1 and n kinds in equal states for x = 1/n:
a function alone then feels nothing. *(checked at a point: 1e-13 against the sum
over pairs)* The core does not know which is meant; the passport prints the share
of self-action.

Particles without a mean field are a given field on the grid of their coordinates:
two on a line are one function on a 2D grid with p = 2, three on a line one on a
3D grid with p = 3. *(two: checked in a throwaway core)* It ends where the grid
ends, at three coordinates, and is the oracle for the rest.

**A4. Step.** A product of factors, each the exact flow of its part: the free one
in k, the local one at each point by itself. A table of numbers (a, b) orders them.
*(built for V, S, W; the order is written out, not a table)*

- A given field is taken at the moment of the factor; a parameter of eps that
  follows a law, inside the free factor, at the two Gauss moments, or an order
  above two is lost.
- With a force the local factor is the equation of one point, closed in the
  matrix D = sum_n f_n psi_n psi_n^+ of that point: every function there is turned
  by the same matrix. It is solved to rounding by a power series, the factor cut
  until the last term is rounding: no transform, nothing that can fail to settle.
  *(checked at one point for p = 2, not in a run: 1e-14 up to a turn of 3 radians,
  at the price of the averaged field it replaces)*
- Every factor of a step, local or free, turns psi by one radian more, and the last
  takes all of them back: no phase is ever near one, whatever the mass and the
  kinetic operator. *(built for the local factors of Strang; a free factor without
  rest energy still has phases near one, and the norm of a heavy Schroedinger
  particle drifts by 0.3 of a rounding a step)*
- The shortest wave of the grid has no direction. Where the kinetic operator
  differs between +pi/h and -pi/h, that wave gets its energy as a number. *(checked
  on matrices in one and two dimensions; in the tree that wave still has k = 0)*

**A5. Check.** A program may look for its answer in any way. A *claim* is a
function of time P(t). The core puts it into A3: its jumps, its ends and the
integral of |i hbar dP/dt - H P| / hbar bound its distance from the solution on
this grid. Where a coefficient makes the norm grow, the bound grows with it. The
core prints the bound; `dt` is set by hand.

- *a level*: P = psi e^{-iEt/hbar}, psi of norm one, leaves r = |H psi - E psi|, by
  `apply` and `measure`; where the coefficients are real a level of this grid lies
  within r of E. It does not say that no level is missing.
- *a run*: P is a curve through stored moments, whatever made them; the curve
  belongs to the claim. Taken through the part of positive energy it gives 1 to 40
  times the error of a linear run of slow electrons *(measured by two engines)*,
  10^2 to 10^5 times for Klein's step. With a force it is an estimate, printed
  with the exponent of field times time. A law of time is a table of numbers, so
  the step and the check read the same law and nothing hides between two moments.
- A claim goes to a file as numbers. A second program that shares no line with the
  core computes the same residual. *(tried: 32 lines saw five spoilt cores)*
  Neither says that a module is the physics that was meant.

## 2. Doors

| door | does |
|---|---|
| `advance(set, t, dt, n)` | n steps for the functions named; the others stand still |
| `apply(i, a, b, O, j, t)` | psi_i <- a psi_i + b O psi_j; H is such an O |
| `measure(O, i, j, t)` | < psi_i \| O \| psi_j >, a complex number |
| `keep(file)` | the state to a file; a run begins from a file as from any initial state |

A program calls these four and nothing else. Only the first two change psi: a
window, a file, an analysis have no door that writes. *(built for the window)* The
core computes what is written, physical or not; it refuses only what cannot be
computed, and stops with a reason and an exit code at the first value that is not
a number. *(not built: a nan run ends with code 0)*

Below them stand the doors of the machine, the only code that knows on what it runs:

    take(bytes per point)              memory
    loop(space, planes, n, f)          f writes at its own point only; space is r or k
    sum(space, n, M, op, axes, f, out) M numbers at once, added or the largest; the axes named are kept
                                       (lines, maps); a tree over rows and planes, so the bits do not
                                       depend on how the grid is cut
    transform(field, n, direction)
    copy(to, from)                     card, host, another part, file

One rule for any machine: a part is a set of functions times a slab of the grid.
Contraction of a product and a sum is off in every compiler.

## 3. Language

| kind | what it gives | serves as |
|---|---|---|
| function of a point | `(x or k, p) -> up to 4^p complex numbers`; names the rows it fills | field, kinetic operator, region, basis |
| packet | `(x, p) -> 2^p complex numbers` | initial wave function |
| law | numbers (t, value), a cubic through them; it names the term and the parameter it moves | any parameter in time, a centre too |
| table | real numbers on the pairs of rows, 136 for p = 2 | G, the force at a point |
| integrator | numbers (a, b); the core measures the order | step |
| program | doors in order and arithmetic on what they return; it ends in a claim | stationary states, spectra, self-consistency |

Two sorts: a *row* (the first five) is numbers or a pure function and sees no
door; a *program* sees the four doors and adds no term to A3.

A **region** is a word that unfolds: a smooth D(r), 1 inside and 0 outside, and a
rate gamma. It is the field -i gamma D on row V and the columns < D >, < D Sigma >,
(2 / hbar) Im < D eps > (what comes in: no gradient, no velocity) and
2 gamma < D > / hbar (what is caught). *(built: the detector, by the gradient;
`absorb` is still a term of its own)*

A **column** is a line of the config, not a module; with its point left free it is
a map. One module is one file and one line of a list. x is the displacement from
the centre of the term, in r the shortest way round the box, in k the plain
difference; every parameter states its unit. A field measured or made by another
program is a function of the point that reads its grid from a file. A narrow
optimisation is a second body of a door, chosen by the rows in use and never by
the name of an equation; it is admitted when it agrees with the first body, which
stays as the reference. Columns nobody asked for are not computed.

**What it reaches.** Of 72 papers drawn by a rule fixed beforehand the code of
c90ae69 posed 6 and this draft poses 36, a 37th with the energy density that is
put off (one reader). Five of them need a force, each at a point.

## 4. What holds it

| law | held by |
|---|---|
| a module sees the language and nothing else | include wall; no `#define`, `extern`, `const_cast` |
| a module runs on a card as well | the same file compiled for the device, no undefined name |
| a module can be computed | a tool calls it at points of its own choice, k = 0 among them: finite, follows its units, no jump; a velocity given with a kinetic operator against the differences of that operator |
| a module is what was asked for | its ask |
| the core does not change under a module | `tools/same.sh` |
| the core is right | exact laws and closed forms, the asks of its own rows; the second checker |

An **ask** is one line, written before the module by somebody else: a column, its
closed form, the ranges of the parameters, the printed source. A tool picks the
numbers, refines the grid to find its own error, and then spoils the module: twice
as large, the other sign. The ask has to turn red each time. A commit holds asks or
modules, never both. An exact law (energy, norm) is no ask: it holds for the wrong
module too. An ask and a module that are wrong in the same way pass.

Includes go down only: modules see the language; machine < core < shell see it too,
and the shell joins modules to the core. The window hangs on the shell. Asks and
their tools live outside the core.

## 5. Passport

Printed by every run, computed and not declared: the bound of A5, or its estimate;
the weight at the edge of the band and at the seam of the box (signs, not proofs,
that the grid is fine enough and the box large enough); the drift of norm and
energy; the share of self-action; the density in the fullest cell (a force at a
point depends on the spacing there); the fingerprint of modules and config.

## 6. Ladder

The core of today is rebuilt in place. Formats may change. A number changes only
with its reason named, and is then the reference. Good solutions stay.

| # | rung | closed when |
|---|---|---|
| 1 | arithmetic of the norm, the radian, the detector *(built)* | no drift, at rest and with an absorber too |
| 2 | what serves one problem goes out: about 200 lines; loud refusals | the other columns unchanged; an exit code for nan and for a directory given as a config |
| 3 | the machine doors; modules as device functions | every cut of the grid gives the same bits |
| 4 | the state in a file | n + n steps equal 2n bit for bit |
| 5 | the table of 4^p in r and k, complex; the step as a table; the radian in every factor | a matrix with chosen levels against Q e^{-iLt} Q+; the same rows from r and from k; 10^6 applications without drift, for a heavy particle without rest energy too; a complex matrix against its series; all of it for p = 2 and p = 3 |
| 6 | functions of a point with centres and laws; regions, columns and maps; `equation` goes | eighteen known problems, the pair and the three on a line posed without a line in the core |
| 7 | N functions side by side; the four doors; the level by H; the second checker | the nineteenth problem, a level, found by a program and judged by both checkers |
| 8 | the bound on a run; integrators as rows | the bound is nowhere below the error where the answer is known (a resonance, a pulse, Klein's step); halving the step divides it by 2 to the order of the table, down to a floor that is printed; the second checker gives the same number to rounding |
| 9 | the force at a point | a factor equals its two halves to rounding; Soler's soliton through every row; a function alone under the exchange table moves as a free one; the order of the table is kept |
| 10 | one card, then several | the runs agree within a bound named beforehand |

Rungs 1 to 8 need no force. If rung 9 disappoints, everything before it stays whole.

## 7. Limits, and what comes later

**Limits.** The box is periodic: what leaves returns, unless a region catches it.
The grid is uniform: a smooth nucleus of charge Z needs a spacing of about 0.2/Z,
and all electrons of a neutral atom fit 1024^3 up to Z of about 10. One function
of four components at 1024^3 is 69 GB and a few atomic units of time a week on
one card (derived); the check of such a run needs 0.4 to 0.9 TB, so it is printed
as not checked. A force at a point that attracts collapses in 2D and 3D as the
grid is refined. A filled negative sea that acts on itself is not posed in 2D and
3D. The grid has three axes: a joint function of two electrons in 3D is outside,
whatever p. Second quantisation, curved coordinates and graphics are outside.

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
making its own field mixes the fields of its last rounds and hands the mixture in
as a given field. The core adds the check of A5.

**Open.** Half a wave as the default centre of eps, which would remove the rule of
the shortest wave: not before it is tried in the tree and in 3D. A net magnetic
flux through the box.
