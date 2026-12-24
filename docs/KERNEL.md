# The kernel

A draft that is still discussed. Nothing here is built unless it says so.

A small core that is trusted, and modules that are not. The core knows one
equation, one table and one way to measure, and it checks what a module or a
program claims. A module is data or a pure function; it cannot reach the state.
Whoever writes one does not have to be right for the core to stay right.

Everything is for the Dirac equation. The Schroedinger equation is its limit and
one entry of the same table; nothing is built for it alone.

## 1. Axioms

**A1. State.** N wave functions psi_n(r, t), four complex components each, on one
periodic uniform grid in 1, 2 or 3 dimensions. Each has a kinetic operator with
its own parameters (the mass is one), a constant shift of k, and an occupation
f_n, any real number. A function may be told to stand still. Nothing else evolves:
a field is a formula in t or is computed from the psi_n of the moment. The psi_n
and the number of the step hold the run.

**A2. Table.** Sixteen matrices, products of rho_i (upper and lower pair) and
sigma_j (spin), Dirac-Pauli representation, gamma5 = rho_1. Every 4x4 matrix is a
combination of them with complex coefficients, so there is no seventeenth.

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

The names are those of the Dirac equation. For another kinetic operator the rows
are the same matrices with another meaning.

**A3. Equation.** One, for every run:

    i hbar d(psi_n)/dt = sum_a Gamma_a [ eps_na(k - kappa_n(t)) + phi_a(r, t) + sum_s L_sn phi_sa(r, t) ] psi_n
    phi_sa(k) = sum_b G_s,ab(k) rho_sb(k),      rho_sb = sum_m f_m L_sm psi_m^+ Gamma_b psi_m

- **eps** the kinetic operator: for Dirac m c^2 on beta and c hbar k on alpha.
- **phi_a** the given fields. A coefficient may be complex: V - iW takes the norm away
  where W > 0, and an imaginary part on another row takes it from some components
  and gives it to others. There is no separate absorber.
  as Gamma is one on the four components; diagonal for now, one number for each
  function, one unless given. The kernel has no word "charge": it is the name of
  L where the coupling happens to be a product. A function with L = 0 feels
  nothing and is felt by nothing. Given fields act through an L as well.
- **kappa_n(t)** a uniform vector potential times L_n, plus the constant shift.
- G_ab(k) = conj G_ba(k) and G_ab(-k) = conj G_ab(k): without both, neither energy
  nor momentum is conserved. The core asks for a <= b and fills in the rest.

*What it is.* A mean field: exact for classical Dirac fields, a limit for many
weakly coupled particles. It is not the equation of one electron acting on itself:
hydrogen comes out at -0.24 instead of -0.5 hartree. One electron has L = 0.
Exchange is absent, but for contact forces, where it is a table G of its own.

**A4. Step.** A product of factors, each exact for the field it is given: the local
one in r, the free one in k. A table of numbers (a, b) orders them. *(built for V,
S, W; the order is written out, not a table)*

- A given field is taken at the moment of the factor; a uniform A(t), inside the
  free factor, at two moments, or an order above two is lost.
- A field of the densities is that of the densities **averaged over the factor**,
  repeated until they stand still. One rule for all rows; where the rows in use
  commute it is the exact flow. If it does not settle, the run stops.
- The first local factor of a step turns psi by one radian more, the last takes it
  back: no phase is ever near one, whatever the mass. *(built)*
- The shortest wave of the grid has no direction. Where the kinetic operator
  differs between +pi/h and -pi/h, that wave gets its energy as a number. *(checked in
  one dimension: no false level, and left and right stay equal)*

**A5. Measurement.** Every observable is made of numbers

    < psi_m | sum_s w_s(r) sum_a Gamma_a v_sa(k - kappa_n) | psi_n >,

m = n being the ordinary case. A velocity is never given: it is the derivative of
eps. A column is a formula of a few such numbers.

**A6. One way.** Inside `advance` the state is changed by the factors of A4 and by
nothing else. Out of the core go numbers and copies; a window, a file, an analysis
program have no door that writes. *(built for the window)*

**A7. No judgement.** The core computes what is written, physical or not. It
refuses only what cannot be computed, and it stops, with a reason and an exit
code, at the first value that is not a number.

**A8. Checked, not believed.** A program may look for its answer in any way. What
counts is what the core finds when it checks the finished result:

- *a stationary state*: one step on a copy gives r = |S psi - lambda psi| hbar / dt,
  and a level lies within r of the energy. It does not say that no level is missing.
- *a run*: a smooth curve through stored moments, put into A3, leaves a residual
  whose integral bounds the error, whatever the step and the integrator. Sharp for a
  linear run of slow electrons; with a strong field of the densities it is true and
  too large to be of use.

The accuracy of a run is asked for by `tolerance`; the core takes the longest step
whose bound fits. `dt` is there for a run by hand and is checked all the same.

## 2. Doors

| door | does |
|---|---|
| `advance(set, t, dt, n)` | n steps for the functions named; the others stand still |
| `apply(i, a, b, O, j)` | psi_i <- a psi_i + b O psi_j, O of the form A5; H is such an O |
| `measure(O, i, j)` | < psi_i \| O \| psi_j >, a complex number |
| `keep(file)` | the state to a file; a run begins from a file as from any initial state |

A program calls these four and nothing else. Below them stand the doors of the
machine, the only code that knows on what it runs:

    take(bytes per point)              memory
    loop(space, planes, n, f)          f writes at its own point only
    sum(space, n, M, op, keep, f, out) numbers, lines or maps; a tree over rows and planes, so the
                                       bits do not depend on how the grid is cut
    transform(field, n, direction)
    copy(to, from)                     card, host, another part, file

One rule for any machine: a part is a set of functions times a slab of the grid.
Contraction of a product and a sum is off in every compiler.

## 3. Language

| kind | what it gives | serves as |
|---|---|---|
| function of a point | `(x or k, p) -> up to 16 complex numbers`; names the rows it fills | field, kinetic operator, region |
| packet | `(d, p) -> 4 complex numbers` | initial wave function |
| law | `(t, p) -> number` | any parameter in time |
| kernel | `(a, b, k, p) -> complex`, and, if wanted, a part in r | G |
| integrator | numbers (a, b); the core measures the order | step |
| program | doors in order | stationary states, spectra |

A **region** is a smooth function D(r), 1 inside and 0 outside, and a rate
gamma >= 0. With gamma = 0 it is a detector: < D > is inside, < D Sigma > its spin,
< grad D . v > what comes in. With gamma > 0 it catches, and says how much.
*(built: the detector, `probe`; the catching part is still a term of its own, `absorb`)*

A **column** is a line of the config, not a module. One module is one file and one
line of a list. x is the displacement from the centre of the term, the shortest way
round the box; every parameter states its unit; a kernel is asked at k = 0 too and
has to be finite there.

A field measured or made by another program is a function of the point that reads its
grid from a file. A narrow optimisation is a second body of a door, chosen by the rows
in use and never by the name of an equation; it is admitted when it agrees with the
first body, which stays as the reference. Columns nobody asked for are not computed.

**What it reaches.** 72 papers drawn by a rule fixed beforehand: 6 were posed by the
code of c90ae69, 25 by the first draft, 37 by this one, by the count of one reader.

## 4. What holds it

| law | held by |
|---|---|
| a module sees the language and nothing else | include wall; no `#define`, `extern`, `const_cast` |
| a module runs on a card as well | the same file compiled for the device, no undefined name |
| a module can be computed | the core calls it at points of its own choice, zero density and k = 0 among them: finite, follows its units, no jump |
| a module is what was asked for | its ask |
| the core does not change under a module | `tools/same.sh` |
| the core is right | exact laws and closed forms, when the core changes; solitons written through different rows must agree |

An **ask** is one line, written before the module by somebody else: a column, its
closed form, the ranges of the parameters, the printed source. The core picks the
numbers, refines the grid to find its own error, and then spoils the module: twice
as large, the other sign. The ask has to turn red each time. A commit holds asks or
modules, never both. An exact law (energy, norm) is no ask: it holds for the wrong
module too. An ask and a module that are wrong in the same way pass.

Includes go down only: modules see the language; machine < core < shell see it too, and
the shell joins modules to the core. The window hangs on the shell.

## 5. Passport

Printed by every run, computed and not declared: the bound on the error in time;
the weight at the edge of the band and at the seam of the box (the grid is fine
enough, the box large enough); rows, couplings and kernels in use, G(0); how often
the densities had to be repeated; share of an interaction that is a function acting
on itself; columns that depend on the gauge; drift of what should be conserved;
fingerprint of modules and config.

## 6. Ladder

The core of today is rebuilt in place. Formats may change; numbers and good
solutions may not.

| # | rung | closed when |
|---|---|---|
| 1 | arithmetic of the norm, the radian, the detector *(built)* | no drift, at rest and with an absorber too |
| 2 | what serves one problem goes out: about 200 lines; loud refusals | the other columns unchanged |
| 3 | the machine doors; modules as device functions | every cut of the grid gives the same bits |
| 4 | the state in a file | n + n steps equal 2n bit for bit |
| 5 | the table of sixteen in r and k, complex; the step as a table; `equation` goes | a matrix with chosen levels against Q e^{-iLt} Q+; the same rows from r and from k; 10^6 applications without drift |
| 6 | functions of a point, regions, columns in the config | nineteen known problems posed without a line in the core |
| 7 | N functions, couplings, G, averaged densities | order 2 for every pair of rows; Soler's soliton through every row; two solitons collide |
| 8 | the four doors; the block method; the check of a level | levels in closed form for two coupled functions, by either sign of the force |
| 9 | the bound on a run, `tolerance`, integrators as rows, kappa(t) | the bound holds at a resonance, for a short pulse, for Klein's step |
| 10 | one card, then several | the runs agree within a stated bound |

## 7. Limits, and what comes later

**Limits.** The grid is uniform: a nucleus of charge Z needs a spacing of about 0.2/Z.
All electrons of a neutral atom fit 1024^3 up to Z of about 10. In gold half of the
spin-orbit coupling is made within 0.02 a.u. of the nucleus, inside one cell.
A filled negative sea that acts on itself is not posed in 2D and 3D. 1024^3 at the
resolved step gives a few atomic units of time a week on one card (derived, not
measured); the long step of A8 needs
memory that is not there. Second quantisation, a joint function of several
electrons in 3D, curved coordinates and graphics are outside.

**Later, each a rung of its own.**
- *A third factor*, a sum of projectors, exact as well: heavy atoms through a
  pseudopotential (their spin-orbit coupling is then put in, not derived), exchange
  at finite range.
- *Products of r and k*: a velocity that depends on the place.
- *An energy density* of the sixteen densities, one number; the core takes the
  fields as its slopes.
- *An off-diagonal coupling L*: functions that turn into one another.
- *Fields that remember*: the transverse A and an attractive S. V acts at once: with
  a memory of its own a repulsive V radiates negative energy.
  For one wave of the field, w = c k and s its source, the past is two sums:

      phi(t) = phi(0) cos(w t) + w [ sin(w t) C - cos(w t) D ],
      C = integral cos(w t') s dt',   D = integral sin(w t') s dt',

  which is the wave equation begun from phi(0), the static field of the densities. Two arrays
  for each field hold everything the past still does.

**Self-consistency needs no notion of its own.** A program looking for a state that
makes its own field must mix the fields of the last few rounds, or it may never
settle. The mixed field is made by copies of the functions that stand still, each
with a weight as its occupation, of either sign. *(checked in one dimension, a strong attraction: with
one copy the pair did not settle in 100 rounds, with four in 27, on the levels of
the closed form)* The price is memory, one set of functions for each copy.

**Open.** A net magnetic flux through the box. Isolated Coulomb costs eight times
the transforms of a periodic one.
