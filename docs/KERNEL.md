# The kernel

A draft that is still discussed. Nothing here is built unless it says so.

A small core that is trusted, and modules that are not. The core knows one
equation, one table and one way to measure. A module is data or a pure
function in the language of the core; it cannot reach the state. Whoever
writes a module does not have to be right for the core to stay right.

Four parts: the axioms (what is trusted), the doors (what the core does when
asked), the language (what a module can say), the ladder (in which order it is
built, and when a rung counts as done).

## 1. Axioms

**A1. State.** N wave functions psi_n(r, t), each of four complex components,
on one periodic grid in 1, 2 or 3 dimensions. Each has its own numbers: mass,
occupation, and a charge for every row of the table, one unless given. Nothing
else evolves: a given field is a formula in t, a field of the densities is
computed from the psi_n of the moment. Knowing the psi_n and t is knowing
everything, and a file that holds them holds the run.

**A2. Table.** Sixteen matrices Gamma_a = rho_i x sigma_j. Every Hermitian 4x4
matrix is a real combination of them, so there is no seventeenth.

| row | matrix | as a field | as a density |
|---|---|---|---|
| V | 1 | electrostatic potential | density |
| S | beta | scalar potential, mass | scalar density |
| A x3 | alpha | vector potential | current |
| P | i beta gamma5 | pseudoscalar | pseudoscalar density |
| B x3 | Sigma | exchange, Zeeman field | spin density |
| B0 | gamma5 | axial potential | chirality |
| M x3 | beta Sigma | anomalous moment, magnetic part | |
| E x3 | i beta alpha | anomalous moment, electric part | |

**A3. Equation.** One, for every run:

    i hbar d(psi_n)/dt = sum_a Gamma_a [ eps_a(k - kappa(t)) + q_na phi_a(r, t) ] psi_n - i W psi_n
    phi_a = (given fields) + sum_b G_ab * rho_b
    rho_b = sum_m f_m q_mb psi_m^+ Gamma_b psi_m

A row of the table is used four times: as a field in r, as a part of the
kinetic operator in k, as a density that is measured, as a density that is the
source of a field. The Dirac equation is eps = (m c^2 on beta, c hbar k on
alpha). The charge stands on both sides, at the source and at the receiver;
without that, and without G_ab = G_ba, neither energy nor momentum is
conserved. The sum over m has no
exception: every function acts on every function, itself included. What the
psi_n are, real currents or orbitals of an approximate state of many electrons,
is not said here: the equation is the same.

**A4. Step.** The equation has two parts, one that depends on r alone and one
that depends on k alone. A step is a product of their factors, each exact by
itself: the local one, e^{-i M b dt/hbar}, and the free one, e^{-i T a dt/hbar}. A table of
numbers (a, b) says in which order. Every factor takes the field of its own
moment. *(built: V, S, W; one table, Strang)*

**A5. Measurement.** Every observable is

    < psi | w(r) sum_a Gamma_a v_a(k) | psi >,

a weight in space, rows of the table, a function of the wave vector. The weight
may use a number measured before it: the width of a packet needs its centre.
w and v do not commute; the real part is taken, which is (w v + v w) / 2, one
ordering for every column.
*(checked: all 37 physical columns of today, to 1.5e-14)*

**A6. One way.** The state is changed by the doors of section 2 and by nothing
else. Into the core go a config and modules, before the run starts. Out of it
go numbers and copies: a window, a file, an analysis program read, and have no
door that writes. *(built for the window)*

**A7. No judgement.** The core computes what is written. It refuses only what
cannot be computed: a line that is not in the language, a number that is not
finite, memory that is not there. Whether a run means anything is up to
whoever starts it; the passport of the run (section 5) says what was done.

## 2. Doors

What the core does when asked. There is no other way to the state.

| door | does | who may call it |
|---|---|---|
| `local(b, t)` | multiplies by the local factor | the step |
| `free(a)` | multiplies by the free factor | the step |
| `field(t)` | puts phi_a on the grid: given terms, then sources through G | the step, a program |
| `measure(column)` | one number of the form A5 | a program, the output |
| `combine(c)` | psi_i <- sum_j c_ij psi_j | a program |
| `advance(n)` | n steps | a program, the output |
| `keep`, `resume` | the whole state to a file and back, bit for bit | anyone |

Below them stand four doors of the machine, the only code that knows whether
it runs on a processor or on a graphics card, on one or on several:
`loop`, `sum`, `transform`, `copy`. A port replaces these four and nothing else.

## 3. Language

Two sorts of module. A **row** is numbers and pure functions; it calls no
door. A **program** is a sequence of doors; it adds no physics.

| kind | what it gives | serves as |
|---|---|---|
| shape | `double (x, p)` | field, weight, region, absorber |
| packet | `complex (d, p)` | initial wave function |
| law | `double (t, p)` | any parameter in time; kappa(t) |
| symbol | `(k, p) -> 16 numbers` | kinetic operator eps_a; v_a of an observable |
| kernel | `double (k, p)` | interaction G |
| closure | `(16 densities, p) -> 16 fields` | a field that is a local function of the densities |
| column | weight, symbol, name, unit | observable |
| integrator | numbers (a, b), order claimed | step |
| program | doors in order | stationary states, self-consistency |

One module is one file and one line of a list. Fields measured or made by
another program enter as a shape that reads the grid from a file.

A run is a config: functions, fields, couplings, a palette of columns. Columns
nobody asked for are not computed. A narrow optimisation is a second body of a
door, admitted when it agrees with the first one; the first one stays, as the
reference.

**What it reaches.** Fifty real problems were laid on this language on paper:
11 are posed by the code of today, 43 by this language with rows and programs
alone. Outside: a net magnetic flux through the box (2), a coupling matrix
between functions, a dynamic field with a source, exchange, a velocity that
depends on r, a joint function of two electrons in 3D (1 each).

## 4. What holds it

| law | held by |
|---|---|
| a module sees the language and nothing below or beside it | include wall: each module is compiled alone |
| a module runs on a card as well | the same file compiled for the device, without a card |
| a name stands beside its value | one row per item, no parallel lists |
| the core does not change under a module | `tools/same.sh`: the runs stay the same |
| a module is right | its oracle: a closed form or an exact law, the order claimed, and one wrong line that turns the check red |

No oracle, no entry in the list. The author of a module changes neither the
core nor an existing check in the same commit.

Includes go down only: machine < language < core < modules < shell. The window
hangs on the shell.

## 5. Passport

Printed by every run, computed and not declared: rows of the table in use;
couplings, and that exchange is absent; integrator, and its order for these
rows; m c^2 dt / hbar and the distance to the nearest resonance n pi; columns
that depend on the gauge; drift of what should be conserved; fingerprint of the
modules and of the config.

## 6. Ladder

| # | rung | closed when |
|---|---|---|
| 1 | arithmetic of the norm made cheap *(built)* | no drift: the norm within three times the random walk of its rounding, a 3D step at least 1.5 times faster |
| 2 | the four machine doors; modules as device functions; include wall | the 37 runs unchanged; every module compiles for a device on a machine without one |
| 3 | columns as rows, a palette in the config | a new column is one file and one line; the 37 columns agree to rounding |
| 4 | the table of sixteen in r and in k | V + S + W unchanged; a uniform A equals a shift of k; a general matrix against its Taylor series |
| 5 | N functions, charges, G(k) | N = 1 unchanged; N uncoupled equal N runs bit for bit; solitons in closed form; energy and momentum conserved |
| 6 | `keep` and `resume` | n + n steps equal 2n steps bit for bit |
| 7 | `combine` and programs; the energy filter becomes one | two coupled functions brought to a stationary, orthonormal pair |
| 8 | integrators as rows; kappa(t); the long step on request, with its guard | each order measured; the guard sees every failure on record |
| 9 | the machine doors on one card | the 37 runs agree with the processor within a stated bound |
| 10 | several cards, lean memory | 1024^3 for one function and for several |

Rungs 3 and 4 can be climbed side by side after 2, as can 6 and 7 after 5.

**1024^3 decides two things from the start.** One function is 69 GB, so
nothing is stored that can be computed on the fly, and `transform` and `copy`
are written for a grid cut into slabs, one slab being the ordinary case.

## 7. Not in the kernel

Second quantisation; a joint function of several electrons in 3D; exchange at
finite range (its place is a second body of `field`, later); curved
coordinates; graphics; judgement about physics.

**Agreed for later, after rung 7: fields that remember.** In A3 a field of the
densities follows them at once. At a finite speed it answers to their past: every
earlier density s = sum_b G_ab rho_b, delayed by its distance. For one k that is

    phi_k(t) = w integral_0^t sin(w (t - t')) s_k(t') dt',    w = c k   (Yukawa: c sqrt(k^2 + mu^2)).

The past need not be stored. sin(w (t - t')) = sin(w t) cos(w t') - cos(w t) sin(w t')
parts the past from the present, and all of the past is two sums:

    phi_k(t) = w [ sin(w t) C - cos(w t) D ],    C = integral cos(w t') s_k dt',    D = integral sin(w t') s_k dt'.

This is an identity, and the same thing as the wave equation
d^2 phi_k / dt^2 + w^2 phi_k = w^2 s_k begun from rest; a slow source gives A3
back. *(checked for one swinging cloud: 4000 kicks of the past against two
numbers, 2e-14)* Two arrays per field, phi and its rate, hold everything the past
still does. They are the memory of the densities and not a new substance. What
they leave out is a wave that no density of the run has made: it is an initial
value of the two arrays, zero unless given. The step keeps its form. The free factor turns
(phi, rate) by the angle w dt, as it turns psi; the local one kicks the rate by
the density of its moment. For V and S both stay exact. A field of the current
changes the current while it acts and needs one more idea; and a wave that leaves
the periodic box comes back on the other side, so it needs an absorber as psi
does. A1 then reads: the state is psi_n and the memory of their fields.
