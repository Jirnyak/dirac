#!/bin/sh
# Spin-orbit splitting of a ring current in a deep narrow well: Dirac against
# first order. (toy units hbar = m = 1, two dimensions, axis z)
#
# The run is configs/ring_current.cfg: an electron on the p-like level of a
# round Gaussian well - a ring current with orbital momentum +1 about z. Its
# energy depends on whether the spin is along or against that current: that
# difference is the spin-orbit splitting. For each c the script prepares the
# two stationary states (the energy filter), reads their energies, and compares
# the splitting with what first-order (Pauli) theory gives for the same
# states, hbar <grad V x p> / 2 m^2 c^2.
#
# The well is V0 exp(-r^2 / 2 w^2) with V0 = -9 / w^2. Making c smaller at
# fixed well is the same as making the well narrower and deeper at fixed c:
# only w c matters. The last line checks that statement directly.
#
#   ratio = 1   the well only makes spin-orbit coupling larger the ordinary way
#               (the first-order splitting itself grows as 1/w^4)
#   ratio < 1   the full equation gives less than first order
#   factor      mean of 2 m^2 c^4 / E(E + m c^2) over the momenta of the state
#
# Usage: examples/ring_current.sh          (from the top of the repository)
#        SIM=path/to/dirac_sim OUT=dir examples/ring_current.sh

SIM=${SIM:-./build/dirac_sim}
OUT=${OUT:-runs}
CFG=$(dirname "$0")/../configs/ring_current.cfg
mkdir -p "$OUT"

# ring NAME C W W1 W2      (W1 W2: the spin, the first two amplitudes of the spinor)
# Everything scales with the width w: depth -9 / w^2, packet w / sqrt(6),
# box 16 w, filter window 1.5 w^2. Only the stationary state is wanted (span 0).
ring() {
    name=$1; c=$2; w=$3; w1=$4; w2=$5
    set -- $(awk -v w="$w" 'BEGIN { printf "%.10g %.10g %.10g %.10g", -9 / (w * w), w / sqrt(6), 16 * w, 1.5 * w * w }')
    "$SIM" "$CFG" --L "$3" "$3" 1 --c "$c" --pot none --pot gauss height="$1" w="$w" \
        --packet ring w="$2" M=1 --spinor "$w1" "$w2" 0 0 --filter-tau "$4" --span 0 \
        --series "$OUT/$name.csv" 2> "$OUT/$name.log" &
}

LIST="40:1 28.284:1 20:1 14.142:1 10:1 7.0711:1 5:1 4:1 3.5:1 3:1 10:0.5"
for f in $LIST; do
    c=${f%%:*}; w=${f##*:}
    ring "ring_w${w}_c${c}_up" "$c" "$w" 1 0
    ring "ring_w${w}_c${c}_down" "$c" "$w" 0 1
done
wait

printf '%-6s %-8s %8s %14s %14s %8s %8s\n' w c 'w c' splitting 'first order' ratio factor
for f in $LIST; do
    c=${f%%:*}; w=${f##*:}
    paste -d, "$OUT/ring_w${w}_c${c}_up.csv" "$OUT/ring_w${w}_c${c}_down.csv" | awk -F, -v c="$c" -v w="$w" '
        NR == 1 { n = NF / 2; for (i = 1; i <= n; i++) col[$i] = i; next }
        END { e_up = $col["energy"]; e_dn = $(n + col["energy"])
              first = 0.5 * ($col["rate_z"] + $(n + col["rate_z"]))
              factor = 0.5 * ($col["soc_factor"] + $(n + col["soc_factor"]))
              printf "%-6s %-8s %8.3f %14.7e %14.7e %8.4f %8.4f\n", w, c, w * c, e_up - e_dn, first, (e_up - e_dn) / first, factor }'
done
