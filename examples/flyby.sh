#!/bin/sh
# An electron flying past a narrow deep potential: is it scattered to the left
# and to the right equally for spin up and spin down?
# (toy units hbar = m = 1, two dimensions, motion along x, spin along z)
#
# The run is configs/flyby.cfg: a packet of positive energy with wavevector 3
# hits a round Gaussian well V0 exp(-r^2 / 2 w^2) at the origin head-on. A
# detector slab on the left, 5 <= y < 15, counts the probability scattered
# there by the end of the run. The run with spin down is the mirror image of
# the run with spin up, so its count equals what spin up sends to the right.
# The printed numbers are
#
#   left     probability in the slab for spin up
#   right    the same for spin down ( = spin up scattered to the right)
#   diff     left - right
#   asym     (left - right) / (left + right)
#
# Nothing in the code refers to spin-orbit coupling. First block: the same
# deep narrow well for several c (ordinary spin-orbit coupling would make
# diff * c^2 constant). Second block: the same runs with no well. The slab
# counts unequally even then: a moving packet with spin sits off its axis, to
# opposite sides for the two spins, and the slab holds its tail. That offset
# is what a well has to exceed. Third block: wells of the same width and
# increasing depth at c = 10, the first of them empty.
#
# Usage: examples/flyby.sh                 (from the top of the repository)
#        SIM=path/to/dirac_sim OUT=dir examples/flyby.sh

SIM=${SIM:-./build/dirac_sim}
OUT=${OUT:-runs}
CFG=$(dirname "$0")/../configs/flyby.cfg
mkdir -p "$OUT"

# fly NAME C V0 W1 W2     (W1 W2: the spin, the first two amplitudes of the spinor)
fly() {
    "$SIM" "$CFG" --c "$2" --pot none --pot gauss height="$3" w=0.5 --spinor "$4" "$5" 0 0 \
        --series "$OUT/$1.csv" 2> "$OUT/$1.log" &
}

CSCAN="5 7.0711 10 14.142 20"
DEPTHS="-1.5 -3 -4.5 -6 -9 -18 -72"
for c in $CSCAN; do
    fly "fly_c${c}_V-36_up" "$c" -36 1 0
    fly "fly_c${c}_V-36_down" "$c" -36 0 1
    fly "fly_c${c}_V0_up" "$c" 0 1 0
    fly "fly_c${c}_V0_down" "$c" 0 0 1
done
for V0 in $DEPTHS; do
    fly "fly_c10_V${V0}_up" 10 "$V0" 1 0
    fly "fly_c10_V${V0}_down" 10 "$V0" 0 1
done
wait

report() {   # report C V0
    paste -d, "$OUT/fly_c$1_V$2_up.csv" "$OUT/fly_c$1_V$2_down.csv" | awk -F, -v c="$1" -v V0="$2" '
        NR == 1 { n = NF / 2; for (i = 1; i <= n; i++) col[$i] = i; next }
        { minus = $col["e3"] + $col["e4"]; if (minus > most) most = minus }
        END { l = $col["probe_norm"]; r = $(n + col["probe_norm"])
              printf "%-8s %-7s %12.6e %12.6e %+12.4e %+10.3e %+11.4e %9.1e\n", c, V0, l, r, l - r, (l - r) / (l + r), (l - r) * c * c, most }'
}
# P_minus: the largest weight of negative-energy solutions during the run with spin up
printf '%-8s %-7s %12s %12s %12s %10s %11s %9s\n' c V0 left right diff asym 'diff*c^2' P_minus
for c in $CSCAN; do report "$c" -36; done
echo
for c in $CSCAN; do report "$c" 0; done
echo
report 10 0
for V0 in $DEPTHS; do report 10 "$V0"; done
report 10 -36
