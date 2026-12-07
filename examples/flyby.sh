#!/bin/sh
# An electron flying past a narrow deep potential: is it scattered to the left
# and to the right equally for spin up and spin down?
# (toy units hbar = m = 1, two dimensions, motion along x, spin along z)
#
# A packet of positive energy with wavevector 3 hits a round Gaussian well
# V0 exp(-r^2 / 2 w^2) at the origin head-on. A detector slab on the left,
# 5 <= y < 15, counts the probability scattered there by the end of the run.
# The run with spin down is the mirror image of the run with spin up, so its
# count equals what spin up sends to the right. The printed numbers are
#
#   left     probability in the slab for spin up
#   right    the same for spin down ( = spin up scattered to the right)
#   diff     left - right
#   asym     (left - right) / (left + right)
#
# Nothing in the code refers to spin-orbit coupling. First block: the same
# deep narrow well for several c (ordinary spin-orbit coupling would make
# diff * c^2 constant). Second block: wells of the same width and increasing
# depth at c = 10.
#
# Usage: examples/flyby.sh
#        SIM=path/to/dirac_sim OUT=dir examples/flyby.sh

SIM=${SIM:-./build/dirac_sim}
OUT=${OUT:-runs}
W=0.5
mkdir -p "$OUT"

# fly NAME C V0 SPINZ
fly() {
    name=$1; c=$2; V0=$3; sz=$4
    set -- $(awk -v c="$c" -v V0="$V0" 'BEGIN {
        a = (V0 < 0) ? -V0 : V0; dt = 0.2 / (2 * c * c + a); T = 6
        steps = int(T / dt + 0.5); printf "%.10g %d", T / steps, steps }')
    "$SIM" --n 256 256 1 --L 32 32 1 --c "$c" --pot gauss V0="$V0" w="$W" \
        --r0 -8 0 0 --sigma 1.5 1.5 1 --k0 3 0 0 --spin 0 0 "$sz" --probe y 5 15 \
        --dt "$1" --steps "$2" --every "$2" --series "$OUT/$name.csv" 2> "$OUT/$name.log" &
}

CSCAN="5 7.0711 10 14.142 20"
DEPTHS="-4.5 -9 -18 -72"
for c in $CSCAN; do
    fly "fly_c${c}_V-36_up" "$c" -36 1
    fly "fly_c${c}_V-36_down" "$c" -36 -1
done
for V0 in $DEPTHS; do
    fly "fly_c10_V${V0}_up" 10 "$V0" 1
    fly "fly_c10_V${V0}_down" 10 "$V0" -1
done
wait

report() {   # report C V0
    paste -d, "$OUT/fly_c$1_V$2_up.csv" "$OUT/fly_c$1_V$2_down.csv" | awk -F, -v c="$1" -v V0="$2" '
        NR == 1 { n = NF / 2; for (i = 1; i <= n; i++) col[$i] = i; next }
        END { l = $col["probe_norm"]; r = $(n + col["probe_norm"])
              printf "%-8s %-7s %12.6e %12.6e %+12.4e %+10.3e %+11.4e %9.1e\n", c, V0, l, r, l - r, (l - r) / (l + r), (l - r) * c * c, $col["p_minus"] }'
}
printf '%-8s %-7s %12s %12s %12s %10s %11s %9s\n' c V0 left right diff asym 'diff*c^2' P_minus
for c in $CSCAN; do report "$c" -36; done
echo
for V0 in $DEPTHS; do report 10 "$V0"; done
report 10 -36
