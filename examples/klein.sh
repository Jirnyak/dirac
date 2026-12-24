#!/bin/sh
# Klein's step: how much of an electron enters a potential step higher than
# its energy plus m c^2, against the width of the step.
# (one dimension, physical c, atomic units)
#
# The run is configs/klein.cfg: a packet with mean momentum m c meets the step
#   V = (V0 / 2) (1 + tanh(z / w)),   V0 = 60000 = 3.2 m c^2
# (the near edge of a long slab). The detector counts the probability inside
# the step at the end of the run. For this step the transmission of a plane
# wave is known in closed form (Sauter 1932),
#
#   T(k) = sinh(pi w k) sinh(pi w k') / [ sinh(pi w (K + k - k') / 2) sinh(pi w (K - k + k') / 2) ]
#
# with K = V0 / hbar c, c hbar k' = sqrt((V0 - E)^2 - (m c^2)^2), E = sqrt((c hbar k)^2 + (m c^2)^2);
# for w -> 0 it becomes Klein's 4 k k' / (K^2 - (k - k')^2). The script averages
# T(k) over the momentum distribution of the packet and prints
#
#   w/lc       width of the step in Compton lengths hbar / m c
#   passed     probability inside the step, Dirac equation
#   exact      the closed form, averaged over the packet
#   P_minus    weight of negative-energy solutions at the end, e3 + e4
# and the same run by the Schroedinger equation, which reflects everything.
#
# Usage: examples/klein.sh                 (from the top of the repository)
#        SIM=path/to/dirac_sim OUT=dir examples/klein.sh

SIM=${SIM:-./build/dirac_sim}
OUT=${OUT:-runs}
CFG=$(dirname "$0")/../configs/klein.cfg
mkdir -p "$OUT"

# width:points  (the edge must span at least two grid points)
LIST="0.001:16384 0.002:8192 0.004:8192 0.008:8192 0.016:8192"
for f in $LIST; do
    w=${f%%:*}; n=${f##*:}
    "$SIM" "$CFG" --n 1 1 "$n" --pot none --pot slab height=60000 w="$w" axis=z s0=1.75 len=3.5 \
        --series "$OUT/klein_w$w.csv" 2> "$OUT/klein_w$w.log" &
done
"$SIM" "$CFG" --equation schroedinger --series "$OUT/klein_schroedinger.csv" 2> "$OUT/klein_schroedinger.log" &
wait

printf '%-7s %8s %10s %10s %10s %10s\n' w w/lc passed exact difference P_minus
for f in $LIST; do
    w=${f%%:*}
    awk -F, -v w="$w" '
        function sinh(x) { return (exp(x) - exp(-x)) / 2 }
        function T(k,    E, kp) {
            E = sqrt(c * c * k * k + mc2 * mc2); kp = sqrt((V0 - E) ^ 2 - mc2 * mc2) / c
            return sinh(pi * w * k) * sinh(pi * w * kp) / (sinh(pi * w * (K + k - kp) / 2) * sinh(pi * w * (K - k + kp) / 2))
        }
        BEGIN { pi = 3.14159265358979; c = 137.035999177; mc2 = c * c; V0 = 60000; K = V0 / c; k0 = c; sigma = 0.2 }
        NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        END {
            # |f(k)|^2 ~ exp(-2 sigma^2 (k - k0)^2): rms width 1 / (2 sigma)
            sk = 1 / (2 * sigma); num = 0; den = 0
            for (j = -400; j <= 400; j++) {
                k = k0 + j * sk / 50; g = exp(-0.5 * (j / 50) ^ 2)
                num += g * T(k); den += g
            }
            exact = num / den
            printf "%-7s %8.3f %10.6f %10.6f %10.1e %10.6f\n", w, w * c, $col["probe_norm"], exact, $col["probe_norm"] - exact, $col["e3"] + $col["e4"]
        }' "$OUT/klein_w$w.csv"
done
awk -F, 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
         END { printf "\nSchroedinger, w = 0.002: passed %.3g, P_minus %.3g\n", $col["probe_norm"], $col["e3"] + $col["e4"] }' \
    "$OUT/klein_schroedinger.csv"
