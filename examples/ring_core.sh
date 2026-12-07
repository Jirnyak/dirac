#!/bin/sh
# Ring current in a potential whose core keeps getting steeper: does the full
# equation give more spin-orbit coupling than its c -> infinity limit?
# (toy units hbar = m = 1, two dimensions, axis z)
#
# Soft-core Coulomb potential -Z / sqrt(r^2 + a^2), Z = 2, for three core sizes
# a. The same p-like packet (ring current, spin in the plane) is released for
# several values of c and the turn of its mean spin after time T (1.2 unless set) is printed,
# multiplied by c^2. The packet is not a stationary state, so the numbers hold
# for that time; across c they are directly comparable, because the
# non-relativistic motion is identical in all runs.
#
#   turn * c^2 falls with Z/c    relativity weakens the coupling (smooth core)
#   turn * c^2 rises with Z/c    it strengthens it (sharp core)
#
# Usage: examples/ring_core.sh             (a few minutes)
#        SIM=path/to/dirac_sim OUT=dir T=2.4 examples/ring_core.sh

SIM=${SIM:-./build/dirac_sim}
OUT=${OUT:-runs}
T=${T:-1.2}
mkdir -p "$OUT"

# core A C N L      (N x N points in a box L x L)
core() {
    a=$1; c=$2; n=$3; L=$4
    set -- $(awk -v c="$c" -v a="$a" -v T="$T" 'BEGIN {
        dt = 0.4 / (2 * c * c + 2 / a)
        steps = int(T / dt + 0.5); every = int(steps / 120); if (every < 1) every = 1
        printf "%.10g %d %d", T / steps, steps, every }')
    "$SIM" --n "$n" "$n" 1 --L "$L" "$L" 1 --c "$c" --pot coulomb Z=2 a="$a" \
        --sigma 0.6 0.6 1 --vortex 1 --spin 1 0 0 \
        --dt "$1" --steps "$2" --every "$3" --series "$OUT/core_a${a}_c$c.csv" 2> "$OUT/core_a${a}_c$c.log" &
}

for c in 20 10 7.0711 5 4 3; do core 0.2 "$c" 256 16; done
for c in 20 7.0711 5 4; do core 0.1 "$c" 512 12; done
for c in 20 7.0711 5; do core 0.05 "$c" 512 12; done
wait

# columns of the series: t=2, mean spin mx=19 my=20, first-order (Pauli) rate oz=27
printf '%-6s %8s %7s %11s %13s %8s\n' core c 'Z/c' 'turn*c^2' '1st order*c^2' ratio
for f in 0.2:20 0.2:10 0.2:7.0711 0.2:5 0.2:4 0.2:3 0.1:20 0.1:7.0711 0.1:5 0.1:4 0.05:20 0.05:7.0711 0.05:5; do
    a=${f%%:*}; c=${f##*:}
    awk -F, -v a="$a" -v c="$c" 'NR == 2 { px = $19; py = $20; t0 = $2; o0 = $27 }
        NR > 2 { phi += atan2(px * $20 - py * $19, px * $19 + py * $20); px = $19; py = $20
                 first += 0.5 * (o0 + $27) * ($2 - t0); t0 = $2; o0 = $27 }
        END { printf "%-6s %8s %7.3f %11.5f %13.5f %8.4f\n", a, c, 2 / c, phi * c * c, first * c * c, phi / first }' "$OUT/core_a${a}_c$c.csv"
done
