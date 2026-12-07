#!/bin/sh
# Spin-orbit coupling of a ring current in a deep narrow well: Dirac against Pauli.
# (toy units hbar = m = 1, two dimensions, axis z)
#
# An electron is put on the p-like state of a round Gaussian well - a ring
# current with orbital momentum +1 about z - with its spin in the plane. The
# spin then turns about z at a rate equal to the spin-orbit splitting of that
# level. The script compares the rate found with the rate first-order (Pauli)
# theory gives for the same wave function, <grad V x p> / 2 m^2 c^2.
#
# The well is V0 exp(-r^2 / 2 w^2) with V0 = -9 / w^2. Making c smaller at
# fixed well is the same as making the well narrower and deeper at fixed c:
# only w c matters. The last run checks that statement directly.
#
#   ratio = 1   the well only makes spin-orbit coupling larger the ordinary way
#               (the Pauli rate itself grows as 1/w^4)
#   ratio > 1   the full equation gives more than first order: enhancement
#
# Usage: examples/ring_current.sh          (a few minutes)
#        SIM=path/to/dirac_sim OUT=dir examples/ring_current.sh

SIM=${SIM:-./build/dirac_sim}
OUT=${OUT:-runs}
mkdir -p "$OUT"

# ring NAME C W   (box 16 w, 128 x 128 points, time 4 w^2)
ring() {
    name=$1; c=$2; w=$3
    set -- $(awk -v c="$c" -v w="$w" 'BEGIN {
        V0 = -9 / (w * w); T = 4 * w * w
        dt = 0.4 / (2 * c * c + 9 / (w * w))
        steps = int(T / dt + 0.5); every = int(steps / 200); if (every < 1) every = 1
        printf "%.10g %.10g %.10g %d %d %.10g", V0, w / sqrt(6), 16 * w, steps, every, T / steps }')
    V0=$1; sig=$2; L=$3; steps=$4; every=$5; dt=$6
    "$SIM" --n 128 128 1 --L "$L" "$L" 1 --c "$c" --pot gauss V0="$V0" w="$w" \
        --sigma "$sig" "$sig" 1 --vortex 1 --spin 1 0 0 \
        --dt "$dt" --steps "$steps" --every "$every" --series "$OUT/$name.csv" 2> "$OUT/$name.log" &
}

for c in 40 28.284 20 14.142 10 7.0711 5 4 3.5 3; do
    ring "ring_c$c" "$c" 1
done
ring ring_narrow 10 0.5      # same as c = 5, w = 1 with all rates four times larger
wait

# columns of the series: t=2, mean spin mx=19 my=20, Pauli rate oz=27, soc_factor=28
# turn:       angle by which the mean spin has turned about z
# Pauli turn: time integral of the Pauli rate
# factor:     time average of < 2 m^2 c^4 / E(E + m c^2) >, what the ratio should be if the
#             only departure from first order is the relativistic spin-orbit coefficient
printf '%-14s %8s %13s %13s %8s %8s\n' run 'w c' turn 'Pauli turn' ratio factor
for f in ring_c40:40:1 ring_c28.284:28.284:1 ring_c20:20:1 ring_c14.142:14.142:1 ring_c10:10:1 \
         ring_c7.0711:7.0711:1 ring_c5:5:1 ring_c4:4:1 ring_c3.5:3.5:1 ring_c3:3:1 ring_narrow:10:0.5; do
    name=${f%%:*}; rest=${f#*:}; c=${rest%%:*}; w=${rest##*:}
    awk -F, -v name="$name" -v c="$c" -v w="$w" 'NR == 2 { px = $19; py = $20; t0 = $2; o0 = $27 }
        NR > 2 { phi += atan2(px * $20 - py * $19, px * $19 + py * $20); px = $19; py = $20
                 pauli += 0.5 * (o0 + $27) * ($2 - t0); t0 = $2; o0 = $27 }
        NR > 1 { n++; kf += $28 }
        END { printf "%-14s %8.3f %13.6e %13.6e %8.4f %8.4f\n", name, w * c, phi, pauli, phi / pauli, kf / n }' "$OUT/$name.csv"
done
