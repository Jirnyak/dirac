#!/bin/sh
# The same system by the Dirac and by the Schroedinger equation: where do the
# two begin to differ? (one dimension, physical c, atomic units)
#
# First block: the ready-made runs, each made twice, with `equation = dirac`
# and `equation = schroedinger` and nothing else changed. Printed for the end
# of the run: mean position, rms width, mean velocity and the probability that
# has passed the barrier into the detector slab (runs with a potential); and
# for the whole run the largest change of the norm and of the energy.
#
#   free          a packet at rest: it spreads
#   moving        the same with momentum 1 atomic unit
#   barrier       ... meeting a smooth barrier
#   square        ... meeting a square barrier
#   fast          a packet with momentum m c
#   fast_barrier  ... meeting a barrier between the two kinetic energies
#
# Second block: a free packet (rms width 0.5) for a set of mean momenta
# hbar k0 = beta m c, with gamma = sqrt(1 + beta^2):
#
#   velocity   <v> of the Dirac run / <v> of the Schroedinger run     expected 1 / gamma
#   spreading  the same ratio of sqrt(width^2 - width(0)^2)           expected 1 / gamma^3
#   energy     the same ratio of the kinetic energies                 expected 2 / (gamma + 1)
#
# Usage: examples/compare.sh               (from the top of the repository)
#        SIM=path/to/dirac_sim OUT=dir examples/compare.sh

SIM=${SIM:-./build/dirac_sim}
OUT=${OUT:-runs}
CFG=$(dirname "$0")/../configs
mkdir -p "$OUT"

# both NAME CONFIG [options]: the two runs of one configuration
both() {
    name=$1; cfg=$2; shift 2
    "$SIM" "$CFG/$cfg.cfg" "$@" --series "$OUT/${name}_dirac.csv" 2> "$OUT/${name}_dirac.log" &
    "$SIM" "$CFG/$cfg.cfg" "$@" --equation schroedinger --series "$OUT/${name}_schroedinger.csv" \
        2> "$OUT/${name}_schroedinger.log" &
}

both free free
both moving moving
both barrier barrier --probe slab height=1 w=0.15 axis=z s0=21.5 len=37
both square square
both fast fast
both fast_barrier fast_barrier
wait

printf '%-13s %-13s %14s %14s %14s %10s %9s %9s\n' run equation position width velocity passed '|norm-1|' '|dE|'
for name in free moving barrier square fast fast_barrier; do
    paste -d, "$OUT/${name}_dirac.csv" "$OUT/${name}_schroedinger.csv" | awk -F, -v name="$name" '
        function mod(x) { return x < 0 ? -x : x }
        NR == 1 { n = NF / 2; for (i = 1; i <= n; i++) col[$i] = i; next }
        { for (e = 0; e < 2; e++) {
              o = e * n
              if (NR == 2) e0[e] = $(o + col["energy"])
              if (mod($(o + col["norm"]) - 1) > dn[e]) dn[e] = mod($(o + col["norm"]) - 1)
              if (mod($(o + col["energy"]) - e0[e]) > de[e]) de[e] = mod($(o + col["energy"]) - e0[e])
          } }
        END { z = col["z"]; w = col["wz"]; v = col["vz"]; p = col["probe_norm"]
              printf "%-13s %-13s %14.8f %14.8f %14.8f %10.6f %9.1e %9.1e\n", name, "dirac", $z, $w, $v, $p, dn[0], de[0]
              printf "%-13s %-13s %14.8f %14.8f %14.8f %10.6f %9.1e %9.1e\n", "", "schroedinger", $(n + z), $(n + w), $(n + v), $(n + p), dn[1], de[1]
              printf "%-13s %-13s %14.2e %14.2e %14.2e %10.2e\n", "", "difference", $z - $(n + z), $w - $(n + w), $v - $(n + v), $p - $(n + p) }'
done

# scan NAME BETA: the free packet with mean momentum beta m c
C=137.035999177
scan() {
    name=$1; k=$(awk -v b="$2" -v c="$C" 'BEGIN { printf "%.12g", b * c }')
    both "$name" fast --n 1 1 4096 --L 1 1 16 --r0 0 0 0 --k0 0 0 "$k" --packet gauss wz=0.5 --rows 1
}

LIST="0.01 0.03 0.1 0.2 0.3 0.5 1 2 3"
for b in $LIST; do
    scan "scan_$b" "$b"
done
wait

printf '\n%-6s %12s %10s %10s %10s %10s %10s %10s\n' beta 'energy, eV' velocity '1/gamma' spreading '1/gamma^3' energy '2/(gamma+1)'
for b in $LIST; do
    paste -d, "$OUT/scan_${b}_dirac.csv" "$OUT/scan_${b}_schroedinger.csv" | awk -F, -v b="$b" -v c="$C" '
        NR == 1 { n = NF / 2; for (i = 1; i <= n; i++) col[$i] = i; next }
        NR == 2 { wd = $col["wz"]; ws = $(n + col["wz"]) }
        END { g = sqrt(1 + b * b); v = col["vz"]; w = col["wz"]; t = col["kinetic"]
              printf "%-6s %12.4g %10.6f %10.6f %10.6f %10.6f %10.6f %10.6f\n", b, (g - 1) * c * c * 27.211386, $v / $(n + v), 1 / g,
                     sqrt(($w * $w - wd * wd) / ($(n + w) * $(n + w) - ws * ws)), 1 / (g * g * g), $t / $(n + t), 2 / (g + 1) }'
done
