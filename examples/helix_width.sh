#!/bin/sh
# Does squeezing a helical channel strengthen the spin-orbit coupling?
# (toy units hbar = m = 1)
#
# The same helix (radius 2, pitch 16) is made narrower, w = 1.5 ... 0.5, with
# the depth scaled as V0 = -9 / w^2 so that the electron stays bound. The
# packet is a cigar along the channel whose width across matches the channel's
# ground state, sigma = w / sqrt(6); its spin is across the motion. The run
# stops after a quarter turn, where the direction of <Sigma> is free of the
# kinematic mixing that a large transverse momentum spread otherwise adds.
#
# Ordinary spin-orbit coupling predicts an angle that does not depend on w and
# falls as 1/c^2. The last block repeats one width for three values of c.
#
# Usage: examples/helix_width.sh           (about half an hour on one machine)
#        SIM=path/to/dirac_sim OUT=dir examples/helix_width.sh

SIM=${SIM:-./build/dirac_sim}
OUT=${OUT:-runs}
R=2; PITCH=16; T=5.1
mkdir -p "$OUT"

# squeeze NAME C SHAPE W
squeeze() {
    name=$1; c=$2; shape=$3; w=$4
    set -- $(awk -v R="$R" -v p="$PITCH" -v s="$shape" -v c="$c" -v w="$w" -v T="$T" 'BEGIN {
        q = (s == "helix") ? 6.283185307179586 / p : 0
        N = sqrt(1 + R * R * q * q)
        dt = 0.4 / (2 * c * c)                  # 2 m c^2 dt / hbar = 0.4
        steps = int(T / dt + 0.5)
        printf "%.10g %.10g %.10g %d %d %.10g %.10g", R * q / N, 1 / N, dt, steps, steps / 50, -9 / (w * w), w / sqrt(6) }')
    ty=$1; tz=$2; dt=$3; steps=$4; every=$5; V0=$6; sig=$7
    if [ "$shape" = helix ]; then
        pot="--pot helix V0=$V0 w=$w R=$R pitch=$PITCH"
    else
        pot="--pot tube V0=$V0 w=$w x0=$R"
    fi
    "$SIM" --n 64 64 128 --L 16 16 32 --c "$c" $pot \
        --r0 "$R" 0 0 --cigar 0 "$ty" "$tz" --sigma 1.5 "$sig" 0 --k0 0 "$ty" "$tz" --spin 1 0 0 \
        --dt "$dt" --steps "$steps" --every "$every" --series "$OUT/$name.csv" 2> "$OUT/$name.log" &
}

#        name        c        shape  w
squeeze  w150_c10    10       helix  1.5
squeeze  w100_c10    10       helix  1.0
squeeze  w075_c10    10       helix  0.75
squeeze  w050_c10    10       helix  0.5
squeeze  tube075_c10 10       tube   0.75
squeeze  w075_c07    7.0711   helix  0.75
squeeze  w075_c14    14.1421  helix  0.75
wait

# columns of the series: t=2 x=5 y=6 z=7 sx=14 sy=15 sz=16 p_minus=18
printf '%-12s %8s %11s %11s %8s %8s %9s %10s\n' run c 'phi(T)' 'phi*c^2' 'z(T)' radius 'sz(T)' P_minus
for f in w150_c10:10 w100_c10:10 w075_c10:10 w050_c10:10 tube075_c10:10 w075_c07:7.0711 w075_c14:14.1421; do
    name=${f%%:*}; c=${f##*:}
    awk -F, -v name="$name" -v c="$c" 'END {
        phi = atan2($15, $14)
        printf "%-12s %8.4f %+11.3e %+11.4f %8.4f %8.4f %+9.5f %10.2e\n", name, c, phi, phi * c * c, $7, sqrt($5 * $5 + $6 * $6), $16, $18 }' "$OUT/$name.csv"
done
