#!/bin/sh
# Does squeezing a helical channel strengthen the spin-orbit coupling?
# (toy units hbar = m = 1)
#
# The run is configs/helix_width.cfg. The same helix (radius 2, pitch 16) is
# made narrower, w = 1.5 ... 0.5, with the depth scaled as V0 = -9 / w^2 so
# that the electron stays bound. The packet is a cigar along the channel whose
# width across matches the channel's ground state, sigma = w / sqrt(6); its
# spin is across the motion. The angle phi is that of the mean spin (columns
# mx, my). The angle of the plain <Sigma> is printed next to it: in a narrow
# channel the large transverse momenta move the direction of <Sigma> without
# any rotation of the spin itself.
#
# Ordinary spin-orbit coupling predicts an angle that does not depend on w and
# falls as 1/c^2. The last block repeats one width for three values of c.
#
# Usage: examples/helix_width.sh           (from the top of the repository;
#                                           about half an hour on one machine)
#        SIM=path/to/dirac_sim OUT=dir examples/helix_width.sh

SIM=${SIM:-./build/dirac_sim}
OUT=${OUT:-runs}
CFG=$(dirname "$0")/../configs/helix_width.cfg
R=2; PITCH=16
mkdir -p "$OUT"

# squeeze NAME C SHAPE W
squeeze() {
    name=$1; c=$2; shape=$3; w=$4
    # unit tangent of the channel at the starting point, depth and packet width for this w
    set -- $(awk -v R="$R" -v p="$PITCH" -v s="$shape" -v w="$w" 'BEGIN {
        q = (s == "helix") ? 6.283185307179586 / p : 0
        N = sqrt(1 + R * R * q * q)
        printf "%.10g %.10g %.10g %.10g", R * q / N, 1 / N, -9 / (w * w), w / sqrt(6) }')
    ty=$1; tz=$2; V0=$3; sig=$4
    if [ "$shape" = helix ]; then
        pot="--pot helix V0=$V0 w=$w R=$R pitch=$PITCH"
    else
        pot="--pot tube V0=$V0 w=$w x0=$R"
    fi
    "$SIM" "$CFG" --c "$c" --pot none $pot --k0 0 "$ty" "$tz" \
        --packet cigar ax=0 ay="$ty" az="$tz" along=1.5 across="$sig" \
        --series "$OUT/$name.csv" 2> "$OUT/$name.log" &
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

# turn_z: angle by which the mean spin has turned about the helix axis
# first_z: time integral of the first-order (Pauli) rate for the same wave function
printf '%-12s %8s %12s %14s %8s %8s\n' run c 'turn*c^2' '1st order*c^2' ratio 'z(T)'
for f in w150_c10:10 w100_c10:10 w075_c10:10 w050_c10:10 tube075_c10:10 w075_c07:7.0711 w075_c14:14.1421; do
    name=${f%%:*}; c=${f##*:}
    awk -F, -v name="$name" -v c="$c" 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        END { turn = $col["turn_z"]; first = $col["first_z"]
              printf "%-12s %8.4f %+12.5f %+14.5f %8.4f %8.4f\n", name, c, turn * c * c, first * c * c,
                     (first != 0 ? turn / first : 0), $col["z"] }' "$OUT/$name.csv"
done
