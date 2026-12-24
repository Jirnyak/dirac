#!/bin/sh
# Spin of an electron guided along a helical channel (toy units hbar = m = 1).
#
# The run is configs/helix_spin.cfg: a packet is launched along the tangent of
# the channel with its spin across the motion; the script reports how fast the
# spin turns about the helix axis. Ordinary spin-orbit coupling (the Larmor
# precession in the magnetic field the moving electron sees, halved by the
# Thomas precession) gives, for a point moving at speed v along a thin helix
# of radius R and pitch p = 2 pi / q,
#
#     d(phi)/dt = v^3 kappa (R q / N) / (2 c^2),
#     kappa = R q^2 / N^2,  N = sqrt(1 + R^2 q^2),
#
# so rate * c^2 must not depend on c. A coupling of geometric origin that
# survives c -> infinity would show up as a rate that does not fall with c.
#
# Usage: examples/helix_spin.sh            (from the top of the repository;
#                                           about twenty minutes on a dozen cores)
#        SIM=path/to/dirac_sim OUT=dir examples/helix_spin.sh

SIM=${SIM:-./build/dirac_sim}
OUT=${OUT:-runs}
CFG=$(dirname "$0")/../configs/helix_spin.cfg
R=2
T=10
mkdir -p "$OUT"

# guide NAME C SHAPE PITCH W V0 W1 W2     (W1 W2: the spin, the first two amplitudes of the
# spinor: 1 1 along x, across the motion; 1 0 up and 0 1 down, along the axis)
guide() {
    name=$1; c=$2; shape=$3; pitch=$4; w=$5; V0=$6; w1=$7; w2=$8
    # unit tangent of the helix at the starting point (R, 0, 0); a tube runs along z
    set -- $(awk -v R="$R" -v p="$pitch" -v s="$shape" 'BEGIN {
        q = (s == "helix") ? 6.283185307179586 / p : 0
        N = sqrt(1 + R * R * q * q)
        printf "%.10g %.10g", R * q / N, 1 / N }')
    if [ "$shape" = helix ]; then
        pot="--pot helix height=$V0 w=$w R=$R pitch=$pitch"
    else
        pot="--pot tube height=$V0 w=$w x0=$R"
    fi
    "$SIM" "$CFG" --c "$c" --pot none $pot --k0 0 "$1" "$2" --spinor "$w1" "$w2" 0 0 --span "$T" \
        --series "$OUT/$name.csv" 2> "$OUT/$name.log" &
}

# The same channel for a range of c, with the spin across the motion and along
# the axis, up and down. The Compton length is 1 / c: for the smallest c the
# channel (w = 1.5) is only a few Compton lengths wide and deeper than m c^2.
CSCAN="1 1.5 2 3 5 10 20"
for c in $CSCAN; do
    guide "helix_c$c"        "$c" helix 16 1.5 -4 1 1
    guide "helix_c${c}_up"   "$c" helix 16 1.5 -4 1 0
    guide "helix_c${c}_down" "$c" helix 16 1.5 -4 0 1
done
#      name            c  shape  pitch  w    V0  spin
guide  left_c10        10 helix -16     1.5  -4  1 1
guide  tube_c10        10 tube   16     1.5  -4  1 1
guide  narrow_c10      10 helix  16     1.0  -6  1 1
guide  tight_c10       10 helix   8     1.5  -4  1 1
wait

# turn_z: angle by which the mean spin has turned about the helix axis
# first_z: time integral of the first-order (Pauli) rate for the same wave function
# estimate: v^3 kappa (R q / N) / 2 quoted above, for v = 1, times the duration
printf '%-12s %12s %14s %8s %12s %8s\n' run 'turn*c^2' '1st order*c^2' ratio 'estimate*c^2' 'z(T)'
for f in helix_c5:5:16 helix_c10:10:16 helix_c20:20:16 left_c10:10:-16 tube_c10:10:0 narrow_c10:10:16 tight_c10:10:8; do
    name=${f%%:*}; rest=${f#*:}; c=${rest%%:*}; pitch=${rest##*:}
    awk -F, -v name="$name" -v c="$c" -v p="$pitch" -v T="$T" -v R="$R" 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        END { turn = $col["turn_z"] * c * c; first = $col["first_z"] * c * c
              q = (p != 0) ? 6.283185307179586 / p : 0; N = sqrt(1 + R * R * q * q)
              estimate = R * q * q / (N * N) * (R * q / N) / 2 * T
              ratio = (first > 1e-9 || first < -1e-9) ? sprintf("%8.4f", turn / first) : "       -"
              printf "%-12s %+12.5f %+14.5f %s %+12.5f %8.4f\n", name, turn, first, ratio, estimate, $col["z"] }' "$OUT/$name.csv"
done

# Towards a channel as narrow as the Compton length. Two readings of the
# coupling, both of which ordinary spin-orbit coupling makes fall as 1 / c^2:
#   turn     the turn of the mean spin, spin across the motion (radians)
#   dz       spin along the axis: the path of spin up minus that of spin down
#            after the same time (needs no definition of spin)
# and P_minus, the largest weight of negative-energy solutions during the run.
echo
printf '%-6s %8s %8s %12s %12s %12s %10s\n' c 'w c' 'V0/c^2' turn 'turn*c^2' 'dz*c^2' P_minus
for c in $CSCAN; do
    paste -d, "$OUT/helix_c$c.csv" "$OUT/helix_c${c}_up.csv" "$OUT/helix_c${c}_down.csv" | awk -F, -v c="$c" '
        NR == 1 { n = NF / 3; for (i = 1; i <= n; i++) col[$i] = i; next }
        { minus = $col["e3"] + $col["e4"]; if (minus > most) most = minus }
        END { dz = $(n + col["z"]) - $(2 * n + col["z"])
              printf "%-6s %8.2f %8.2f %12.5e %12.5f %12.5f %10.1e\n", c, 1.5 * c, 4 / (c * c),
                     $col["turn_z"], $col["turn_z"] * c * c, dz * c * c, most }'
done
