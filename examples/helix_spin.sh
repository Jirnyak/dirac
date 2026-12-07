#!/bin/sh
# Spin of an electron guided along a helical channel (toy units hbar = m = 1).
#
# A packet is launched along the tangent of the channel with its spin across
# the motion; the script reports how fast the spin turns about the helix axis.
# Ordinary spin-orbit coupling (Thomas precession of a particle forced round a
# curve) gives, for speed v on a helix of radius R and pitch p = 2 pi / q,
#
#     d(phi)/dt = v^3 kappa (R q / N) / (2 c^2),
#     kappa = R q^2 / N^2,  N = sqrt(1 + R^2 q^2),
#
# so rate * c^2 must not depend on c. A coupling of geometric origin that
# survives c -> infinity would show up as a rate that does not fall with c.
#
# Usage: examples/helix_spin.sh            (about ten minutes on one machine)
#        SIM=path/to/dirac_sim OUT=dir examples/helix_spin.sh

SIM=${SIM:-./build/dirac_sim}
OUT=${OUT:-runs}
T=10
mkdir -p "$OUT"

# guide NAME C SHAPE R PITCH W V0 SX SY SZ
guide() {
    name=$1; c=$2; shape=$3; R=$4; pitch=$5; w=$6; V0=$7
    # unit tangent of the helix at the starting point (R, 0, 0); a tube runs along z
    set -- $(awk -v R="$R" -v p="$pitch" -v s="$shape" -v c="$c" -v T="$T" 'BEGIN {
        q = (s == "helix") ? 6.283185307179586 / p : 0
        N = sqrt(1 + R * R * q * q)
        dt = 0.4 / (2 * c * c)                  # 2 m c^2 dt / hbar = 0.4
        steps = int(T / dt + 0.5)
        printf "%.10g %.10g %.10g %d %d", R * q / N, 1 / N, dt, steps, steps / 50 }') "$8" "$9" "${10}"
    ky=$1; kz=$2; dt=$3; steps=$4; every=$5; sx=$6; sy=$7; sz=$8
    if [ "$shape" = helix ]; then
        pot="--pot helix V0=$V0 w=$w R=$R pitch=$pitch"
    else
        pot="--pot tube V0=$V0 w=$w x0=$R"
    fi
    "$SIM" --n 32 32 64 --L 16 16 32 --c "$c" $pot \
        --r0 "$R" 0 0 --sigma 0.6 1 1 --k0 0 "$ky" "$kz" --spin "$sx" "$sy" "$sz" \
        --dt "$dt" --steps "$steps" --every "$every" --series "$OUT/$name.csv" 2> "$OUT/$name.log" &
}

#      name            c  shape  R  pitch  w    V0  spin
guide  helix_c05        5 helix  2  16     1.5  -4  1 0 0
guide  helix_c10       10 helix  2  16     1.5  -4  1 0 0
guide  helix_c20       20 helix  2  16     1.5  -4  1 0 0
guide  left_c10        10 helix  2 -16     1.5  -4  1 0 0
guide  tube_c10        10 tube   2  16     1.5  -4  1 0 0
guide  narrow_c10      10 helix  2  16     1.0  -6  1 0 0
guide  tight_c10       10 helix  2   8     1.5  -4  1 0 0
guide  helix_c10_up    10 helix  2  16     1.5  -4  0 0 1
guide  helix_c10_down  10 helix  2  16     1.5  -4  0 0 -1
wait

# turn_z: angle by which the mean spin has turned about the helix axis
# first_z: time integral of the first-order (Pauli) rate for the same wave function
# Thomas: the estimate v^3 kappa (R q / N) / 2 quoted above, for v = 1, times the duration
printf '%-12s %12s %14s %8s %12s %8s\n' run 'turn*c^2' '1st order*c^2' ratio 'Thomas*c^2' 'z(T)'
for f in helix_c05:5:16 helix_c10:10:16 helix_c20:20:16 left_c10:10:-16 tube_c10:10:0 narrow_c10:10:16 tight_c10:10:8; do
    name=${f%%:*}; rest=${f#*:}; c=${rest%%:*}; pitch=${rest##*:}
    awk -F, -v name="$name" -v c="$c" -v p="$pitch" -v T="$T" 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        END { turn = $col["turn_z"] * c * c; first = $col["first_z"] * c * c
              q = (p != 0) ? 6.283185307179586 / p : 0; R = 2; N = sqrt(1 + R * R * q * q)
              thomas = R * q * q / (N * N) * (R * q / N) / 2 * T
              ratio = (first > 1e-9 || first < -1e-9) ? sprintf("%8.4f", turn / first) : "       -"
              printf "%-12s %+12.5f %+14.5f %s %+12.5f %8.4f\n", name, turn, first, ratio, thomas, $col["z"] }' "$OUT/$name.csv"
done

# spin along the axis: the same coupling makes one spin travel faster than the other
paste -d, "$OUT/helix_c10_up.csv" "$OUT/helix_c10_down.csv" | awk -F, '
    NR == 1 { n = NF / 2; for (i = 1; i <= n; i++) col[$i] = i; next }
    END { printf "spin along the axis, c = 10: path of spin up %.5f, of spin down %.5f, difference %+.4e\n",
                 $col["z"], $(n + col["z"]), $col["z"] - $(n + col["z"]) }'
