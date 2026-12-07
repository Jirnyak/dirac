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

# columns of the series: t=2 x=5 y=6 z=7, mean spin mx=19 my=20 mz=21, Pauli rate about z oz=27
# rate:       slope of the angle by which the mean spin has turned about z (least squares)
# Pauli rate: time average of the first-order prediction for the same wave function
printf '%-15s %11s %12s %12s %8s %12s %8s %9s\n' run 'phi(T)' 'rate*c^2' 'Pauli*c^2' ratio 'Thomas*c^2' 'z(T)' 'mz(T)'
for f in helix_c05:5:16 helix_c10:10:16 helix_c20:20:16 left_c10:10:-16 tube_c10:10:0 narrow_c10:10:16 tight_c10:10:8 helix_c10_up:10:16 helix_c10_down:10:16; do
    name=${f%%:*}; rest=${f#*:}; c=${rest%%:*}; pitch=${rest##*:}
    awk -F, -v name="$name" -v c="$c" -v p="$pitch" 'NR > 1 {
        t = $2; phi = atan2($20, $19)
        n++; st += t; sp += phi; stt += t * t; stp += t * phi; so += $27
        last = phi; z = $7; mz = $21 }
        END { rate = (n * stp - st * sp) / (n * stt - st * st); pauli = so / n
              q = (p != 0) ? 6.283185307179586 / p : 0; R = 2; N = sqrt(1 + R * R * q * q)
              thomas = R * q * q / (N * N) * (R * q / N) / 2          # v = 1
              printf "%-15s %+11.3e %+12.4e %+12.4e %8.3f %+12.4e %8.4f %+9.5f\n", name, last, rate * c * c, pauli * c * c, (pauli != 0 ? rate / pauli : 0), thomas, z, mz }' "$OUT/$name.csv"
done
