#!/bin/sh
# A problem with a program that claims a level, run by dirac and judged by dirac_check, which shares nothing with it.
#
#   sh tools/claims.sh DIRAC CHECK CONFIGS NAME ..
#
# Most of the claims are poor on purpose: a program is stopped early, |H psi - E psi| is of the size of the energies, and the two
# have to find the same number for it. Exit code: 0 they agree in all that are named, 1 they do not, 2 a run failed.

DIRAC=$1 CHECK=$2 F=$3
shift 3
end=0
run() {  # lines of the problem
    "$DIRAC" "$@" span=0 "claims = $name.claim" series=/dev/null 2> "$name.claim.log" || { tail -1 "$name.claim.log"; end=2; return; }
    "$CHECK" "$name.claim" || end=1
}
early="program still = filter tau=0.05 passes=1 dt=0.005"
for name; do
    set -- n=256 packet.x=0 packet.k=0 "hill.height = -0.6" "program bound = level guess=-0.4"
    case $name in
    level) run "$F/barrier.cfg" "$@" "program next = level guess=-0.1 rounds=1 turns=50" ;;
    schroedinger) run "$F/barrier.cfg" "$F/schroedinger.cfg" "$@" ;;
    numbers)  # fields that a file gives, one of them on two rows
        "$DIRAC" "$F/barrier.cfg" n=256 packet.x=0 span=0 maps=claim.maps series=/dev/null 2> /dev/null || end=2
        run "$F/barrier.cfg" "$@" "hill.height = none" "hill = @claim.maps column=hill,density on=V:-1,B1:0.3" ;;
    plane) run "$F/free.cfg" "psi = energy packet column" "packet = gauss k=0.5497787143782138" "$early" ;;  # a level but for rounding: seven waves in the box
    ring) run "$F/ring_current.cfg" n=32 c=5 L=16 packet.w=0.5773502691896258 "well = gauss height=-9 w=1" "$early" ;;
    pair) run "$F/pair_on_a_line.cfg" n=32 "program still = filter tau=5 passes=1 dt=0.5" ;;
    space)  # in space, off the centre, with a vector potential, matrices that do not commute, adjoints, functions of k on other rows
        run "$F/well.cfg" axes=3 n=16 L=16 c=5 "well = gauss height=-0.1 w=1.5 x=1.3,-0.7,0.4" "packet = gauss w=2.1213203435596424 k=2,0 x=0,1,0" \
            "a = gauss height=0.4 w=2 x=-1,0.5,7 on=A1:0.3,A2,A3:0.7,B2:0.2" "tilt = gauss height=0.1 w=1 on=V,E3:0.5" \
            "bent = gauss height=1 w=2 on=V,B1:0.4i" "turn = linear(k) a=0.2,0.1,-0.4 x=0.3,0,0.5 on=B0" \
            "H = kinetic + well + a + tilt + 0.3 bent B3 bent' + turn + 0.2 energy B1 energy'" "$early" ;;
    *) echo "claims.sh: there is no $name"; end=2 ;;
    esac
done
exit $end
