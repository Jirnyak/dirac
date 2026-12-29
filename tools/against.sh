#!/bin/sh
# The kernel against the core in src/: the runs of tools/suite.txt made by dirac_sim, the same problems as they stand in
# kernel/configs/suite.txt made by dirac with the same step, and every column compared by dirac_against.
#
#   sh tools/against.sh [NAME ..]     all runs, or those named
#
# Exit code: 0 every difference is within the limit that the suite names, 1 one is over it, 2 a run failed or is missing.
#
#   BUILD=dir   where the programs are (default: build)      OUT=dir   where the runs go (default: runs/against)
#   JOBS=n      runs made at once (default: the number of processors)

ROOT=$(cd "$(dirname "$0")/.." && pwd)
BUILD=${BUILD:-$ROOT/build}
OUT=${OUT:-$ROOT/runs/against}
JOBS=${JOBS:-$(getconf _NPROCESSORS_ONLN 2> /dev/null || echo 4)}
CONFIGS=$ROOT/kernel/configs
mkdir -p "$OUT/laws" || exit 2
rm -f "$OUT"/*.verdict

# what the runs share, and the formulas of src/laws as numbers
printf 'c = 10\nn = 1 1 64\nL = 1 1 40\npacket = gauss w=2.1213203435596424 k=1\ncolumn = 1 0 0 0\npsi = energy packet column\n' > "$OUT/line.cfg"
law() {  # NAME END NUMBERS FORMULA in t
    awk "BEGIN { pi = atan2(0, -1); for (i = 0; i < $3; ++i) { t = $2 * i / ($3 - 1); printf \"%.17g %.17g\\n\", t, $4 } }" > "$OUT/laws/$1"
}
law ramp 0.2 2001 "1 + (t < 0.1 ? 0.5 * sin(0.5 * pi * t / 0.1) ^ 2 : 0.5)"
law pulse 0.2 4001 "50 * exp(-0.5 * ((t - 0.05) / 0.02) ^ 2)"
law short_pulse 0.2 8001 "500 * exp(-0.5 * ((t - 0.05) / 0.005) ^ 2)"
law breath 0.2 4001 "1 + 0.1 * cos(30 * t)"
law swing 0.5 4001 "3 - 2 * t + 0.5 * cos(8 * t)"

one() {  # NAME: its verdict into $OUT/NAME.verdict
    name=$1
    verdict="$OUT/$name.verdict"
    old=$(grep "^$name|" "$ROOT/tools/suite.txt")
    new=$(grep "^$name |" "$CONFIGS/suite.txt")
    [ -n "$old" ] && [ -n "$new" ] || { echo "2 $name is not in both suites" > "$verdict"; return; }
    cfg=$(printf '%s' "$old" | cut -d'|' -f2)
    opts=$(printf '%s' "$old" | cut -d'|' -f3 | sed "s|SNAP|$OUT/$name.snap|")
    [ "$cfg" = - ] && cfg= || cfg=$ROOT/configs/$cfg.cfg
    # shellcheck disable=SC2086
    "$BUILD/dirac_sim" $cfg $opts > "$OUT/$name.old" 2> "$OUT/$name.old.log" || { echo "2 dirac_sim failed" > "$verdict"; return; }
    dt=$(awk '/^# span = /{ span = $4 } /^# dt [0-9]/{ printf "%.17g", span / $4 }' "$OUT/$name.old.log")
    printf '%s; dt=%s\n' "$(printf '%s' "$new" | cut -d'|' -f2)" "$dt" | tr ';' '\n' \
        | sed -e 's/^ *//; s/ *$//' -e "s|LAWS|$OUT/laws|; s|DT|$dt|; s|^LINE\$|$OUT/line.cfg|;" -e "/=/!s|^\([a-z]\)|$CONFIGS/\1|" > "$OUT/$name.args"
    set --
    while IFS= read -r a; do set -- "$@" "$a"; done < "$OUT/$name.args"
    "$BUILD/dirac" "$@" "series=$OUT/$name.new" 2> "$OUT/$name.new.log" || { echo "2 $(tail -1 "$OUT/$name.new.log")" > "$verdict"; return; }
    limit=$(printf '%s' "$new" | cut -d'|' -f3)
    said=$("$BUILD/dirac_against" "$OUT/$name.old" "$OUT/$name.new" "$limit" 2>&1)
    code=$?
    echo "$code $said   ($(printf '%s' "$new" | cut -d'|' -f4 | sed 's/^ *//'), limit$limit)" > "$verdict"
}

names=${*:-$(grep -v '^#' "$ROOT/tools/suite.txt" | cut -d'|' -f1)}
n=0
for name in $names; do
    one "$name" &
    n=$((n + 1))
    [ $((n % JOBS)) -eq 0 ] && wait
done
wait
worst=0
for name in $names; do
    read -r code said < "$OUT/$name.verdict" || code=2
    [ "$code" -gt "$worst" ] && worst=$code
    printf '%-5s %-34s %s\n' "$([ "$code" -eq 0 ] && echo ok || echo FAIL)" "$name" "$said"
done
exit "$worst"
