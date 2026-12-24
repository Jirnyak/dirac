#!/bin/sh
# The world is the same: the runs of tools/suite.txt made twice and compared,
# every number of every row, column by column by name.
#
#   sh tools/same.sh            the last commit against the working tree
#   sh tools/same.sh REV        the commit REV against the working tree
#   sh tools/same.sh DIR        another tree, built in DIR/build, against this one
#   sh tools/same.sh units      every run against itself in other units
#
# The first two are for a change that is meant to leave the runs as they are,
# or to move them by an amount that can be named. Printed is every run that
# differs: the columns that differ in it, in how many values and by how much at
# most. No number is written down to be compared with later: the other commit
# is built anew in OUT and run with its own suite and its own configs, so that
# a change of the names of parameters does not show as a difference.
#
# `units` needs no other commit. The equations do not change when hbar, m and
# every energy (the height of a term of the local term, which is its first
# parameter; the amplitude of a law on that height, which is the first
# parameter of the law; filter_at) are multiplied by one number: lengths,
# times, c and the wave function stay as they are, energies and angular momenta
# are multiplied by it. The number is 2, by which floating-point arithmetic
# multiplies without rounding, so the two runs agree to the last digit: every
# column the same, and energy, kinetic, potential, lx, ly, lz doubled. A place
# where hbar or m is missing, or stands in the wrong power, shows as a factor
# of two in some column.
#
# Exit code: 0 the same, 1 a difference, 2 a run or a build failed.
#
#   BUILD=dir   the build of the working tree (default: build)
#   OUT=dir     where the runs go (default: runs/same)
#   JOBS=n      runs made at once (default: the number of processors)

ROOT=$(cd "$(dirname "$0")/.." && pwd)
BUILD=${BUILD:-$ROOT/build}
OUT=${OUT:-$ROOT/runs/same}
JOBS=${JOBS:-$(getconf _NPROCESSORS_ONLN 2> /dev/null || echo 4)}
MODE=${1:-HEAD}

trouble() {
    echo "same.sh: $*" >&2
    exit 2
}

# cases SUITE: the lines of a suite that are runs
cases() {
    grep -v '^#' "$1" | grep '|'
}

# make_runs SIM CONFIGS SUITE DIR: every run of the suite by the program SIM
make_runs() {
    sim=$1; configs=$2; suite=$3; dir=$4
    rm -rf "$dir"
    mkdir -p "$dir"
    cases "$suite" | {
        n=0
        while IFS='|' read -r name cfg args; do
            file=""
            [ "$cfg" != "-" ] && file="$configs/$cfg.cfg"
            opts=$(printf '%s' "$args" | sed "s|SNAP|$dir/$name.snap|")
            # shellcheck disable=SC2086
            ( "$sim" $file $opts > "$dir/$name.csv" 2> "$dir/$name.log" || echo "$name" >> "$dir/failed" ) &
            n=$((n + 1))
            [ $((n % JOBS)) -eq 0 ] && wait
        done
        wait
    }
    [ -s "$dir/failed" ] && trouble "these runs failed, see their .log in $dir: $(tr '\n' ' ' < "$dir/failed")"
    return 0
}

# compare A B COLUMNS: the runs of B against those of A with the same name;
# the columns named in COLUMNS are expected to be twice those of A. A run that is on
# one side only is a difference, and so is a column that is on one side only, by the
# first line of both files. A value that is none (nan, inf) on one side only is a
# difference: awk itself holds nan equal to every number. Where it is none on both
# sides nothing can be said of it: it is printed and counted apart, and is no difference
compare() {
    a=$1; b=$2; twice=$3
    both=0; different=0; off=0; blank=0
    for f in "$a"/*.csv "$a"/*.snap; do
        [ -f "$f" ] || continue
        [ -f "$b/$(basename "$f")" ] && continue
        different=$((different + 1))
        echo "$(basename "$f"): no longer made"
    done
    for f in "$b"/*.csv "$b"/*.snap; do
        [ -f "$f" ] || continue
        base=$(basename "$f")
        if [ ! -f "$a/$base" ]; then
            different=$((different + 1))
            echo "$base: new"
            continue
        fi
        both=$((both + 1))
        line=$(awk -F, -v twice="$twice" '
            BEGIN { n = split(twice, t, " "); for (i = 1; i <= n; i++) two[t[i]] = 1; rows = 1; rows_b = 1 }
            FILENAME == ARGV[1] { if (FNR == 1) { for (i = 1; i <= NF; i++) { an[i] = $i; ina[$i] = 1 }; na = NF }
                                  else { for (i = 1; i <= NF; i++) a[FNR, an[i]] = $i }
                                  rows = FNR; next }
            FNR == 1 { for (i = 1; i <= NF; i++) { bn[i] = $i; inb[$i] = 1 }; nb = NF; next }
            { for (i = 1; i <= nb; i++) {
                  key = FNR SUBSEP bn[i]
                  if (!(key in a)) continue
                  if (a[key] ~ /n/ || $i ~ /n/) { if (a[key] "" != $i "") none[bn[i]]++; else nowhere[bn[i]]++; continue }
                  x = a[key] * ((bn[i] in two) ? 2 : 1); y = $i + 0
                  if (x != y) {
                      count[bn[i]]++
                      d = x - y; if (d < 0) d = -d
                      s = (x < 0) ? -x : x; r = (s > 0) ? d / s : d
                      if (r > rel[bn[i]]) rel[bn[i]] = r
                      if (d > far[bn[i]]) far[bn[i]] = d
                  }
              }
              rows_b = FNR }
            END { if (rows_b != rows) printf " %d rows against %d;", rows - 1, rows_b - 1
                  for (i = 1; i <= na; i++) if (!(an[i] in inb)) printf " column %s no longer there;", an[i]
                  for (i = 1; i <= nb; i++) if (!(bn[i] in ina)) printf " column %s new;", bn[i]
                  for (c in none) printf " %s: %d values that are no number on one side only;", c, none[c]
                  for (c in count) printf " %s: %d values, at most %.1e of the value, %.1e;", c, count[c], rel[c], far[c]
                  printf "|"
                  for (c in nowhere) printf " %s: %d values that are no number on both sides;", c, nowhere[c] }
            ' "$a/$base" "$f")
        said=${line%%|*}; unsaid=${line#*|}
        if [ -n "$said" ]; then
            different=$((different + 1)); off=$((off + 1))
        elif [ -n "$unsaid" ]; then
            blank=$((blank + 1))
        fi
        [ -n "$said$unsaid" ] && echo "$base:$said$unsaid"
    done
    apart=""
    [ "$blank" -gt 0 ] && apart="; values that are no number on both sides in $blank of the same"
    echo "$both runs compared: $((both - off)) the same, $off different; on one side only: $((different - off))$apart"
    [ "$different" -eq 0 ]
}

SIM=$BUILD/dirac_sim
cmake --build "$BUILD" --target dirac_sim > /dev/null 2>&1 || trouble "the working tree does not build in $BUILD"
for cfg in "$ROOT"/configs/*.cfg; do
    name=$(basename "$cfg" .cfg)
    cases "$ROOT/tools/suite.txt" | cut -d'|' -f2 | grep -qx "$name" || trouble "configs/$name.cfg is in no run of tools/suite.txt"
done

if [ "$MODE" = units ]; then
    # hbar, m and every energy of a written configuration, doubled
    DOUBLE='
        function twice(i,   k) { k = index($i, "="); $i = substr($i, 1, k) sprintf("%.17g", 2 * substr($i, k + 1)) }
        $1 == "hbar" || $1 == "m" || ($1 == "filter_at" && $3 != "auto") { $3 = sprintf("%.17g", 2 * $3) }
        $1 == "pot" || $1 == "scalar" || $1 == "absorb" { height = substr($4, 1, index($4, "=") - 1); twice(4) }
        $1 == "vary" && $3 == height { twice(5) }
        $1 == "series" || $1 == "snap" { next }
        { print }'
    rm -rf "$OUT/units" "$OUT/units2"
    mkdir -p "$OUT/units" "$OUT/units2"
    cases "$ROOT/tools/suite.txt" | {
        n=0
        while IFS='|' read -r name cfg args; do
            file=""
            [ "$cfg" != "-" ] && file="$ROOT/configs/$cfg.cfg"
            opts=$(printf '%s' "$args" | sed "s|SNAP|$OUT/units/$name.snap|")
            # shellcheck disable=SC2086
            ( "$SIM" $file $opts --save "$OUT/units/$name.cfg" > "$OUT/units/$name.csv" 2> "$OUT/units/$name.log" \
                && awk "$DOUBLE" "$OUT/units/$name.cfg" > "$OUT/units2/$name.cfg" \
                && "$SIM" "$OUT/units2/$name.cfg" > "$OUT/units2/$name.csv" 2> "$OUT/units2/$name.log" \
                || echo "$name" >> "$OUT/units/failed" ) &
            n=$((n + 1))
            [ $((n % JOBS)) -eq 0 ] && wait
        done
        wait
    }
    [ -s "$OUT/units/failed" ] && trouble "these runs failed, see their .log in $OUT/units and $OUT/units2: $(tr '\n' ' ' < "$OUT/units/failed")"
    rm -f "$OUT"/units/*.snap
    echo "every run against itself with hbar, m and the energies doubled"
    compare "$OUT/units" "$OUT/units2" "energy kinetic potential lx ly lz"
    exit $?
fi

if [ -d "$MODE" ]; then
    # another tree, as it stands and as it is built
    tree=$(cd "$MODE" && pwd)
    other=$tree
    cmake --build "$tree/build" --target dirac_sim > /dev/null 2>&1 || trouble "$tree does not build in its build"
else
    git -C "$ROOT" rev-parse --verify --quiet "$MODE^{commit}" > /dev/null || trouble "no commit and no tree: $MODE"
    tree=$OUT/tree
    other=$(git -C "$ROOT" rev-parse --short "$MODE")
    rm -rf "$tree"
    mkdir -p "$tree"
    git -C "$ROOT" archive "$MODE" | tar -x -C "$tree" || trouble "cannot unpack $MODE"
    ( cmake -S "$tree" -B "$tree/build" -DCMAKE_BUILD_TYPE=Release && cmake --build "$tree/build" --target dirac_sim ) \
        > "$OUT/tree.log" 2>&1 || trouble "$MODE does not build, see $OUT/tree.log"
fi
suite=$tree/tools/suite.txt
[ -f "$suite" ] || suite=$ROOT/tools/suite.txt
make_runs "$tree/build/dirac_sim" "$tree/configs" "$suite" "$OUT/before"
make_runs "$SIM" "$ROOT/configs" "$ROOT/tools/suite.txt" "$OUT/after"
echo "$other against the working tree"
compare "$OUT/before" "$OUT/after" ""
