#!/bin/sh
# Do the checks see? Every line of tools/mutations.txt is one wrong line put
# into a copy of the tree; the copy is built and judged as the tree itself is.
#
#   sh tools/mutate.sh              every mutation of the list
#   sh tools/mutate.sh NAME ...     these ones
#
# First the gate, `ctest` of the copy: printed is how many tests went red,
# which, and how many checks of the test program among them. A mutation the
# gate does not see is given to the two instruments of tools/same.sh: the runs
# of the suite against those of the tree as it is, and against themselves in
# other units. What none of the three sees is a place nothing guards.
#
# A mutation of kernel/ goes to the gate of the kernel up to the first test
# that turns red, which is printed; if there is none, to tools/against.sh.
#
# A check that is said to catch something is shown to catch it here; a new
# check comes with the mutation it was written for.
#
#   OUT=dir    where the copies go (default: runs/mutate)
#   JOBS=n     copies judged at once (default: a quarter of the processors)

ROOT=$(cd "$(dirname "$0")/.." && pwd)
OUT=${OUT:-$ROOT/runs/mutate}
CORES=$(getconf _NPROCESSORS_ONLN 2> /dev/null || echo 4)
JOBS=${JOBS:-$(( (CORES + 3) / 4 ))}
LIST=$ROOT/tools/mutations.txt

mkdir -p "$OUT"

# judge NAME: the copy with that mutation, built and put through the gate
judge() {
    name=$1; d=$OUT/$name
    line=$(grep "^$name @ " "$LIST")
    file=$(printf '%s' "$line" | awk -F' @ ' '{ print $3 }')
    script=$(printf '%s' "$line" | awk -F' @ ' '{ print $4 }')
    rm -rf "$d"
    mkdir -p "$d"
    cp -R "$ROOT/src" "$ROOT/kernel" "$ROOT/window" "$ROOT/tests" "$ROOT/tools" "$ROOT/gui" "$ROOT/configs" "$ROOT/CMakeLists.txt" "$d/"
    sed -E "$script" "$ROOT/$file" > "$d/$file"
    if cmp -s "$d/$file" "$ROOT/$file"; then
        echo "no longer applies" > "$d/verdict"
        return
    fi
    if ! ( cmake -S "$d" -B "$d/build" -DCMAKE_BUILD_TYPE=Release && cmake --build "$d/build" --parallel ) > "$d/build.log" 2>&1; then
        echo "the build refuses it" > "$d/verdict"
        return
    fi
    case $file in kernel/*)
        ( cd "$d/build" && ctest -R '^kernel_' -j2 --stop-on-failure > "$d/ctest.log" 2>&1 )
        red=$(sed -n 's/.*Test *#[0-9]*: \([a-z_0-9]*\) .*\*\*\*.*/\1/p' "$d/ctest.log" | head -1)
        if [ -n "$red" ]; then
            echo "gate: $red" > "$d/verdict"
        else
            echo "gate: nothing. against src/: $(BUILD=$d/build OUT=$d/against JOBS=2 sh "$d/tools/against.sh" | grep -c '^FAIL') runs over their limit" > "$d/verdict"
        fi
        return;;
    esac
    ( cd "$d/build" && ctest > "$d/ctest.log" 2>&1 )
    red=$(grep -c '\*\*\*Failed\|\*\*\*Timeout\|\*\*\*Exception' "$d/ctest.log")
    if [ "$red" -gt 0 ]; then
        names=$(sed -n 's/.*Test *#[0-9]*: \([a-z_0-9]*\) .*\*\*\*.*/\1/p' "$d/ctest.log" | tr '\n' ' ')
        echo "gate: $red tests red ($(grep -c "^  FAIL" "$d/build/Testing/Temporary/LastTest.log") checks of the test program): $names" > "$d/verdict"
        return
    fi
    same=$(BUILD=$d/build OUT=$d/same sh "$d/tools/same.sh" "$ROOT" 2>&1 | tail -1)
    units=$(BUILD=$d/build OUT=$d/same sh "$d/tools/same.sh" units 2>&1 | tail -1)
    echo "gate: nothing. same: $same. units: $units" > "$d/verdict"
}

names=$*
[ -z "$names" ] && names=$(grep ' @ ' "$LIST" | grep -v '^#' | awk -F' @ ' '{ print $1 }')
n=0
for name in $names; do
    grep -q "^$name @ " "$LIST" || { echo "mutate.sh: no mutation $name" >&2; exit 2; }
    judge "$name" &
    n=$((n + 1))
    [ $((n % JOBS)) -eq 0 ] && wait
done
wait
for name in $names; do
    printf '%-18s %s\n' "$name" "$(cat "$OUT/$name/verdict")"
    printf '%-18s   (%s)\n' "" "$(grep "^$name @ " "$LIST" | awk -F' @ ' '{ print $2 }')"
done
