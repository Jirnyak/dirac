#!/bin/sh
# A config runs, and what the program writes down as the problem it ran is that problem: read back, it gives the same rows.
#   sh tools/readback.sh DIRAC CONFIG
name=$(basename "$2" .cfg).$$
trap 'rm -f "$name".*' EXIT
"$1" "$2" span=0 "program still=none" "series=$name.a" 2> "$name.log" || { tail -1 "$name.log"; exit 1; }
sed -n 's/^# //p' "$name.log" | grep -v '^series = ' > "$name.cfg"
"$1" "$name.cfg" "series=$name.b" 2> "$name.log" || { tail -1 "$name.log"; exit 1; }
cmp "$name.a" "$name.b"
