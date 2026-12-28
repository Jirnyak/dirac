#!/bin/sh
# One number made of every file of the kernel, for the passport of a run:  sh tools/print.sh OUT.hpp FILE ..
out=$1; shift
printf 'inline constexpr char kPrint[] = "%s";\n' "$(cat "$@" | cksum | cut -d' ' -f1)" > "$out"
