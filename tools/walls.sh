#!/bin/sh
# Who may see what in kernel/ and window/. Includes go down only, and every file sees what its line here names and no more.
#
#   sh tools/walls.sh        exit code 0: every wall stands; 1: what is printed goes through one

cd "$(dirname "$0")/.." || exit 2
bad=0
sees() {  # FILE WHAT IT MAY INCLUDE, "" for headers of the language and the libraries of the window
    file=$1; shift
    for name in $(sed -n 's/^#include "\(.*\)".*/\1/p' "$file"); do
        ok=no
        for may in "$@"; do [ "$name" = "$may" ] && ok=yes; done
        [ $ok = no ] && { echo "$file includes $name"; bad=1; }
    done
}
for f in kernel/functions/*.hpp; do
    sees "$f" ../language.hpp
    [ "$(grep -c '^#include <' "$f")" -eq 0 ] || { echo "$f includes a library: language.hpp has what a function needs"; bad=1; }
done
for f in kernel/programs/*.hpp; do sees "$f" ../doors.hpp; done
for f in kernel/functions/*.hpp kernel/programs/*.hpp; do
    # shellcheck disable=SC2013
    grep -nE '#[[:space:]]*define|extern|const_cast|reinterpret_cast|\bstatic\b|\bnew\b|malloc' "$f" | sed "s|^|$f: a module has none of these: |" | grep . && bad=1
    name=$(basename "$f")
    grep -q "/$name\"" kernel/modules.hpp || { echo "$f is not in the list kernel/modules.hpp"; bad=1; }
done
sees kernel/language.hpp
sees kernel/doors.hpp language.hpp
sees kernel/core.hpp doors.hpp
sees kernel/factor.hpp language.hpp
sees kernel/machine.hpp doors.hpp factor.hpp
sees kernel/core.cpp core.hpp machine.hpp
sees kernel/shell.hpp core.hpp
sees kernel/text.hpp shell.hpp
sees kernel/config.cpp modules.hpp text.hpp
sees kernel/keep.hpp text.hpp
sees kernel/keep.cpp keep.hpp modules_print.hpp
sees kernel/pose.cpp keep.hpp modules_print.hpp
sees kernel/run.cpp keep.hpp
sees kernel/claim.cpp keep.hpp
sees tools/check.cpp
sees kernel/main.cpp shell.hpp
sees window/session.hpp ../kernel/shell.hpp
sees window/sheet.hpp ../kernel/shell.hpp
sees window/main.cpp session.hpp sheet.hpp imgui.h imgui_impl_opengl3.h imgui_impl_sdl2.h implot.h
# the core knows no equation and no module by name
grep -niE 'dirac|schroed|gauss|spin[^o]' kernel/core.cpp kernel/core.hpp kernel/machine.hpp | sed 's|^|the core names physics: |' | grep . && bad=1
exit $bad
