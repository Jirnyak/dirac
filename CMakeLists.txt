cmake_minimum_required(VERSION 3.16)
project(dirac LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# One place for compiler flags: the program and the tests are built identically.
add_library(dirac_flags INTERFACE)
target_include_directories(dirac_flags INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/src)
if(NOT MSVC)
    target_compile_options(dirac_flags INTERFACE
        -Wall -Wextra -Wpedantic -Wconversion -Wshadow)
endif()

add_executable(dirac_sim src/main.cpp)
target_link_libraries(dirac_sim PRIVATE dirac_flags)

enable_testing()
add_executable(dirac_test tests/test_dirac.cpp)
target_link_libraries(dirac_test PRIVATE dirac_flags)
add_test(NAME dirac_test COMMAND dirac_test)

# The run on a thread, as the window uses it, against the loop of the console program.
find_package(Threads REQUIRED)
add_executable(dirac_session_test tests/test_session.cpp)
target_link_libraries(dirac_session_test PRIVATE dirac_flags Threads::Threads)
add_test(NAME dirac_session_test COMMAND dirac_session_test)

# The kernel (kernel/), built beside the core in src/ that judges it.
# What the passport of a run names the kernel and its modules by.
file(GLOB kernel_files CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/kernel/*.?pp ${CMAKE_CURRENT_SOURCE_DIR}/kernel/functions/*.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/kernel/programs/*.hpp)
set(kernel_print ${CMAKE_CURRENT_BINARY_DIR}/kernel_print)
add_custom_command(OUTPUT ${kernel_print}/modules_print.hpp DEPENDS ${kernel_files} VERBATIM
    COMMAND ${CMAKE_COMMAND} -E make_directory ${kernel_print}
    COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/tools/print.sh ${kernel_print}/modules_print.hpp ${kernel_files})
# No contraction of a product and a sum by the compiler: the numbers of a run are then those of the text, whatever the
# compiler.
add_library(dirac_kernel STATIC kernel/core.cpp kernel/config.cpp kernel/pose.cpp kernel/keep.cpp kernel/claim.cpp kernel/run.cpp ${kernel_print}/modules_print.hpp)
target_include_directories(dirac_kernel PRIVATE ${kernel_print})
add_executable(dirac kernel/main.cpp)
add_executable(dirac_kernel_test tests/test_kernel.cpp)
target_link_libraries(dirac_kernel PRIVATE dirac_flags PUBLIC Threads::Threads)
target_link_libraries(dirac PRIVATE dirac_flags dirac_kernel)
target_link_libraries(dirac_kernel_test PRIVATE dirac_flags Threads::Threads)
if(NOT MSVC)
    target_compile_options(dirac_kernel PRIVATE -ffp-contract=off)
    target_compile_options(dirac_kernel_test PRIVATE -ffp-contract=off)
endif()
# The kernel against src/, run by run (tools/against.sh).
add_executable(dirac_against tools/against.cpp)
add_executable(dirac_check tools/check.cpp)
target_link_libraries(dirac_against PRIVATE dirac_flags)
target_link_libraries(dirac_check PRIVATE dirac_flags)
foreach(part factor series catch norm barrier klein well parts moving turned pair order level chain units clocks named doors free threads asked)
    add_test(NAME kernel_${part} COMMAND dirac_kernel_test ${part})
endforeach()

# Who may see what in kernel/ and window/, and every config of the kernel: it runs, and what is written of it reads back.
add_test(NAME kernel_walls COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/tools/walls.sh)
file(GLOB kernel_configs CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/kernel/configs/*.cfg)
foreach(cfg ${kernel_configs})
    get_filename_component(name ${cfg} NAME_WE)
    if(name MATCHES "^(dirac|schroedinger|detector|orbital)$")
        continue()  # files of names, laid under a problem or over it
    endif()
    add_test(NAME kernel_config_${name} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/written
        COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/tools/readback.sh $<TARGET_FILE:dirac> ${cfg})
endforeach()
# What the window saves is the problem that was in it; and four numbers are of some basis, which has to be named.
add_executable(dirac_config_test tests/test_config.cpp)
target_link_libraries(dirac_config_test PRIVATE dirac_flags dirac_kernel)
add_test(NAME kernel_saved WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/written COMMAND dirac_config_test ${kernel_configs})
# A run that is stopped and goes on, and what is no run to go on with.
add_executable(dirac_keep_test tests/test_keep.cpp)
target_link_libraries(dirac_keep_test PRIVATE dirac_flags dirac_kernel)
foreach(part barrier moving_barrier absorber pair_on_a_line well ring_current refusals step phrases numbers)
    add_test(NAME kernel_keep_${part} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/written
        COMMAND dirac_keep_test ${CMAKE_CURRENT_SOURCE_DIR}/kernel/configs ${part})
endforeach()
add_test(NAME kernel_refuses_numbers_of_nothing COMMAND dirac ${CMAKE_CURRENT_SOURCE_DIR}/kernel/configs/free.cfg "psi = packet packet column")
set_tests_properties(kernel_refuses_numbers_of_nothing PROPERTIES PASS_REGULAR_EXPRESSION "psi: numbers of what")
add_test(NAME kernel_refuses_a_state_without_numbers COMMAND dirac ${CMAKE_CURRENT_SOURCE_DIR}/kernel/configs/free.cfg "psi = energy packet")
set_tests_properties(kernel_refuses_a_state_without_numbers PROPERTIES PASS_REGULAR_EXPRESSION "psi: which numbers")

# The second checker: what a program claims, judged by a program that shares nothing with the kernel (tools/check.cpp).
foreach(claim level schroedinger numbers plane ring pair space)
    add_test(NAME kernel_claim_${claim} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/written
        COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/tools/claims.sh $<TARGET_FILE:dirac> $<TARGET_FILE:dirac_check> ${CMAKE_CURRENT_SOURCE_DIR}/kernel/configs ${claim})
endforeach()

# Where the norm of a run goes, summed without rounding (tools/norm.cpp).
add_executable(dirac_norm tools/norm.cpp)
target_link_libraries(dirac_norm PRIVATE dirac_flags)

# The program itself: a free run, a run with potential, ring current, filter
# and detector, and a refusal of input that cannot be simulated.
add_test(NAME dirac_sim_free
    COMMAND dirac_sim --basis energy --n 1 1 64 --L 1 1 40 --span 0.2 --rows 2)
add_test(NAME dirac_sim_potential
    COMMAND dirac_sim --basis energy --n 32 32 1 --L 16 16 1 --c 5 --pot gauss height=-9 w=1
            --packet ring w=0.4 M=1 --filter-tau 0.5 --filter-passes 1
            --probe slab height=1 w=1 axis=x s0=4 len=4 --span 0.05 --rows 2)
# The same system by the Schroedinger equation, and a spinor with all four
# amplitudes given, the lower components of Psi among them.
add_test(NAME dirac_sim_schroedinger
    COMMAND dirac_sim --basis energy --equation schroedinger --n 32 32 1 --L 16 16 1 --pot gauss height=-9 w=1
            --k0 1 0 0 --spinor 1 i 0 0 --probe slab height=1 w=1 axis=x s0=4 len=4 --span 0.05 --rows 2)
add_test(NAME dirac_sim_spinor
    COMMAND dirac_sim --n 1 1 64 --L 1 1 40 --c 10 --spinor 1 -0.5i 0.25+0.5i 0 --basis components
            --pot gauss height=1 w=1 --span 0.1 --rows 2)
# The other parts of the local term: a scalar hill that moves and an absorbing layer.
add_test(NAME dirac_sim_local_term
    COMMAND dirac_sim --basis energy --n 1 1 64 --L 1 1 40 --c 10 --k0 0 0 1 --scalar gauss height=2 w=1 z0=3
            --vary z0 line rate=-1 --absorb slab height=1 w=2 s0=20 len=6 --span 0.2 --rows 2)
# A potential that depends on time: a slab that moves while its height is switched on.
add_test(NAME dirac_sim_varying_potential
    COMMAND dirac_sim --basis energy --n 1 1 64 --L 1 1 40 --c 10 --k0 0 0 1 --pot slab height=1 w=1 len=4 s0=5
            --vary s0 line rate=-1 --vary height ramp to=0.5 T=0.1 --span 0.2 --rows 2)
add_test(NAME dirac_norm_budget
    COMMAND dirac_norm budget --basis energy --n 1 1 64 --L 1 1 40 --c 10 --k0 0 0 1 --pot slab height=1 w=1 len=4 --span 0.2 --rows 2)
add_test(NAME dirac_norm_ensemble
    COMMAND dirac_norm ensemble --basis energy --n 1 1 64 --L 1 1 40 --c 10 --k0 0 0 1 --pot slab height=1 w=1 len=4 --span 0.2 --rows 2)
# The same for a local term with every part, one of them moving.
add_test(NAME dirac_norm_budget_local_term
    COMMAND dirac_norm budget --basis energy --n 1 1 64 --L 1 1 40 --c 10 --k0 0 0 1 --pot slab height=1 w=1 len=4
            --scalar gauss height=2 w=1 z0=3 --vary z0 line rate=-1 --absorb slab height=1 w=2 s0=20 len=6 --span 0.2 --rows 2)
add_test(NAME dirac_norm_ensemble_local_term
    COMMAND dirac_norm ensemble --basis energy --n 1 1 64 --L 1 1 40 --c 10 --k0 0 0 1 --pot slab height=1 w=1 len=4
            --scalar gauss height=2 w=1 z0=3 --vary z0 line rate=-1 --absorb slab height=1 w=2 s0=20 len=6 --span 0.2 --rows 2)
set_tests_properties(dirac_sim_free dirac_sim_potential dirac_sim_schroedinger dirac_sim_spinor
    dirac_sim_varying_potential dirac_sim_local_term dirac_norm_budget dirac_norm_ensemble
    dirac_norm_budget_local_term dirac_norm_ensemble_local_term
    PROPERTIES FAIL_REGULAR_EXPRESSION "nan;inf")
# Every shipped config is accepted, and the configuration the program writes for
# it reads back as itself. (With span 0 the run is made at t = 0 only.)
file(GLOB dirac_configs CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/configs/*.cfg)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/written)
foreach(cfg ${dirac_configs})
    get_filename_component(name ${cfg} NAME_WE)
    add_test(NAME config_${name} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/written
        COMMAND sh -c "$<TARGET_FILE:dirac_sim> ${cfg} --span 0 --filter-tau 0 --save ${name}.a > /dev/null 2>&1 && $<TARGET_FILE:dirac_sim> ${name}.a --save ${name}.b > /dev/null 2>&1 && cmp ${name}.a ${name}.b")
endforeach()

# What the grammar means, one line each: the command line, and what the program
# then prints as the configuration of the run (a pattern that must be there, and
# one that must not).
function(dirac_reads name present absent)
    add_test(NAME reads_${name} COMMAND dirac_sim --basis energy --n 32 32 1 --L 16 16 1 --c 10 --span 0 ${ARGN})
    set_tests_properties(reads_${name} PROPERTIES PASS_REGULAR_EXPRESSION "${present}")
    if(absent)
        set_tests_properties(reads_${name} PROPERTIES FAIL_REGULAR_EXPRESSION "${absent}")
    endif()
endfunction()
dirac_reads(amplitudes "spinor = 1 -0.5 1i -1i" "" --spinor 1 -0.5 i -i)
dirac_reads(amplitudes_with_both_parts "spinor = 2i 1[+]2i 0.5-1i -0.3[+]250i" "" --spinor 2i 1+2i 0.5-i -3e-1+2.5e2i --basis components)
dirac_reads(a_law_on_the_term_above_it "pot = gauss height=1[^\n]*\n# pot = slab height=2[^\n]*\n# vary = s0 line rate=3" ""
    --pot gauss height=1 --pot slab height=2 --vary s0 line rate=3)
dirac_reads(vary_none_on_the_last_term_only "vary = s0 line rate=1\n# pot = slab height=2[^\n]*\n# span" "rate=2"
    --pot slab height=1 --vary s0 line rate=1 --pot slab height=2 --vary s0 line rate=2 --vary none)
dirac_reads(a_term_in_the_part_its_line_names "pot = gauss height=1[^\n]*\n# scalar = slab height=2[^\n]*\n# vary = s0 line rate=1\n# absorb = slab height=3" ""
    --pot gauss height=1 --scalar slab height=2 --vary s0 line rate=1 --absorb slab height=3 s0=4)
dirac_reads(pot_none_and_no_other_part "scalar = gauss height=2[^\n]*\n# absorb = gauss height=3" "# pot = "
    --pot gauss height=1 --scalar gauss height=2 --absorb gauss height=3 --pot none)
dirac_reads(packet_lines_on_the_last_packet "r0 = 0 0 -5\n# k0 = 0 0 0\n# spinor = 1 0 0 0\n# basis = energy\n# plus = ring w=0.5[^\n]*\n# r0 = 1 2 3\n# k0 = 0 0 0\n# spinor = 0 1i 0 0" ""
    --packet gauss wx=1 --r0 0 0 -5 --plus ring w=0.5 --basis components --r0 1 2 3 --spinor 0 i 0 0)
dirac_reads(plus_none_keeps_the_first_packet "r0 = 0 0 -5" "# plus = "
    --r0 0 0 -5 --plus ring w=0.5 --plus gauss --plus none)
dirac_reads(the_letter_of_an_axis "pot = slab height=1 w=1 axis=x" "" --pot slab height=1 axis=x)

# What the program refuses, one line each, with the reason it must give.
function(dirac_refuses name reason)
    add_test(NAME refuses_${name} COMMAND dirac_sim --basis energy --n 1 1 64 --L 1 1 20 --c 10 --span 0.1 --rows 2 ${ARGN})
    set_tests_properties(refuses_${name} PROPERTIES PASS_REGULAR_EXPRESSION "${reason}")
endfunction()
# four numbers without a basis are not a state, of a packet that is added either
add_test(NAME refuses_four_numbers_of_nothing COMMAND dirac_sim --spinor 1 0 0 0 --span 0)
set_tests_properties(refuses_four_numbers_of_nothing PROPERTIES PASS_REGULAR_EXPRESSION "packet 1 'gauss': the spinor is four numbers")
dirac_refuses(an_added_packet_without_a_basis "packet 2 'gauss': the spinor is four numbers" --plus gauss)
dirac_refuses(a_ring_current_on_a_line "a ring current needs the x and y axes" --packet ring)
dirac_refuses(four_components_for_schroedinger "has two components" --equation schroedinger --spinor 1 0 1 0)
dirac_refuses(a_schroedinger_particle_without_mass "divides by the mass" --equation schroedinger --m 0)
dirac_refuses(a_spinor_of_zeros "non-zero amplitude" --spinor 0 0 0 0)
dirac_refuses(an_amplitude_that_is_no_number "not a complex number" --spinor 1 1+2j 0 0)
dirac_refuses(an_amplitude_cut_short "not a complex number" --spinor 1 1+ 0 0)
dirac_refuses(a_grid_that_is_no_power_of_two "power of two" --n 1 1 30)
dirac_refuses(a_letter_for_a_time "--span: not a number" --span y)
dirac_refuses(a_letter_for_a_height "module parameters are written name=number" --pot slab height=y)
dirac_refuses(a_fraction_of_a_row "--rows: a whole number is expected" --rows 2.7)
dirac_refuses(more_rows_than_a_number_holds "--rows: a whole number is expected" --rows 1e30)
dirac_refuses(a_length_that_is_inf "--L: not a number" --L 1 1 inf)
dirac_refuses(a_speed_that_is_nan "--c: not a number" --c nan)
dirac_refuses(a_law_without_a_term "no potential term above it" --vary s0 line rate=1)
dirac_refuses(a_law_of_no_such_name "no law of that name" --pot slab height=1 --vary s0 wave)
dirac_refuses(a_parameter_the_law_lacks "no parameter of that name" --pot slab height=1 --vary s0 line speed=1)
dirac_refuses(a_parameter_the_shape_lacks "--vary: the term above has no parameter of that name" --pot slab height=1 --vary x0 line)
dirac_refuses(a_fifth_law_on_a_term "too many laws on one term"
    --pot slab height=1 --vary w line --vary w line --vary w line --vary w line --vary w line)
dirac_refuses(an_absorber_that_is_negative "it would create probability" --absorb gauss height=-1 w=1)
dirac_refuses(a_potential_that_is_no_number "local term V is not a finite number" --pot gauss height=1 w=1e-200)
dirac_refuses(a_width_that_reaches_zero "at t = [0-9.e-]+: w must be positive" --pot slab height=0.1 w=0.5 --vary w line rate=-1 --span 1)
dirac_refuses(the_filter_with_a_potential_that_varies "does not change in time" --pot slab height=0.1 w=0.5 --vary s0 line rate=1 --filter-tau 1)
dirac_refuses(the_filter_with_an_absorber "absorbs nothing" --absorb gauss height=1 w=1 --filter-tau 1)

# The verdict: `cmake --build build --target check` builds every program and
# then runs the tests. ctest alone builds nothing, and would test the programs of
# an earlier build.
add_custom_target(check COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure
    DEPENDS dirac_sim dirac_test dirac_session_test dirac_norm dirac_kernel dirac_kernel_test)

# The window (gui/): off unless asked for, so that the simulator itself needs
# nothing but a C++ compiler.   cmake -S . -B build -DDIRAC_GUI=ON
option(DIRAC_GUI "Build the interactive window dirac_gui (SDL2, OpenGL; fetches Dear ImGui and ImPlot)" OFF)
if(DIRAC_GUI)
    add_subdirectory(gui)
    # the window of the kernel: it sees kernel/shell.hpp and nothing of the core that runs
    add_executable(dirac_window window/main.cpp)
    target_link_libraries(dirac_window PRIVATE dirac_flags dirac_kernel dirac_imgui Threads::Threads)
endif()
