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

# The program itself: a free run, a run with potential, ring current, filter
# and detector, and a refusal of input that cannot be simulated.
add_test(NAME dirac_sim_free
    COMMAND dirac_sim --n 1 1 64 --L 1 1 40 --span 0.2 --rows 2)
add_test(NAME dirac_sim_potential
    COMMAND dirac_sim --n 32 32 1 --L 16 16 1 --c 5 --pot gauss V0=-9 w=1
            --packet ring s=0.4 M=1 --filter-tau 0.5 --filter-passes 1
            --probe-axis x --probe-lo 2 --probe-hi 6 --span 0.05 --rows 2)
set_tests_properties(dirac_sim_free dirac_sim_potential PROPERTIES FAIL_REGULAR_EXPRESSION "nan;inf")
add_test(NAME dirac_sim_refuses_ring_current_in_1d COMMAND dirac_sim --packet ring --span 1)
set_tests_properties(dirac_sim_refuses_ring_current_in_1d PROPERTIES WILL_FAIL TRUE)

# The window (gui/): off unless asked for, so that the simulator itself needs
# nothing but a C++ compiler.   cmake -S . -B build -DDIRAC_GUI=ON
option(DIRAC_GUI "Build the interactive window dirac_gui (SDL2, OpenGL; fetches Dear ImGui and ImPlot)" OFF)
if(DIRAC_GUI)
    add_subdirectory(gui)
endif()
