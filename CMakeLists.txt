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
