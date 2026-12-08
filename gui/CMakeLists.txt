# The window: an optional program on top of the engine. It needs SDL2 and
# OpenGL on the machine and fetches Dear ImGui and ImPlot when configured.
include(FetchContent)
FetchContent_Declare(imgui
    GIT_REPOSITORY https://github.com/ocornut/imgui.git
    GIT_TAG v1.91.5
    GIT_SHALLOW TRUE)
FetchContent_Declare(implot
    GIT_REPOSITORY https://github.com/epezent/implot.git
    GIT_TAG v0.16
    GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(imgui implot)

find_package(SDL2 REQUIRED)
find_package(OpenGL REQUIRED)

# The two libraries are built as they come, without our warning flags.
add_library(dirac_imgui STATIC
    ${imgui_SOURCE_DIR}/imgui.cpp
    ${imgui_SOURCE_DIR}/imgui_draw.cpp
    ${imgui_SOURCE_DIR}/imgui_tables.cpp
    ${imgui_SOURCE_DIR}/imgui_widgets.cpp
    ${imgui_SOURCE_DIR}/backends/imgui_impl_sdl2.cpp
    ${imgui_SOURCE_DIR}/backends/imgui_impl_opengl3.cpp
    ${implot_SOURCE_DIR}/implot.cpp
    ${implot_SOURCE_DIR}/implot_items.cpp)
target_include_directories(dirac_imgui SYSTEM PUBLIC
    ${imgui_SOURCE_DIR} ${imgui_SOURCE_DIR}/backends ${implot_SOURCE_DIR})
target_link_libraries(dirac_imgui PUBLIC SDL2::SDL2 OpenGL::GL)
target_compile_definitions(dirac_imgui PUBLIC GL_SILENCE_DEPRECATION)
if(NOT MSVC)
    target_compile_options(dirac_imgui PRIVATE -w)
endif()

add_executable(dirac_gui main.cpp)
target_link_libraries(dirac_gui PRIVATE dirac_flags dirac_imgui Threads::Threads)
