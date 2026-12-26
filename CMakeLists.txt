cmake_minimum_required(VERSION 3.16)
project(NumericalMethodsLab5 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if (NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

add_library(core STATIC
    src/generator.cpp
    src/direct_solver.cpp
    src/interpolation.cpp
    src/approximation.cpp
    src/experiments.cpp
)

target_include_directories(core PUBLIC include)
target_include_directories(core SYSTEM PUBLIC third_party)

add_executable(app src/main.cpp src/io.cpp)
target_link_libraries(app PRIVATE core)
target_compile_definitions(app PRIVATE LAB5_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")

if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND NOT MSVC)
    foreach(target core app)
        target_compile_options(${target} PRIVATE
            -Wall -Wextra -Wpedantic
            $<$<CONFIG:Debug>:-Werror>
            $<$<CONFIG:Debug>:-fno-omit-frame-pointer>
            $<$<CONFIG:Release>:-march=native>
        )
    endforeach()
endif()
