cmake_minimum_required(VERSION 3.28.0)

project(vkm_physics VERSION 0.0.0 LANGUAGES CXX)

# Not an MSVC-style driver either: clang-cl is Clang, but drops -ffp-contract=off, which every build landing alike rests on.
if(NOT CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang)$" OR NOT CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "GNU")
    message(FATAL_ERROR
        "vkm_physics builds with GCC or Clang through a GNU-style driver, not ${CMAKE_CXX_COMPILER} "
        "(${CMAKE_CXX_COMPILER_ID}): set CMAKE_CXX_COMPILER to g++ or clang++; see README.md."
    )
endif()

message("[VKM_PHYSICS] Building vkm_physics v${PROJECT_VERSION}")

foreach(_vkm_physics_required glm vkm_log)
    if(NOT TARGET ${_vkm_physics_required})
        message(FATAL_ERROR
            "vkm_physics requires the target '${_vkm_physics_required}', which the consuming project "
            "must add before add_subdirectory(vkmPhysics); see README.md.")
    endif()
endforeach()

option(VKM_PHYSICS_PROFILER "Its phases as Tracy zones; needs the consumer's TracyClient target" OFF)

if(VKM_PHYSICS_PROFILER AND NOT TARGET TracyClient)
    message(FATAL_ERROR
        "VKM_PHYSICS_PROFILER needs the target 'TracyClient', which the consuming project must add "
        "before add_subdirectory(vkmPhysics); see README.md.")
endif()

file(GLOB_RECURSE _vkm_physics_sources CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/vkm_physics/*.cpp)

add_library(${PROJECT_NAME} STATIC ${_vkm_physics_sources})
set_target_properties(${PROJECT_NAME} PROPERTIES POSITION_INDEPENDENT_CODE ON)

# The repository's root, above vkm_physics/, so an include names the library: "vkm_physics/stepper.h". The library's own headers are in vkm_physics/detail/, which no consumer includes.
target_include_directories(${PROJECT_NAME} PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:include>
)

target_link_libraries(${PROJECT_NAME} PUBLIC
    glm
    vkm_log
)

target_compile_features(${PROJECT_NAME} PUBLIC cxx_std_17)

# Its warning set. Clang reads the doc blocks: a @param naming no parameter is an error.
set(_vkm_physics_warnings
    -Wall
    -Wextra
    -Wpedantic
    -Wshadow
    -Wformat=2
    -Wnon-virtual-dtor
    -Woverloaded-virtual
)
if(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    list(APPEND _vkm_physics_warnings -Werror=documentation)
endif()
target_compile_options(${PROJECT_NAME} PRIVATE ${_vkm_physics_warnings})

# Every build lands a step alike (README.md), whatever the consumer's flags, which reach these sources ahead of these: no fused multiply-add, and no fast-math, which would reorder sums and take a NaN or an infinity for a number. Public for the headers' inline math, which a consumer's code compiles too. In this order: -fno-fast-math undoes a consumer's -ffast-math whole, and then the contraction is the library's; Clang warns on the other, as overriding -ffast-math.
target_compile_options(${PROJECT_NAME} PUBLIC -fno-fast-math -ffp-contract=off)

target_compile_definitions(${PROJECT_NAME} PRIVATE
    VKM_LOG_SUFFIX="VKM-PHYSICS"
)

if(VKM_PHYSICS_PROFILER)
    target_compile_definitions(${PROJECT_NAME} PRIVATE VKM_PHYSICS_PROFILER=1)
    target_link_libraries(${PROJECT_NAME} PRIVATE TracyClient)
endif()

option(VKM_PHYSICS_BUILD_TESTS "Build the vkm_physics test suite" OFF)
if(VKM_PHYSICS_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
