cmake_minimum_required(VERSION 3.28.0)

project(vkm_physics VERSION 1.0.0 LANGUAGES CXX)

# An MSVC-style driver is refused too: clang-cl is Clang, but it ignores the -ffp-contract=off that gives every build the same results.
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

# The include folder is the repository's root, so an include names the library: "vkm_physics/stepper.h". No consumer includes vkm_physics/detail/.
target_include_directories(${PROJECT_NAME} PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:include>
)

target_link_libraries(${PROJECT_NAME} PUBLIC
    glm
    vkm_log
)

target_compile_features(${PROJECT_NAME} PUBLIC cxx_std_17)

# Clang also checks the doc blocks, so a @param that names no parameter is an error.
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

# A step must give the same result in every build (README.md), whatever flags the consumer sets: -ffp-contract=off allows no fused multiply-add, and -fno-fast-math no reordered sums. Public, because the headers hold inline math that the consumer compiles too. -fno-fast-math comes first, because Clang warns about the other order.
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
