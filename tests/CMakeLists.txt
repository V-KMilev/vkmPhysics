# README.md, "Tests", says how these are named, labeled and run.

if(NOT TARGET vkm_test)
    message(FATAL_ERROR
        "vkm_physics' suite requires the target 'vkm_test', which the consuming project must add before "
        "add_subdirectory(vkmPhysics) with VKM_PHYSICS_BUILD_TESTS on; see README.md.")
endif()

file(GLOB _vkm_physics_test_sources CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/*.cpp)
add_executable(vkm_physics_tests ${_vkm_physics_test_sources})
target_link_libraries(vkm_physics_tests PRIVATE
    ${PROJECT_NAME}
    vkm_test
)
# Beside vkm_log, because Windows looks for a program's DLLs in its own folder.
set_target_properties(vkm_physics_tests PROPERTIES RUNTIME_OUTPUT_DIRECTORY $<TARGET_FILE_DIR:vkm_log>)
target_include_directories(vkm_physics_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(vkm_physics_tests PRIVATE
    VKM_TEST_SUITE="vkm_physics"
)
target_compile_options(vkm_physics_tests PRIVATE ${_vkm_physics_warnings})

# Every test that the binary lists becomes a CTest when ctest runs.
vkm_discover_tests(vkm_physics_tests vkm_physics)

# These check the library as a consumer builds it.
vkm_test_includes("vkm_physics: every file includes only headers that it is allowed to" ${PROJECT_NAME}
    ALLOW "glm/.*" "vkm_log/.*" "tracy/Tracy.hpp in profile.h"
)
vkm_test_consumer("vkm_physics: a project can add the library, and is told when glm or vkm_log is missing" ${PROJECT_NAME}
    REQUIRES glm vkm_log
)
vkm_test_calls("vkm_physics: the library calls Tracy only when its profiler is on" ${PROJECT_NAME} "[Tt]racy"
    CALLED ${VKM_PHYSICS_PROFILER}
)
# A math library may round each of these its own way (docs/how-it-works.md, "Determinism").
vkm_test_calls("vkm_physics: the library calls no function whose last bits differ from one math library to another" ${PROJECT_NAME}
    "^(sin|cos|sincos|tan|asin|acos|atan|atan2|sinh|cosh|tanh|asinh|acosh|atanh|exp|exp2|expm1|log|log2|log10|log1p|pow|cbrt|hypot)[fl]?$"
    CALLED OFF
)
# GCC for Windows frees a thread's own memory before the objects in it are destroyed, so the library leaves a thread none.
vkm_test_calls("vkm_physics: the library gives a thread no object that must be destroyed as the thread ends" ${PROJECT_NAME}
    "^__cxa_thread_atexit"
    CALLED OFF
)
