# vkm_physics' own tests, on vkmTest; README.md's "Tests" says how they are named, labeled and run.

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
# Beside vkm_log, where Windows looks for the DLL a program needs.
set_target_properties(vkm_physics_tests PROPERTIES RUNTIME_OUTPUT_DIRECTORY $<TARGET_FILE_DIR:vkm_log>)
target_include_directories(vkm_physics_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(vkm_physics_tests PRIVATE
    VKM_TEST_SUITE="vkm_physics"
)
target_compile_options(vkm_physics_tests PRIVATE ${_vkm_physics_warnings})

# Every test the binary lists becomes a ctest when ctest runs: a test added is a test run, with no list to keep.
vkm_discover_tests(vkm_physics_tests vkm_physics)

# The library as a consumer builds it.
vkm_test_includes("vkm_physics: every include is its own, the standard library's, glm's or vkmLog's, or Tracy's in profile.h, and no public header includes a private one" ${PROJECT_NAME}
    ALLOW "glm/.*" "vkm_log/.*" "tracy/Tracy.hpp in profile.h"
)
vkm_test_consumer("vkm_physics: a consumer adds it after glm and vkm_log, and without either it stops and says which" ${PROJECT_NAME}
    REQUIRES glm vkm_log
)
vkm_test_calls("vkm_physics: with its profiler off it calls nothing of Tracy's, and with it on it does" ${PROJECT_NAME} "[Tt]racy"
    CALLED ${VKM_PHYSICS_PROFILER}
)
