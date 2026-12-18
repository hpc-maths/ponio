find_package(doctest)

add_executable(ponio_tests main.cpp)
# the reentrance test of the reaction solvers runs two methods in two threads
find_package(Threads REQUIRED)
target_link_libraries(ponio_tests ponio doctest::doctest Threads::Threads)
# generator of the references of the methods of main, run again by the reference tests (ponio/test/reference, pytest)
add_executable(reference_gen_main reference/gen_main.cpp)
target_link_libraries(reference_gen_main ponio)
# build/ponio/test/reference/gen_main with every generator: `$<0:>` removes the configuration directory of a
# multi-configuration generator (Visual Studio, Ninja Multi-Config)
set_target_properties(reference_gen_main PROPERTIES OUTPUT_NAME gen_main RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/reference/$<0:>")

# the tests of the Eigen linear algebra are built only when Eigen is found
find_package(Eigen3 QUIET NO_MODULE)
if(Eigen3_FOUND)
    target_compile_definitions(ponio_tests PRIVATE PONIO_TESTS_WITH_EIGEN)
    target_link_libraries(ponio_tests Eigen3::Eigen)

    # generator of the runs of PIROCK on the cases of the references of PR #107, compared with them by the reference tests
    add_executable(reference_gen_branch reference/gen_branch.cpp)
    target_link_libraries(reference_gen_branch ponio Eigen3::Eigen)
    set_target_properties(reference_gen_branch PROPERTIES OUTPUT_NAME gen_branch RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/reference/$<0:>")
else()
    message(STATUS "Eigen3 not found: the tests of the Eigen linear algebra are not built")
endif()

if(BUILD_SAMURAI_TESTS)
    # samurai::samurai links PETSc (found with pkg-config) when SAMURAI_WITH_PETSC is set
    set(SAMURAI_WITH_PETSC ON)
    find_package(samurai CONFIG REQUIRED)

    target_compile_definitions(ponio_tests PRIVATE BUILD_SAMURAI_TESTS)
    target_link_libraries(ponio_tests samurai::samurai)
endif()
