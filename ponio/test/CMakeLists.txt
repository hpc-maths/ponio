find_package(doctest)

add_executable(ponio_tests main.cpp)
target_link_libraries(ponio_tests ponio doctest::doctest)
# generator of the references of the methods of main, run again by the reference tests (ponio/test/reference, pytest)
add_executable(reference_gen_main reference/gen_main.cpp)
target_link_libraries(reference_gen_main ponio)
# build/ponio/test/reference/gen_main with every generator: `$<0:>` removes the configuration directory of a
# multi-configuration generator (Visual Studio, Ninja Multi-Config)
set_target_properties(reference_gen_main PROPERTIES OUTPUT_NAME gen_main RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/reference/$<0:>")

if(BUILD_SAMURAI_TESTS)
    # samurai::samurai links PETSc (found with pkg-config) when SAMURAI_WITH_PETSC is set
    set(SAMURAI_WITH_PETSC ON)
    find_package(samurai CONFIG REQUIRED)

    target_compile_definitions(ponio_tests PRIVATE BUILD_SAMURAI_TESTS)
    target_link_libraries(ponio_tests samurai::samurai)
endif()
