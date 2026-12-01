find_package(doctest)

add_executable(ponio_tests main.cpp)
target_link_libraries(ponio_tests ponio doctest::doctest)

if(BUILD_SAMURAI_TESTS)
    # samurai::samurai links PETSc (found with pkg-config) when SAMURAI_WITH_PETSC is set
    set(SAMURAI_WITH_PETSC ON)
    find_package(samurai CONFIG REQUIRED)

    target_compile_definitions(ponio_tests PRIVATE BUILD_SAMURAI_TESTS)
    target_link_libraries(ponio_tests samurai::samurai)
endif()
