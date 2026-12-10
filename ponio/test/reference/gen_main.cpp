// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// Generator of the reference data of the methods of `main`: ROCK2, ROCK4, RKC2, RKL1, RKL2.
// Build it against the `ponio/include` of `main` (see README.md).

#include "main_runs.hpp"
#include "reference_driver.hpp"

int
main( int argc, char** argv )
{
    return ponio_reference::generator_main( argc,
        argv,
        "main",
        "ponio/test/reference/gen_main.cpp",
        ponio_reference::main_runs::cases(),
        ponio_reference::main_runs::runs() );
}
