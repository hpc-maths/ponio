// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// Generator of the runs of the stabilized methods of this checkout on the cases, factories and parameters of the reference data
// of PR #107 (PIROCK, runs in pirock_runs.hpp) and of PR #109 (mRKC, mROCK2 and RKC1, runs in multirate_runs.hpp):
// test_reference.py compares them with the data. Built by CMake with the tests, it runs one case per process, as gen_pr107.

#include <vector>

#include "multirate_runs.hpp"
#include "pirock_runs.hpp"
#include "reference_cases.hpp"
#include "reference_driver.hpp"

int
main( int argc, char** argv )
{
    using namespace ponio_reference;
    using namespace ponio_reference::pirock_runs;

    std::vector<reference_case> const all_cases = { cases::nagumo_rd::description(),
        cases::advdiff_da::description(),
        cases::bruss_rda::description(),
        cases::heat_multirate::description() };

    std::vector<reference_run> all_runs;
    for ( auto* runs : { &nagumo_runs, &advdiff_runs, &bruss_runs, &multirate_runs::heat_multirate_runs } )
    {
        auto const r = runs();
        all_runs.insert( all_runs.end(), r.begin(), r.end() );
    }

    return generator_main( argc, argv, "branch", "ponio/test/reference/gen_branch.cpp", all_cases, all_runs, 1 );
}
