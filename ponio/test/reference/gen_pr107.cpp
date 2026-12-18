// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// Generator of the reference data of PIROCK as rewritten by PR #107: variants RD, DA and RDA (runs in pirock_runs.hpp).
// Build it against the `ponio/include` of PR #107 (see README.md). It only calls the public factories of the PR, and runs one case
// per process.

#include <vector>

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
        cases::bruss_rda::description() };

    std::vector<reference_run> all_runs;
    for ( auto* runs : { &nagumo_runs, &advdiff_runs, &bruss_runs } )
    {
        auto const r = runs();
        all_runs.insert( all_runs.end(), r.begin(), r.end() );
    }

    return generator_main( argc, argv, "pr107", "ponio/test/reference/gen_pr107.cpp", all_cases, all_runs, 1 );
}
