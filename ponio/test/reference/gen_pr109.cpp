// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// Generator of the reference data of the multirate methods of PR #109: mRKC, mROCK2, and the single rate RKC1 of the same PR
// (runs in multirate_runs.hpp). Build it against the `ponio/include` of PR #109 (see README.md). It only calls the public factories
// of the PR.

#include "multirate_runs.hpp"
#include "reference_cases.hpp"
#include "reference_driver.hpp"

int
main( int argc, char** argv )
{
    using namespace ponio_reference;
    using c = cases::heat_multirate;

    return generator_main( argc,
        argv,
        "pr109",
        "ponio/test/reference/gen_pr109.cpp",
        { c::description() },
        multirate_runs::heat_multirate_runs() );
}
