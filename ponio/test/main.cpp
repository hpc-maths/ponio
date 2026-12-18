// Copyright 2022 PONIO TEAM. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "detail.hxx"                 // IWYU pragma: keep
#include "expressions.hxx"            // IWYU pragma: keep
#include "iteration_info.hxx"         // IWYU pragma: keep
#include "linear_algebra.hxx"         // IWYU pragma: keep
#include "multirate.hxx"              // IWYU pragma: keep
#include "newton.hxx"                 // IWYU pragma: keep
#include "observer.hxx"               // IWYU pragma: keep
#include "pirock.hxx"                 // IWYU pragma: keep
#include "problem.hxx"                // IWYU pragma: keep
#include "reaction_solver.hxx"        // IWYU pragma: keep
#include "rock.hxx"                   // IWYU pragma: keep
#include "solver.hxx"                 // IWYU pragma: keep
#include "stabilized.hxx"             // IWYU pragma: keep
#include "stabilized_controllers.hxx" // IWYU pragma: keep
#include "stage_times.hxx"            // IWYU pragma: keep
#include "test_order.hxx"             // IWYU pragma: keep
#include "workspace.hxx"              // IWYU pragma: keep

#ifdef BUILD_SAMURAI_TESTS
#include "test_samurai.hxx" // IWYU pragma: keep
#endif
