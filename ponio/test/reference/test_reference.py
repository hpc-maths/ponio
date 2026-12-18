# Copyright 2022 PONIO TEAM. All rights reserved.
# Use of this source code is governed by a BSD-style
# license that can be found in the LICENSE file.

"""Tests of the numerical references of the stabilized methods (see README.md), run with `pixi run reference_test`.

`test_main` runs the generator of the methods of `main`, and `test_branch` the generator of PIROCK on the cases of PR #107 and of
mRKC, mROCK2 and RKC1 on the case of PR #109, both built by CMake with the tests (`pixi run build_test`), in the build directory given by the environment variable
PONIO_BUILD_DIR (default: build at the root of the repository).
"""

import json
import math
import os
import pathlib
import subprocess

import pytest

import reference_data

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "data"
BUILD = pathlib.Path(os.environ.get("PONIO_BUILD_DIR", HERE.parents[2] / "build"))

STEP_COLUMNS = ("t", "dt", "accepted", "n_stages", "n_eval_D", "n_eval_R", "n_eval_A", "n_eval_fast", "n_eval_slow", "err")

MAIN_METHODS = ("rock2", "rock4", "rkc2_s10", "rkl1_s10", "rkl1_s5", "rkl2_s10", "rkl2_s5", "rock2_embedded")
RUNS = {
    "lin": MAIN_METHODS + ("rock4_embedded",),
    "heat1d": MAIN_METHODS,
    "nagumo_rd": ("pirock", "pirock_a1", "pirock_b0", "pirock_b0_shampine", "pirock_a1_shampine", "pirock_b0_embedded",
                  "pirock_a1_embedded"),
    "advdiff_da": ("pirock_DA", "pirock_DA_a1", "pirock_DA_b0", "pirock_DA_b0_embedded", "pirock_DA_a1_embedded"),
    "bruss_rda": ("pirock_RDA", "pirock_RDA_a1", "pirock_RDA_b0", "pirock_RDA_b0_shampine", "pirock_RDA_a1_shampine",
                  "pirock_RDA_b0_embedded", "pirock_RDA_a1_embedded"),
    "heat_multirate": ("mrkc", "mrock2", "mrkc_embedded", "mrock2_embedded", "rkc1"),
}
EXPECTED = sorted(f"{case}_{method}" for case, methods in RUNS.items() for method in methods)
# the runs of gen_main.cpp, which the tests run again
MAIN_RUNS = sorted(name for name in EXPECTED if name.startswith(("lin_", "heat1d_")))
# the runs of PIROCK of PR #107 and of the multirate methods of PR #109, one case per process (static sparse LU of PR #107, kept
# by gen_branch for the same runs)
BRANCH_CASES = ("nagumo_rd", "advdiff_da", "bruss_rda", "heat_multirate")
BRANCH_RUNS = sorted(name for name in EXPECTED if name.startswith(tuple(f"{case}_" for case in BRANCH_CASES)))


def close(a, b):
    return abs(a - b) <= 1e-12 * max(1.0, abs(b))


def test_files():
    # every file written by generate.py, and no other
    assert sorted(path.stem for path in DATA.glob("*.json")) == EXPECTED


@pytest.mark.parametrize("name", EXPECTED)
def test_file_is_well_formed(name):
    reference = reference_data.read_reference(DATA / f"{name}.json")
    assert list(reference) == ["metadata", "steps", "final_state"]

    metadata = reference["metadata"]
    assert metadata["format"] == reference_data.REFERENCE_FORMAT
    assert name == f"{metadata['case']}_{metadata['method']}"
    for key in ("source", "source_commit", "factory", "order", "t0", "t_end", "adaptive", "dt0", "n_stages", "err"):
        assert key in metadata
    assert isinstance(metadata["adaptive"], bool)

    step = reference["steps"]
    assert set(STEP_COLUMNS) <= set(step)
    n_attempts = len(step["t"])
    assert n_attempts > 0
    for column, values in step.items():
        assert len(values) == n_attempts, f"column {column} of {len(values)} values instead of {n_attempts}"
        if column in reference_data.BOOLEAN_COLUMNS:
            assert all(isinstance(x, bool) for x in values)
        elif column in reference_data.INTEGER_COLUMNS:
            assert all(isinstance(x, int) and not isinstance(x, bool) and x >= 0 for x in values)
        else:
            assert all(isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) for x in values)

    # the accepted attempts add up to t_end, a fixed step run has no rejection, the last attempt is accepted
    t = metadata["t0"]
    for k in range(n_attempts):
        assert close(step["t"][k], t), f"attempt {k} starts at {step['t'][k]} instead of {t}"
        assert metadata["adaptive"] or step["accepted"][k]
        # a step of a few 1e-16 is an artifact of a plain sum of the steps (PR #109): no implementation should have to match it
        assert step["dt"][k] > 1e-12 * (metadata["t_end"] - metadata["t0"])
        assert step["n_stages"][k] >= 1
        if step["accepted"][k]:
            t = step["t"][k] + step["dt"][k]
    assert step["accepted"][-1]
    assert close(t, metadata["t_end"])

    assert reference["final_state"]
    assert all(math.isfinite(x) for x in reference["final_state"])


def generator(name):
    """Path of a generator built from this checkout."""
    candidates = [BUILD / "ponio" / "test" / "reference" / f"{name}{suffix}" for suffix in ("", ".exe")]
    path = next((path for path in candidates if path.exists()), None)
    if path is None:
        pytest.fail(f"no {name} in {candidates[0].parent}: build the tests with `pixi run build_test`, or set PONIO_BUILD_DIR")
    return path


@pytest.fixture(scope="module")
def main_runs(tmp_path_factory):
    """Directory of the run files written by gen_main, built from this checkout."""
    output = tmp_path_factory.mktemp("main_runs")
    subprocess.run([generator("gen_main"), "--output", output], check=True, stdout=subprocess.DEVNULL)
    return output


@pytest.fixture(scope="module")
def branch_runs(tmp_path_factory):
    """Directory of the run files written by gen_branch, built from this checkout: one process per case."""
    output = tmp_path_factory.mktemp("branch_runs")
    for case in BRANCH_CASES:
        subprocess.run([generator("gen_branch"), "--case", case, "--output", output], check=True, stdout=subprocess.DEVNULL)
    return output


def test_main_runs(main_runs):
    assert sorted(path.stem for path in main_runs.glob("*.csv")) == MAIN_RUNS


@pytest.mark.parametrize("name", MAIN_RUNS)
def test_main(main_runs, name):
    # run again the methods of main and compare each attempt and the final state with the reference
    ok, description = reference_data.compare(
        reference_data.read_reference(DATA / f"{name}.json"), reference_data.read_run(main_runs / f"{name}.csv")
    )
    assert ok, description


def test_branch_runs(branch_runs):
    assert sorted(path.stem for path in branch_runs.glob("*.csv")) == BRANCH_RUNS


@pytest.mark.parametrize("name", BRANCH_RUNS)
def test_branch(branch_runs, name):
    """PIROCK and the multirate methods of this checkout against the data of PR #107 and PR #109: same runs, same tolerances and
    same counters as test_main."""
    ok, description = reference_data.compare(
        reference_data.read_reference(DATA / f"{name}.json"), reference_data.read_run(branch_runs / f"{name}.csv")
    )
    assert ok, description


RUN_FILE = """# format = ponio-stabilized-run 1
# case = x
# method = y
# text = quote " backslash \\ tab \t, and = signs
# order = 2
# t_end = 0.10000000000000001
# adaptive = 1
section steps
t,dt,accepted,n_stages
0,0.125,1,3
0.125,0.125,1,3
0.25,0.125,1,3
0.375,0.25,0,5
0.375,0.125,1,3
0.5,0.125,1,3
0.625,0.125,1,3
0.75,0.125,1,3
0.875,0.125,1,3
1,-0,1,3
section final_state
u
1
-0
0.33333333333333331
1e-300
1.7976931348623157e+308
-2.5000000000000001e-17
0.30000000000000004
"""


def test_run_file_to_reference(tmp_path):
    (tmp_path / "x_y.csv").write_text(RUN_FILE, encoding="utf-8")
    reference = reference_data.to_reference(reference_data.read_run(tmp_path / "x_y.csv"))

    # the layout: typed metadata, one array per column of steps with up to 8 values on a line, up to 4 components of the
    # final state on a line
    text = reference_data.dumps(reference)
    assert text == """{
    "metadata": {
        "format": "ponio-stabilized-reference 3",
        "case": "x",
        "method": "y",
        "text": "quote \\" backslash \\\\ tab \\t, and = signs",
        "order": 2,
        "t_end": 0.1,
        "adaptive": true
    },
    "steps": {
        "t": [
            0, 0.125, 0.25, 0.375, 0.375, 0.5, 0.625, 0.75,
            0.875, 1
        ],
        "dt": [
            0.125, 0.125, 0.125, 0.25, 0.125, 0.125, 0.125, 0.125,
            0.125, -0.0
        ],
        "accepted": [
            true, true, true, false, true, true, true, true,
            true, true
        ],
        "n_stages": [
            3, 3, 3, 5, 3, 3, 3, 3,
            3, 3
        ]
    },
    "final_state": [
        1, -0.0, 0.3333333333333333, 1e-300,
        1.7976931348623157e+308, -2.5e-17, 0.30000000000000004
    ]
}
"""

    # every number reads back exactly, with the sign of zero
    back = json.loads(text)
    assert back["metadata"] == reference["metadata"]
    assert back["steps"] == reference["steps"]
    assert all(isinstance(x, bool) for x in back["steps"]["accepted"])
    assert all(isinstance(x, int) and not isinstance(x, bool) for x in back["steps"]["n_stages"])
    assert back["final_state"] == [1.0, -0.0, 1 / 3, 1e-300, 1.7976931348623157e308, -2.5e-17, 0.1 + 0.2]
    assert math.copysign(1.0, back["final_state"][1]) < 0
    assert math.copysign(1.0, back["steps"]["dt"][-1]) < 0


def test_integers_are_written_without_decimal_point():
    assert reference_data.json_number(3.0) == "3"
    assert reference_data.json_number(-3.0) == "-3"
    assert reference_data.json_number(-0.0) == "-0.0"


def test_non_finite_numbers_are_rejected():
    with pytest.raises(ValueError):
        reference_data.json_number(math.nan)
    with pytest.raises(ValueError):
        reference_data.json_number(math.inf)


def test_compare():
    reference = {
        "metadata": {"t0": 0, "t_end": 1},
        "steps": {"t": [0, 0.5], "dt": [0.5, 0.5], "accepted": [True, True], "n_stages": [3, 3], "err": [0.5, 0.25]},
        "final_state": [1.0, -2.0],
    }

    def run(dt, n_stages, state, accepted=(True, True), err=(0.5, 0.25)):
        t = [0.0, 0.5][: len(dt)]
        steps = {"t": t, "dt": dt, "accepted": list(accepted)[: len(dt)], "n_stages": n_stages, "err": list(err)[: len(dt)]}
        return {"metadata": {}, "steps": steps, "final_state": state}

    assert reference_data.compare(reference, run([0.5, 0.5], [3, 3], [1.0, -2.0]))[0]
    # a step within 1e-10, a final state within 1e-12 relative to its maximum norm
    assert reference_data.compare(reference, run([0.5 + 4e-11, 0.5], [3, 3], [1.0 + 1e-12, -2.0]))[0]
    assert not reference_data.compare(reference, run([0.5 + 1e-10, 0.5], [3, 3], [1.0, -2.0]))[0]
    assert not reference_data.compare(reference, run([0.5, 0.5], [3, 3], [1.0 + 3e-12, -2.0]))[0]
    assert not reference_data.compare(reference, run([0.5, 0.5], [4, 3], [1.0, -2.0]))[0]
    assert not reference_data.compare(reference, run([0.5, 0.5], [3, 3], [1.0, -2.0], accepted=(False, True)))[0]
    assert not reference_data.compare(reference, run([0.5], [3], [1.0, -2.0]))[0]
    # an error estimate within 1e-8 relative to max(1, |err|)
    assert reference_data.compare(reference, run([0.5, 0.5], [3, 3], [1.0, -2.0], err=(0.5 + 5e-9, 0.25)))[0]
    assert not reference_data.compare(reference, run([0.5, 0.5], [3, 3], [1.0, -2.0], err=(0.5 + 2e-8, 0.25)))[0]
    # a NaN fails every comparison, wherever it is
    assert not reference_data.compare(reference, run([0.5, 0.5], [3, 3], [1.0, math.nan]))[0]
    assert not reference_data.compare(reference, run([0.5, math.nan], [3, 3], [1.0, -2.0]))[0]


def test_run_file_with_empty_value(tmp_path):
    # a value keeps its spaces, and can be empty (`gen_main --source-commit ''`)
    (tmp_path / "x_y.csv").write_text(RUN_FILE.replace("# case = x\n", "# case = x\n# source_commit = \n# padded =  a  \n"),
                                      encoding="utf-8")
    metadata = reference_data.read_run(tmp_path / "x_y.csv")["metadata"]
    assert metadata["source_commit"] == ""
    assert metadata["padded"] == " a  "
