# Copyright 2022 PONIO TEAM. All rights reserved.
# Use of this source code is governed by a BSD-style
# license that can be found in the LICENSE file.

"""Read, write and compare the numerical references of the stabilized methods (see README.md).

A run file (`<case>_<method>.csv`) records one run of a method; the C++ generators write it (`run_data.hpp`).
A reference file (`data/<case>_<method>.json`) holds the same run with typed metadata; `generate.py` writes it from
the run file. Every function of this module uses the standard library only.
"""

import json
import math
import pathlib

RUN_FORMAT = "ponio-stabilized-run 1"
REFERENCE_FORMAT = "ponio-stabilized-reference 3"

# metadata entries written as numbers or booleans in a reference file; the others are strings
NUMBER_KEYS = ("order", "t0", "t_end", "dt0", "abs_tol", "rel_tol")
BOOLEAN_KEYS = ("adaptive",)

# columns of steps that hold booleans or integers; the others hold numbers
BOOLEAN_COLUMNS = ("accepted",)
INTEGER_COLUMNS = ("n_stages", "n_eval_D", "n_eval_R", "n_eval_A", "n_eval_fast", "n_eval_slow", "n_jac_R")

# columns of steps that must be equal in a run and its reference
MATCHING_COLUMNS = BOOLEAN_COLUMNS + INTEGER_COLUMNS

DT_TOLERANCE = 1e-10
STATE_TOLERANCE = 1e-12
# err is a normalized error estimate, of order 1 for an adaptive method and 0 for a fixed step method
ERR_TOLERANCE = 1e-8

# values of a column of steps, or components of the final state, on a line of a reference file
STEPS_PER_LINE = 8
STATE_PER_LINE = 4


def typed_column(column, values):
    """Values of a column of steps with the type of the column: booleans, integers or numbers."""
    if column in BOOLEAN_COLUMNS:
        return [bool(x) for x in values]
    if column in INTEGER_COLUMNS:
        return [int(x) for x in values]
    return values


def read_run(path):
    """Read a run file into a dict with the members metadata (strings), steps (one list per column) and final_state."""
    metadata, sections, current, expecting_header = {}, {}, None, False
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("# "):
                # a value keeps its spaces, and can be empty
                key, _, value = line[2:].partition(" = ")
                metadata[key] = value
                continue
            line = line.strip()
            if not line:
                continue
            if line.startswith("section "):
                current = line[len("section ") :]
                sections[current] = [None, []]
                expecting_header = True
            elif expecting_header:
                sections[current][0] = line.split(",")
                expecting_header = False
            else:
                sections[current][1].append([float(x) for x in line.split(",")])
    if metadata.get("format") != RUN_FORMAT:
        raise ValueError(f"{path}: not a run file of format {RUN_FORMAT!r}")
    columns, rows = sections["steps"]
    return {
        "metadata": metadata,
        "steps": {column: typed_column(column, [row[i] for row in rows]) for i, column in enumerate(columns)},
        "final_state": [row[0] for row in sections["final_state"][1]],
    }


def to_reference(run):
    """Content of the reference file of a run: the same data, with typed metadata."""
    metadata = {"format": REFERENCE_FORMAT}
    for key, value in run["metadata"].items():
        if key == "format":
            continue
        if key in NUMBER_KEYS:
            metadata[key] = float(value)
        elif key in BOOLEAN_KEYS:
            metadata[key] = value == "1"
        else:
            metadata[key] = value
    return {"metadata": metadata, "steps": run["steps"], "final_state": run["final_state"]}


def json_number(x):
    """JSON literal of a number: an integer when it holds one exactly, otherwise the shortest exact decimal form."""
    if isinstance(x, bool):
        raise TypeError("a boolean is not a number")
    x = float(x)
    if not math.isfinite(x):
        raise ValueError(f"JSON cannot represent {x}")
    # -0.0 keeps its sign, so it is not written as the integer 0
    if x.is_integer() and abs(x) < 2**53 and not (x == 0 and math.copysign(1.0, x) < 0):
        return str(int(x))
    return repr(x)


def json_value(value):
    """JSON literal of a metadata value or of a value of steps."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return json_number(value)
    return json.dumps(value)


def dumps(reference):
    """JSON text of a reference file, with up to STEPS_PER_LINE values of a column of steps, or STATE_PER_LINE components
    of the final state, on a line."""

    def items(values, per_line, indent):
        lines = [", ".join(values[i : i + per_line]) for i in range(0, len(values), per_line)]
        return "\n" + ",\n".join(indent + line for line in lines) + "\n" if lines else ""

    metadata = ",\n".join(f"        {json.dumps(key)}: {json_value(value)}" for key, value in reference["metadata"].items())
    steps = ",\n".join(
        f'        {json.dumps(column)}: [{items([json_value(x) for x in values], STEPS_PER_LINE, " " * 12)}        ]'
        for column, values in reference["steps"].items()
    )
    state = [json_number(x) for x in reference["final_state"]]
    return (
        "{\n"
        f'    "metadata": {{\n{metadata}\n    }},\n'
        f'    "steps": {{\n{steps}\n    }},\n'
        f'    "final_state": [{items(state, STATE_PER_LINE, " " * 8)}    ]\n'
        "}\n"
    )


def read_reference(path):
    """Read a reference file into a dict with the members metadata, steps and final_state."""
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def compare(reference, run):
    """Compare a run with its reference; return (ok, description).

    The attempts must be as many, with the same acceptance, number of stages and number of calls to each user
    function, and steps equal to DT_TOLERANCE in relative value (relative to t_end - t0 for the last attempt, which is
    shortened to end on t_end), and errors `err` equal to ERR_TOLERANCE relative to max(1, |err|). The final states must
    agree to STATE_TOLERANCE relative to the maximum norm of the reference state. A run with a value that is not finite
    never agrees: a comparison with NaN is false.
    """
    ref_steps, steps = reference["steps"], run["steps"]
    if list(steps) != list(ref_steps):
        return False, f"columns {list(steps)} instead of {list(ref_steps)}"
    for name, values in [*steps.items(), ("final_state", run["final_state"])]:
        if not all(math.isfinite(x) for x in values):
            return False, f"{name} has a value that is not finite"
    n_attempts = len(ref_steps["dt"])
    if len(steps["dt"]) != n_attempts:
        return False, f"{len(steps['dt'])} attempts instead of {n_attempts}"

    for column in ref_steps:
        if column in MATCHING_COLUMNS:
            for k, (ref_value, value) in enumerate(zip(ref_steps[column], steps[column])):
                if value != ref_value:
                    return False, f"attempt {k}: {column} = {value!r} instead of {ref_value!r}"

    span = abs(reference["metadata"]["t_end"] - reference["metadata"]["t0"])
    max_gap = 0.0
    for k, (ref_dt, dt) in enumerate(zip(ref_steps["dt"], steps["dt"])):
        # the last attempt is shortened to t_end - t: its step inherits the absolute rounding error of t
        scale = span if k + 1 == n_attempts else abs(ref_dt)
        gap = abs(dt - ref_dt) / scale
        if gap > DT_TOLERANCE:
            return False, f"attempt {k}: dt = {dt!r} instead of {ref_dt!r}"
        max_gap = max(max_gap, gap)

    max_err_gap = 0.0
    for k, (ref_err, err) in enumerate(zip(ref_steps["err"], steps["err"])):
        err_gap = abs(err - ref_err) / max(1.0, abs(ref_err))
        if err_gap > ERR_TOLERANCE:
            return False, f"attempt {k}: err = {err!r} instead of {ref_err!r}"
        max_err_gap = max(max_err_gap, err_gap)

    u_ref, u = reference["final_state"], run["final_state"]
    if len(u) != len(u_ref):
        return False, f"final state of size {len(u)} instead of {len(u_ref)}"
    norm = max(abs(x) for x in u_ref)
    distance = max(abs(x - y) for x, y in zip(u, u_ref)) / norm

    ok = distance <= STATE_TOLERANCE
    return ok, f"attempts {n_attempts:5d}  max dt gap {max_gap:8.1e}  max err gap {max_err_gap:8.1e}  final state {distance:8.1e}"


def compare_directories(reference_dir, run_dir):
    """Compare every run file of `run_dir` with its reference file; print one line per run, return 0 if all agree."""
    reference_dir, run_dir = pathlib.Path(reference_dir), pathlib.Path(run_dir)
    all_ok = True
    for path in sorted(run_dir.glob("*.csv")):
        reference = reference_dir / f"{path.stem}.json"
        if not reference.exists():
            print(f"{path.stem:40s} MISSING in {reference_dir}")
            all_ok = False
            continue
        ok, description = compare(read_reference(reference), read_run(path))
        all_ok = all_ok and ok
        print(f"{path.stem:40s} {'OK  ' if ok else 'FAIL'} {description}")
    print("comparison: " + ("all runs within the tolerances" if all_ok else "SOME RUNS DIFFER"))
    return 0 if all_ok else 1
