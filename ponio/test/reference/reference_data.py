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
REFERENCE_FORMAT = "ponio-stabilized-reference 2"

# metadata entries written as numbers or booleans in a reference file; the others are strings
NUMBER_KEYS = ("order", "t0", "t_end", "dt0", "abs_tol", "rel_tol")
BOOLEAN_KEYS = ("adaptive",)

# columns of the steps table that must be equal in a run and its reference
MATCHING_COLUMNS = ("accepted", "n_stages", "n_eval_D", "n_eval_R", "n_eval_A", "n_eval_fast", "n_eval_slow", "n_jac_R")

DT_TOLERANCE = 1e-10
STATE_TOLERANCE = 1e-12

# rows of steps, or components of the final state, on a line of a reference file
PER_LINE = 4


def read_run(path):
    """Read a run file into a dict with the members metadata (strings), steps and final_state."""
    metadata, sections, current, expecting_header = {}, {}, None, False
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                key, value = line[1:].strip().split(" = ", 1)
                metadata[key] = value
            elif line.startswith("section "):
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
        "steps": {"columns": columns, "rows": rows},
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
    if x.is_integer() and abs(x) < 2**53 and math.copysign(1.0, x) > 0:
        return str(int(x))
    return repr(x)


def json_value(value):
    """JSON literal of a metadata value."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return json_number(value)
    return json.dumps(value)


def dumps(reference):
    """JSON text of a reference file, with up to PER_LINE rows of steps or components of the final state on a line."""

    def items(values, indent):
        lines = [", ".join(values[i : i + PER_LINE]) for i in range(0, len(values), PER_LINE)]
        return "\n" + ",\n".join(indent + line for line in lines) + "\n" if lines else ""

    metadata = ",\n".join(f"        {json.dumps(key)}: {json_value(value)}" for key, value in reference["metadata"].items())
    columns = ", ".join(json.dumps(column) for column in reference["steps"]["columns"])
    rows = ["[" + ", ".join(map(json_number, row)) + "]" for row in reference["steps"]["rows"]]
    state = [json_number(x) for x in reference["final_state"]]
    return (
        "{\n"
        f'    "metadata": {{\n{metadata}\n    }},\n'
        '    "steps": {\n'
        f'        "columns": [{columns}],\n'
        f'        "rows": [{items(rows, " " * 12)}        ]\n'
        "    },\n"
        f'    "final_state": [{items(state, " " * 8)}    ]\n'
        "}\n"
    )


def write_reference(path, reference):
    """Write a reference file."""
    pathlib.Path(path).write_text(dumps(reference), encoding="utf-8")


def read_reference(path):
    """Read a reference file into a dict with the members metadata, steps and final_state."""
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def compare(reference, run):
    """Compare a run with its reference; return (ok, description).

    The attempts must be as many, with the same acceptance, number of stages and number of calls to each user
    function, and steps equal to DT_TOLERANCE in relative value (relative to t_end - t0 for the last attempt, which is
    shortened to end on t_end). The final states must agree to STATE_TOLERANCE relative to the maximum norm of the
    reference state.
    """
    columns, ref_rows = reference["steps"]["columns"], reference["steps"]["rows"]
    rows = run["steps"]["rows"]
    if run["steps"]["columns"] != columns:
        return False, f"columns {run['steps']['columns']} instead of {columns}"
    if len(rows) != len(ref_rows):
        return False, f"{len(rows)} attempts instead of {len(ref_rows)}"

    matching = [i for i, column in enumerate(columns) if column in MATCHING_COLUMNS]
    i_dt = columns.index("dt")
    span = abs(reference["metadata"]["t_end"] - reference["metadata"]["t0"])
    max_gap = 0.0
    for k, (ref_row, row) in enumerate(zip(ref_rows, rows)):
        for i in matching:
            if row[i] != ref_row[i]:
                return False, f"attempt {k}: {columns[i]} = {row[i]:g} instead of {ref_row[i]:g}"
        # the last attempt is shortened to t_end - t: its step inherits the absolute rounding error of t
        scale = span if k + 1 == len(ref_rows) else abs(ref_row[i_dt])
        gap = abs(row[i_dt] - ref_row[i_dt]) / scale
        if gap > DT_TOLERANCE:
            return False, f"attempt {k}: dt = {row[i_dt]!r} instead of {ref_row[i_dt]!r}"
        max_gap = max(max_gap, gap)

    u_ref, u = reference["final_state"], run["final_state"]
    if len(u) != len(u_ref):
        return False, f"final state of size {len(u)} instead of {len(u_ref)}"
    norm = max(abs(x) for x in u_ref)
    distance = max(abs(x - y) for x, y in zip(u, u_ref)) / norm

    ok = distance <= STATE_TOLERANCE
    return ok, f"attempts {len(ref_rows):5d}  max dt gap {max_gap:8.1e}  final state {distance:8.1e}"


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
