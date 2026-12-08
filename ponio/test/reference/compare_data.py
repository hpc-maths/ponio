"""Compare two directories of reference files with the criteria of the stabilized-method refactoring.

usage: python3 compare_data.py <reference directory> <candidate directory>

For every run file of the candidate directory, the attempts must match those of the file of the same
name in the reference directory: same number, same acceptance, number of stages and number of calls
to each user function, steps equal to 1e-10 in relative value (relative to t_end - t0 for the last
attempt, which is shortened to end on t_end). The final states must agree to 1e-12 relative to the
maximum norm of the reference state. Prints one line per file and exits with 1 if a file fails.
"""

import json
import pathlib
import sys

DT_TOLERANCE = 1e-10
STATE_TOLERANCE = 1e-12
MATCHING_COLUMNS = ("accepted", "n_stages")


def read(path):
    """Read a reference file: a dict with the members metadata, steps and final_state."""
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def compare(reference_path, candidate_path):
    """Return (ok, description) for one pair of run files."""
    ref = read(reference_path)
    cand = read(candidate_path)
    columns, ref_rows = ref["steps"]["columns"], ref["steps"]["rows"]
    cand_rows = cand["steps"]["rows"]
    if cand["steps"]["columns"] != columns:
        return False, "different columns"
    if len(ref_rows) != len(cand_rows):
        return False, f"{len(cand_rows)} attempts instead of {len(ref_rows)}"

    matching = [i for i, c in enumerate(columns) if c in MATCHING_COLUMNS or c.startswith("n_eval_") or c == "n_jac_R"]
    i_dt = columns.index("dt")
    span = abs(ref["metadata"]["t_end"] - ref["metadata"]["t0"])
    max_gap = 0.0
    for k, (r, c) in enumerate(zip(ref_rows, cand_rows)):
        for i in matching:
            if r[i] != c[i]:
                return False, f"attempt {k}: {columns[i]} = {c[i]:g} instead of {r[i]:g}"
        scale = span if k + 1 == len(ref_rows) else abs(r[i_dt])
        max_gap = max(max_gap, abs(c[i_dt] - r[i_dt]) / scale)

    u_ref = ref["final_state"]
    u = cand["final_state"]
    if len(u) != len(u_ref):
        return False, "final states of different sizes"
    norm = max(abs(x) for x in u_ref)
    distance = max(abs(x - y) for x, y in zip(u, u_ref)) / norm

    ok = max_gap <= DT_TOLERANCE and distance <= STATE_TOLERANCE
    return ok, f"attempts {len(ref_rows):5d}  max dt gap {max_gap:8.1e}  final state {distance:8.1e}"


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    reference_dir, candidate_dir = map(pathlib.Path, sys.argv[1:])
    all_ok = True
    for candidate in sorted(candidate_dir.glob("*.json")):
        reference = reference_dir / candidate.name
        if not reference.exists():
            print(f"{candidate.name:45s} MISSING in {reference_dir}")
            all_ok = False
            continue
        ok, description = compare(reference, candidate)
        all_ok = all_ok and ok
        print(f"{candidate.name:45s} {'OK  ' if ok else 'FAIL'} {description}")
    print("comparison: " + ("all files within the tolerances" if all_ok else "SOME FILES DIFFER"))
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
