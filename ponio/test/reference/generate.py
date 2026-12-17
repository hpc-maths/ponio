#!/usr/bin/env python3
# Copyright 2022 PONIO TEAM. All rights reserved.
# Use of this source code is governed by a BSD-style
# license that can be found in the LICENSE file.

"""Regenerate the numerical references of the stabilized methods (see README.md).

The C++ generators write one run file per run in <build>/runs; each one becomes a reference file of the data directory.
Each source tree needs ponio/runge_kutta/butcher_methods.hpp, which CMake generates: generate.py runs
ponio/code_generator.py of the tree where it is missing (SymPy, NumPy and Jinja2, from the pixi environment).

Environment, with defaults that follow the layout of the worktrees of the refactoring:
  PONIO_REF_MAIN   detached worktree of main, for ROCK2, ROCK4, RKC2, RKL1, RKL2 (default: <main checkout>/worktree/ref-main)
  PONIO_REF_PR107  detached worktree of PR #107 (default: <main checkout>/worktree/ref-pr107)
  PONIO_REF_PR109  detached worktree of PR #109 (default: <main checkout>/worktree/ref-pr109)
  EIGEN_PREFIX     prefix whose include/ directory holds eigen3/ (default: $CONDA_PREFIX, the pixi environment)
  CXX              C++20 compiler (default: c++)
  PONIO_REF_BUILD  directory of the generator executables (default: <this checkout>/build/reference)
"""

import argparse
import os
import pathlib
import shutil
import subprocess
import sys

import reference_data

HERE = pathlib.Path(__file__).resolve().parent

# -ffp-contract=off: no fused multiply-add, so that the data depend less on the target
CXX_FLAGS = ["-std=c++20", "-O2", "-ffp-contract=off", "-DNDEBUG"]
# --check-fp: other rounding and fused multiply-add
CXX_FLAGS_FP = ["-std=c++20", "-O3", "-ffp-contract=fast", "-DNDEBUG"]

# PR #107 keeps its sparse LU solver in static storage: one case per process
PR107_CASES = ("nagumo_rd", "advdiff_da", "bruss_rda")

# last commit that changed ponio/include in each source tree: the data come from these commits, and a rewrite of the methods
# cannot replace the data of main with its own output
EXPECTED_INCLUDE_COMMITS = {"gen_main": "da85343", "gen_pr107": "003e478", "gen_pr109": "5804b93"}

# include directories of the compiler: -isystem on one of them breaks the #include_next of libstdc++
DEFAULT_INCLUDE_DIRS = (pathlib.Path("/usr/include"), pathlib.Path("/usr/local/include"))


def git(tree, *args):
    """Output of a git command run in `tree`."""
    return subprocess.run(["git", "-C", str(tree), *args], check=True, capture_output=True, text=True).stdout.strip()


def include_commit(tree):
    """Last commit that changed the library in `tree`, on 7 characters whatever core.abbrev: identifies the source of the data."""
    return git(tree, "log", "-1", "--format=%H", "--", "ponio/include")[:7]


def check_source_trees(trees):
    """Messages for the source trees whose library is not the one of the data: another commit, or uncommitted changes."""
    messages = []
    for name, tree in trees.items():
        if include_commit(tree) != EXPECTED_INCLUDE_COMMITS[name]:
            messages.append(f"{tree}: ponio/include at {include_commit(tree)} instead of {EXPECTED_INCLUDE_COMMITS[name]} (see README.md)")
        if git(tree, "status", "--porcelain", "--", "ponio/include"):
            messages.append(f"{tree}: uncommitted changes in ponio/include")
    return messages


def source_trees():
    """Source tree of each generator, from the environment or the git layout."""
    main_checkout = pathlib.Path(git(HERE, "rev-parse", "--path-format=absolute", "--git-common-dir")).parent
    return {
        "gen_main": pathlib.Path(os.environ.get("PONIO_REF_MAIN", main_checkout / "worktree" / "ref-main")),
        "gen_pr107": pathlib.Path(os.environ.get("PONIO_REF_PR107", main_checkout / "worktree" / "ref-pr107")),
        "gen_pr109": pathlib.Path(os.environ.get("PONIO_REF_PR109", main_checkout / "worktree" / "ref-pr109")),
    }


def generate_butcher_methods(tree):
    """Generate ponio/runge_kutta/butcher_methods.hpp in `tree` if it is missing, with the command CMake runs."""
    header = tree / "ponio" / "include" / "ponio" / "runge_kutta" / "butcher_methods.hpp"
    if header.exists():
        return
    print(f"generating {header}", flush=True)
    subprocess.run(
        [sys.executable, str(tree / "ponio" / "code_generator.py"), *sorted(map(str, (tree / "database").glob("*.json"))),
         "-o", str(header), "--Ndigit=36", "--offline"],
        check=True,
        stdout=subprocess.DEVNULL,
    )


def compile_generators(trees, build, flags):
    """Build the three generators in `build`."""
    cxx = os.environ.get("CXX", "c++")
    eigen_include = pathlib.Path(os.environ.get("EIGEN_PREFIX", os.environ.get("CONDA_PREFIX", "/usr"))) / "include"
    eigen_flags = [] if eigen_include.resolve() in DEFAULT_INCLUDE_DIRS else ["-isystem", str(eigen_include)]
    build.mkdir(parents=True, exist_ok=True)
    for name, tree in trees.items():
        generate_butcher_methods(tree)
        print(f"building {name} against {tree} ({git(tree, 'rev-parse', '--short', 'HEAD')})", flush=True)
        subprocess.run(
            [cxx, *flags, f"-I{tree / 'ponio' / 'include'}", *eigen_flags, str(HERE / f"{name}.cpp"), "-o", str(build / name)],
            check=True,
        )


def generator_calls(trees, build):
    """Each process to run: (source tree, command line without the mode arguments)."""
    yield trees["gen_main"], [build / "gen_main"]
    for case in PR107_CASES:
        yield trees["gen_pr107"], [build / "gen_pr107", "--case", case]
    yield trees["gen_pr109"], [build / "gen_pr109"]


def write_runs(trees, build, quiet=False):
    """Run the generators, which write their run files in a new directory <build>/runs; return that directory."""
    runs = build / "runs"
    shutil.rmtree(runs, ignore_errors=True)
    runs.mkdir()
    for tree, command in generator_calls(trees, build):
        subprocess.run(
            [*command, "--output", runs, "--source-commit", include_commit(tree)],
            check=True,
            stdout=subprocess.DEVNULL if quiet else None,
        )
    return runs


def check_order(trees, build):
    """Print the order check of every run; 0 if all of them are consistent."""
    status = 0
    for _, command in generator_calls(trees, build):
        if subprocess.run([*command, "--check-order"]).returncode != 0:
            status = 1
    return status


def main():
    parser = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        epilog="\n".join(__doc__.splitlines()[2:]),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--output", type=pathlib.Path, default=HERE / "data",
                        help="where to write the files (default: ponio/test/reference/data); its *.json files are removed first")
    check = parser.add_mutually_exclusive_group()
    check.add_argument("--check-order", action="store_true",
                       help="write nothing, print the order check of every run instead")
    check.add_argument("--check-fp", action="store_true",
                       help="write nothing in the data directory: build the generators again with -O3 -ffp-contract=fast "
                            "(other rounding, fused multiply-add) and compare their runs with the data")
    arguments = parser.parse_args()

    checkout = pathlib.Path(git(HERE, "rev-parse", "--show-toplevel"))
    trees = source_trees()
    for tree in trees.values():
        if not (tree / "ponio" / "include").is_dir():
            print(f"missing source tree {tree} (see README.md)", file=sys.stderr)
            return 1
    messages = check_source_trees(trees)
    if messages:
        print("\n".join(messages), file=sys.stderr)
        return 1

    build = pathlib.Path(os.environ.get("PONIO_REF_BUILD", checkout / "build" / "reference"))

    try:
        if arguments.check_fp:
            build = build / "fp"
            compile_generators(trees, build, CXX_FLAGS_FP)
            return reference_data.compare_directories(arguments.output, write_runs(trees, build, quiet=True))

        compile_generators(trees, build, CXX_FLAGS)
        if arguments.check_order:
            return check_order(trees, build)

        runs = write_runs(trees, build)
        # every reference file is built before the data directory is touched, so that an error leaves it as it was
        texts = {run.stem: reference_data.dumps(reference_data.to_reference(reference_data.read_run(run)))
                 for run in sorted(runs.glob("*.csv"))}
        output = arguments.output.resolve()
        output.mkdir(parents=True, exist_ok=True)
        for path in output.glob("*.json"):
            path.unlink()
        for name, text in texts.items():
            (output / f"{name}.json").write_text(text, encoding="utf-8")
        return 0
    except subprocess.CalledProcessError as error:
        print(f"command failed with status {error.returncode}: {' '.join(map(str, error.cmd))}", file=sys.stderr)
        return 1
    except ValueError as error:
        print(f"invalid run file: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
