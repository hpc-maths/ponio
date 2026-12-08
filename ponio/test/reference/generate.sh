#!/usr/bin/env bash
# Regenerates the numerical references of the stabilized methods (see README.md).
#
# usage: ponio/test/reference/generate.sh [--output <dir>] [--check-order | --check-fp]
#
#   --output <dir>   where to write the files (default: ponio/test/reference/data); its *.json files are removed first
#   --check-order    write nothing, print the order check of every run instead
#   --check-fp       write nothing in the data directory: build the C++ generators again with -O3 -ffp-contract=fast
#                    (other rounding, fused multiply-add) and compare their output with the data (compare_data.py)
#
# Environment, with defaults that follow the layout of the worktrees of the refactoring:
#   PONIO_REF_MAIN     tree whose ponio/include provides ROCK2, ROCK4, RKC2, RKL1, RKL2 (default: this checkout)
#   PONIO_REF_PR107    detached worktree of PR #107 (default: <main checkout>/worktree/ref-pr107)
#   PONIO_REF_PR109    detached worktree of PR #109 (default: <main checkout>/worktree/ref-pr109)
#   EIGEN_PREFIX       prefix whose include/ directory holds eigen3/ (default: $CONDA_PREFIX, the pixi environment)
#   CXX                C++20 compiler (default: c++)
#   PYTHON             Python 3, for compare_data.py (default: python3)
#   PONIO_REF_BUILD    directory of the generator executables (default: <this checkout>/build/reference)
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
checkout="$(git -C "$here" rev-parse --show-toplevel)"
main_checkout="$(dirname "$(git -C "$here" rev-parse --path-format=absolute --git-common-dir)")"

main_tree="${PONIO_REF_MAIN:-$checkout}"
pr107_tree="${PONIO_REF_PR107:-$main_checkout/worktree/ref-pr107}"
pr109_tree="${PONIO_REF_PR109:-$main_checkout/worktree/ref-pr109}"
eigen_prefix="${EIGEN_PREFIX:-${CONDA_PREFIX:-/usr}}"
cxx="${CXX:-c++}"
python="${PYTHON:-python3}"
build="${PONIO_REF_BUILD:-$checkout/build/reference}"

output="$here/data"
check_order=0
check_fp=0
while [ $# -gt 0 ]; do
    case "$1" in
        --output)
            output="$2"
            shift 2
            ;;
        --check-order)
            check_order=1
            shift
            ;;
        --check-fp)
            check_fp=1
            shift
            ;;
        *)
            echo "unknown argument $1" >&2
            exit 2
            ;;
    esac
done

for tree in "$main_tree" "$pr107_tree" "$pr109_tree"; do
    if [ ! -d "$tree/ponio/include" ]; then
        echo "missing source tree $tree (see README.md)" >&2
        exit 1
    fi
done

# last commit that changed the library in a tree: identifies the source of the data
include_commit() {
    git -C "$1" log -1 --format=%h -- ponio/include
}

# -ffp-contract=off: no fused multiply-add, so that the data depend less on the target
cxx_flags=(-std=c++20 -O2 -ffp-contract=off -DNDEBUG)

compile() {
    local name="$1" tree="$2"
    echo "building $name against $tree ($(git -C "$tree" rev-parse --short HEAD))"
    "$cxx" "${cxx_flags[@]}" -I"$tree/ponio/include" -isystem "$eigen_prefix/include" "$here/$name.cpp" -o "$build/$name"
}

# writes the files of the three C++ generators built in $build into $1
run_cxx() {
    "$build/gen_main" --output "$1" --source-commit "$(include_commit "$main_tree")"
    # PR #107 keeps its sparse LU solver in static storage: one case per process
    for c in nagumo_rd advdiff_da bruss_rda; do
        "$build/gen_pr107" --output "$1" --source-commit "$(include_commit "$pr107_tree")" --case "$c"
    done
    "$build/gen_pr109" --output "$1" --source-commit "$(include_commit "$pr109_tree")"
}

if [ "$check_fp" -eq 1 ]; then
    cxx_flags=(-std=c++20 -O3 -ffp-contract=fast -DNDEBUG)
    build="$build/fp"
    fp_output="$build/data"
fi

mkdir -p "$build"
compile gen_main "$main_tree"
compile gen_pr107 "$pr107_tree"
compile gen_pr109 "$pr109_tree"

if [ "$check_fp" -eq 1 ]; then
    rm -rf "$fp_output"
    mkdir -p "$fp_output"
    run_cxx "$fp_output" > /dev/null
    exec "$python" "$here/compare_data.py" "$output" "$fp_output"
fi

if [ "$check_order" -eq 1 ]; then
    status=0
    "$build/gen_main" --check-order || status=1
    # PR #107 keeps its sparse LU solver in static storage: one case per process
    for c in nagumo_rd advdiff_da bruss_rda; do
        "$build/gen_pr107" --check-order --case "$c" || status=1
    done
    "$build/gen_pr109" --check-order || status=1
    exit "$status"
fi

mkdir -p "$output"
output="$(cd "$output" && pwd)"
rm -f "$output"/*.json

run_cxx "$output"
