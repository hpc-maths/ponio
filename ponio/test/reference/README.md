# Numerical references of the stabilized methods

This directory records what the existing implementations of the stabilized methods compute on a common set of autonomous test cases: every attempted step (time, step, acceptance, number of stages, calls to each operator, error estimate) and the final state.
A new implementation of a method is checked against these files: same attempts, steps equal to $10^{-10}$ in relative value, final states equal to $10^{-12}$ in relative value.

The data come from three sources:

| Source | Methods | Generator |
|---|---|---|
| `main` (`ponio/include` at 5e5cd13) | ROCK2, ROCK4, RKC2, RKL1, RKL2 | `gen_main.cpp` |
| PR #107 (`ponio/include` at 003e478) | PIROCK RD, DA and RDA | `gen_pr107.cpp` |
| PR #109 (`ponio/include` at 5804b93) | mRKC, mROCK2, RKC1 | `gen_pr109.cpp` |

## Contents

| File | Role |
|---|---|
| `data/<case>_<method>.json` | reference file of one run: its attempts and its final state |
| `reference_driver.hpp` | runs a method with `ponio::make_solver_range` and records its attempts, order check, command line of the generators |
| `run_data.hpp` | writer of the run files of the generators |
| `reference_cases.hpp`, `reference_cases_eigen.hpp` | the test cases (operators, initial states, spectral radii, Jacobians) |
| `main_runs.hpp` | the runs of `main` |
| `pirock_runs.hpp` | the runs of PIROCK (PR #107), built against PR #107 or against this checkout |
| `multirate_runs.hpp` | the runs of mRKC, mROCK2 and RKC1 (PR #109), built against PR #109 or against this checkout |
| `gen_main.cpp`, `gen_pr107.cpp`, `gen_pr109.cpp` | one generator per source |
| `gen_branch.cpp` | the runs of `pirock_runs.hpp` and `multirate_runs.hpp` with the methods of this checkout, compared with the files of PR #107 and PR #109 by `test_branch` |
| `generate.py` | builds and runs the generators, turns their run files into reference files, or checks the data |
| `reference_data.py` | reads run and reference files, writes reference files, compares a run with its reference |
| `test_reference.py` | the tests, run with pytest |

`pixi run reference_test` builds the tests, among them `gen_main` and `gen_branch` (CMake targets `reference_gen_main` and `reference_gen_branch`, the latter when Eigen is found), and runs `test_reference.py` with pytest:

- `test_files` and `test_file_is_well_formed` check that every expected file is present and well formed (steps that add up to $t_{end}$, fixed step runs without rejection, finite values);
- `test_main_runs` and `test_main` run `gen_main`, built from this checkout, and compare each run of `main` with its file;
- `test_branch_runs` and `test_branch` run `gen_branch`, built from this checkout, once per case, and compare each run of PIROCK with the file of PR #107 (cases, factories, steps, tolerances and Shampine variants of `pirock_runs.hpp`) and each run of mRKC, mROCK2 and RKC1 with the file of PR #109 (`multirate_runs.hpp`), under the same rules;
- `test_run_file_to_reference`, `test_non_finite_numbers_are_rejected` and `test_compare` check the conversion of a run file, the [file format](#file-format) and the comparison rules.

Without pixi, build the targets `reference_gen_main` and `reference_gen_branch`, then run `pytest ponio/test/reference`; set `PONIO_BUILD_DIR` if the build directory is not `build` at the root of the repository.

## Compare an implementation with a reference

A C++ program runs the implementation and writes its run files, then Python compares them with the reference files:

1. Write a generator like `gen_main.cpp`: a list of `ponio_reference::reference_run` (see `main_runs.hpp`) whose `execute` builds the implementation and calls `ponio_reference::run_method`, passed to `ponio_reference::generator_main`.
   With `--output <dir>`, the generator writes one run file `<case>_<method>.csv` per run in `<dir>`.
2. Compare each run file with its reference file:

   ```python
   import reference_data

   ok, description = reference_data.compare(
       reference_data.read_reference("ponio/test/reference/data/heat1d_rock2.json"),
       reference_data.read_run("<dir>/heat1d_rock2.csv"),
   )
   assert ok, description
   ```

`gen_main.cpp` and `test_main` do this for every run of `main`, `gen_branch.cpp` and `test_branch` for every run of PR #107 and PR #109.
The metadata of each file give everything needed to rebuild the run: problem, factory call, spectral radius, step or tolerances.

Rules of the comparison (`reference_data.compare`):

- the number of attempts, the acceptance, `n_stages`, every `n_eval_*` column and `n_jac_R` must be equal;
- each step must be equal to $10^{-10}$ in relative value, except the last attempt, whose step is compared relative to $t_{end} - t_0$: it is shortened to $t_{end} - t$, so it inherits the absolute rounding error of $t$, which is large relative to a short last step;
- each `err` must be equal to $10^{-8}$ relative to $\max(1, |err_{ref}|)$ (`err` is a normalized error estimate, 0 for a fixed step method; two builds of the same code differ by $7 \times 10^{-12}$ at most);
- the final state is compared relative to $\|u_{ref}\|_\infty$ and not to $\max(1, \|u_{ref}\|_\infty)$: the final state of `lin` is about $e^{-50}$, so a criterion with $\max(1, \cdot)$ would accept anything.

The times `t` are not compared: they are the sums of the steps.
The cases are autonomous, so no recorded value depends on the times at which a method evaluates its operators: a wrong stage time (the bugs fixed by PR #111 in ROCK4 and PR #124 in RKL1 and RKL2) matches every file. A rewritten method also needs a test on a non-autonomous problem, such as `stage_times::non_autonomous_as_autonomous`.

`n_stages` and `err` are the values of `info()` of the method, whose meaning depends on the source (see the metadata `n_stages` and `err` of each file).
A new implementation that defines them differently must map them before comparing.

## Regenerate the files

### Prerequisites

The generators compile against the source trees of the three C++ sources.
From the root of the main checkout:

```bash
git fetch upstream 'refs/pull/107/head:refs/remotes/pr/107' 'refs/pull/109/head:refs/remotes/pr/109'
git worktree add --detach worktree/ref-main 5e5cd13
git worktree add --detach worktree/ref-pr107 9ce257c
git worktree add --detach worktree/ref-pr109 5804b93
```

The data of `main` come from `worktree/ref-main`, not from the checkout, so that regenerating the files after a rewrite of the methods keeps the data of `main` as they are.
`generate.py` stops if `ponio/include` of a tree was last changed by another commit than 5e5cd13 (`main`), 003e478 (PR #107) or 5804b93 (PR #109), or if it has uncommitted changes.

You also need:

- a C++20 compiler (`c++` by default, `CXX` to change it) and Eigen, from the pixi environment of the repository (`pixi install`, then `eval "$(pixi shell-hook)"`);
- a Python 3 with SymPy, NumPy and Jinja2, from the same pixi environment: the driver uses `ponio::runge_kutta::rk_44`, so every source tree needs `butcher_methods.hpp`, and `generate.py` generates it with `ponio/code_generator.py` in each tree where it is missing, as CMake does.

`generate.py` finds these trees from the git layout; the environment variables listed by `generate.py --help` override every path.

### Generate

From the root of a checkout, in the pixi environment:

```bash
ponio/test/reference/generate.py
```

The script builds the generators in `build/reference` with `-std=c++20 -O2 -ffp-contract=off` and runs them; they write their run files in `build/reference/runs`.
It then removes the `*.json` files of `ponio/test/reference/data` and writes one reference file per run file.
It runs `gen_pr107` once per case (see [Behaviour of the sources](#behaviour-of-the-sources)).

### Check the files

```bash
ponio/test/reference/generate.py --output /tmp/run2          # a second run: every file must be identical
for f in ponio/test/reference/data/*.json; do cmp "$f" "/tmp/run2/$(basename "$f")"; done
ponio/test/reference/generate.py --check-order               # error against a fine solution, see Validation
ponio/test/reference/generate.py --check-fp                  # sensitivity to rounding, see Validation
pixi run reference_test                                      # the tests
```

## File format

A file is a JSON object with three members:

- `metadata`: an object that describes the run;
- `steps`: an object with one member per column, whose value is the array of the values of that column, one per attempt, in order;
- `final_state`: the array of the components of the final state.

```json
{
    "metadata": {
        "format": "ponio-stabilized-reference 3",
        "case": "heat1d",
        "method": "rock2",
        "t0": 0,
        "t_end": 0.1,
        "adaptive": false,
        "dt0": 0.0025
    },
    "steps": {
        "t": [
            0, 0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.0175
        ],
        "dt": [
            0.0025, 0.0025, 0.0025, 0.0025, 0.0025, 0.0025, 0.0025, 0.0025
        ],
        "accepted": [
            true, true, true, true, true, true, true, true
        ],
        "n_stages": [
            8, 8, 8, 8, 8, 8, 8, 8
        ]
    },
    "final_state": [
        0.018011047324275217, 0.03598002901296346, 0.05386497767676042, 0.07162412218933525
    ]
}
```

(an excerpt of `data/heat1d_rock2.json`: the file has more metadata, 40 attempts, the other columns and 64 components).

Every number is written in its shortest form that reads back exactly as a `double` (the `repr` of Python), and without a decimal point when it holds an integer.
`generate.py` puts up to 8 values of a column of `steps`, or 4 components of `final_state`, on a line.
`json.load` reads the files.

The metadata of a reference file:

| Entry | Type | Content |
|---|---|---|
| `format` | string | `ponio-stabilized-reference 3` |
| `case`, `method` | string | identifiers of the case and of the run, which name the file |
| `source`, `source_commit`, `generator` | string | source of the data, last commit that changed the library in the source tree, generator |
| `problem`, `state_type`, `factory` | string | the problem, the type of the state, the factory call that builds the method |
| `order` | number | order of the method |
| `t0`, `t_end`, `dt0` | number | time interval and first step |
| `adaptive` | boolean | `true` for an adaptive run |
| `abs_tol`, `rel_tol` | number | tolerances, for an adaptive run only |
| `spectral_radius` | string | how the spectral radius is computed, for the methods that take one (not RKC2, RKL1 and RKL2, whose number of stages is fixed) |
| `n_stages`, `err` | string | meaning of `n_stages` and `err` for this source |
| `l`, `alpha_beta`, `reaction_solver`, `shampine_trick`, `dimensioning`... | string | parameters specific to the method |

The columns of `steps`:

| Column | Type | Meaning |
|---|---|---|
| `t`, `dt` | number | time at the start of the attempt and step of the attempt |
| `accepted` | boolean | `true` for an accepted attempt |
| `n_stages` | integer | `info().number_of_stages` after the attempt |
| `n_eval_D`, `n_eval_R`, `n_eval_A` | integer | calls to the full diffusion, reaction and advection operators |
| `n_eval_fast`, `n_eval_slow` | integer | calls to the fast and slow operators of a multirate split |
| `err` | number | `info().error` after the attempt (0 for a fixed step method) |
| `n_jac_R` | integer | calls to the Jacobian of the reaction (cases with a reaction) |

The counters count the calls to the user functions, including the spectral radius estimation (power method of `lin`), and excluding values a method keeps from a previous attempt.
They can differ from `info().number_of_eval`, see [Behaviour of the sources](#behaviour-of-the-sources).

### Run files

A generator writes each run in a run file (`run_data.hpp`); `generate.py` turns it into a reference file, and the tests compare it with one.
A run file holds the same data in plain text:

- `# key = value`: one metadata entry, as text (`format = ponio-stabilized-run 1` first, `adaptive = 1` or `0`);
- `section steps`: the next line holds the comma-separated column names, each following line the numbers of one attempt (`accepted` is 1 or 0); `generate.py` turns them into one array per column;
- `section final_state`: the next line holds `u`, each following line one component of the final state.

Every number is written with `%.17g`, so it reads back exactly as a `double`.

## Stepping rule

`run_method` steps with `ponio::make_solver_range` of the source it is built against, so the last step and the time follow the rules of that source.
One increment of the iterator is one attempt:

1. An attempt starts at the time $t$ of the iterator with its step $\Delta t$. The solver shortens the step to $t_{end} - t$ when it reaches $t_{end}$: if $t + \Delta t(1 + 10^{-6}) \geq t_{end}$ (`ponio::detail::step_reaches`) in `main` and PR #107, if $t + \Delta t > t_{end}$ in PR #109.
2. An accepted attempt moves the time, a rejected one keeps it. In `main` and PR #107, the accepted attempt that reaches $t_{end}$ sets the time to $t_{end}$ exactly; in PR #109 the time is the $t + (t_{end} - t)$ of the method, which can be a few ulps away, and the driver takes a time within $4\varepsilon |t_{end}|$ of $t_{end}$ as the end.
3. The time is the compensated sum of the steps in `main` (PR #122) and the plain sum in PR #107 and PR #109.
4. An adaptive method proposes the next step; a fixed step method keeps its step.

The iterator does not show the step given to the method, so the driver deduces it: $t_{end} - t$ for the attempt that ends on $t_{end}$, $\Delta t$ otherwise.
It stops with an error on a rejected attempt that could reach $t_{end}$, whose step it cannot tell, and on an accepted attempt whose step differs from the one given to the method by more than $10^{-10}$ in relative value plus 4 ulps of $t$ (a method that shortens its step internally, as ROCK2 above 200 stages); no reference run does either.
A generator names a run that stops with an error, and goes on with the other runs.
On the last attempt, the second check needs a solver that keeps the time of a step shortened by the method (PR #123): the solvers of PR #107 and PR #109 set the time to $t_{end}$ anyway, so the driver cannot see it there.

## Cases

All problems are autonomous.

| Case | Problem | State | $t$ |
|---|---|---|---|
| `lin` | $\dot u = -50u$, $u(0) = 1$ | `double` | $[0, 1]$ |
| `heat1d` | $\partial_t u = \partial_{xx} u$ on $(0, 1)$, 64 interior nodes, centered differences, homogeneous Dirichlet, $u_0 = \sin(\pi x)$ | `std::valarray<double>` | $[0, 0.1]$ |
| `nagumo_rd` | $\partial_t u = d\,\partial_{xx} u + k u^2(1 - u)$ on $[-1, 1]$, 64 nodes, homogeneous Neumann, $d = 1$, $k = 50$, travelling front at $x_0 = -0.5$ | `Eigen::VectorXd`, Jacobian `Eigen::SparseMatrix<double>` | $[0, 0.2]$ |
| `advdiff_da` | $\partial_t u + a\,\partial_x u = \nu\,\partial_{xx} u$ on periodic $[0, 1)$, 64 cells, $a = 1$, $\nu = 0.1$, upwind advection, $u_0 = 1 + \sin(2\pi x) + \frac12\cos(4\pi x)$ | `std::valarray<double>` | $[0, 0.5]$ |
| `bruss_rda` | Brusselator with advection on periodic $[0, 1)$, 32 cells, $A = 1.3$, $B = 1$, reaction scaled by $\mu = 20$, $\nu = 0.2$, velocities $1$ and $-0.5$, upwind advection | `Eigen::VectorXd` $(u_0, v_0, u_1, v_1, \dots)$, Jacobian `Eigen::SparseMatrix<double>` | $[0, 0.5]$ |
| `heat_multirate` | $\partial_t u = \partial_{xx} u$ on $(-5, 5)$ from the fundamental solution at $t = 10^{-2}$; finite volumes, 80 cells of width 0.05 on each side of $(-1, 1)$, 160 cells of width 0.0125 inside, zero flux at the ends; fast operator: faces that touch a fine cell, slow operator: the other faces; $\rho_F = 4/h_f^2$, $\rho_S = 4/h_c^2$ | `std::valarray<double>` | $[10^{-2}, 0.2]$ |

Spectral radii: the power method of `rock.hpp` for `lin`, the constant $4\nu/\Delta x^2$ (Gershgorin bound) for the other cases.

`heat_multirate` takes the domain and initial state of `heat_single_rate.cpp` and the time window and fast/slow partition of `heat_multirate.cpp` (both in PR #109).
On the window $[10^{-3}, 0.5]$ of `heat_single_rate.cpp`, the initial spike is barely resolved, and the stiff modes it excites, which RKC1 and ROCK2 damp weakly, leave an error of order one at the step of the reference.

## Runs

Fixed step runs keep the step `dt`; adaptive runs start from `dt0 = 1e-3` with `abs_tol = rel_tol = tol` unless stated.
`eig` is a constant spectral radius estimator; `shampine` is a `shampine_trick<Eigen::VectorXd>` passed as an lvalue, see [Behaviour of the sources](#behaviour-of-the-sources).

| Case | Method | Source | Factory | Step or tolerance | Attempts | `n_stages` |
|---|---|---|---|---|---|---|
| `lin` | `rock2` | main | `rock2()` | dt 0.1 | 10 | 4 |
| `lin` | `rock4` | main | `rock4()` | dt 0.1 | 10 | 6 |
| `lin` | `rkc2_s10` | main | `explicit_rkc2<10>()` | dt 0.1 | 10 | 10 |
| `lin` | `rkl1_s10`, `rkl1_s5` | main | `explicit_rkl1<10>()`, `explicit_rkl1<5>()` | dt 0.1 | 10 | 10, 5 |
| `lin` | `rkl2_s10`, `rkl2_s5` | main | `explicit_rkl2<10>()`, `explicit_rkl2<5>()` | dt 0.1 | 10 | 10, 5 |
| `lin` | `rock2_embedded` | main | `rock2<true>()` | dt0 0.01, rel_tol 1e-3, abs_tol 1e-30 | 848 (3 rejected) | 3 |
| `lin` | `rock4_embedded` | main | `rock4<true>()` | dt0 0.01, rel_tol 1e-3, abs_tol 1e-30 | 80 | 5 |
| `heat1d` | `rock2` | main | `rock2( eig )` | dt 0.0025 | 40 | 8 |
| `heat1d` | `rock4` | main | `rock4( eig )` | dt 0.00125 | 80 | 9 |
| `heat1d` | `rkc2_s10` | main | `explicit_rkc2<10>()` | dt 0.1/30 | 30 | 10 |
| `heat1d` | `rkl1_s10`, `rkl1_s5` | main | `explicit_rkl1<10>()`, `explicit_rkl1<5>()` | dt 0.1/20, 0.1/70 | 20, 70 | 10, 5 |
| `heat1d` | `rkl2_s10`, `rkl2_s5` | main | `explicit_rkl2<10>()`, `explicit_rkl2<5>()` | dt 0.1/40, 0.1/160 | 40, 160 | 10, 5 |
| `heat1d` | `rock2_embedded` | main | `rock2<true>( eig )` | tol 1e-6 | 279 (2 rejected) | 3–5 |
| `nagumo_rd` | `pirock`, `pirock_b0` | #107 | `pirock<1>( eig )`, `pirock_b0( eig )` (identical data) | dt 0.01 | 20 | 14 |
| `nagumo_rd` | `pirock_a1` | #107 | `pirock_a1( eig )` | dt 0.01 | 20 | 13 |
| `nagumo_rd` | `pirock_b0_shampine`, `pirock_a1_shampine` | #107 | `pirock<1, false>( beta_0<double>(), eig, shampine )`, `pirock<2, false>( alpha_fixed<double>( 1. ), eig, shampine )` | dt 0.01 | 20 | 14, 13 |
| `nagumo_rd` | `pirock_b0_embedded`, `pirock_a1_embedded` | #107 | `pirock<1, true>( beta_0<double>(), eig, shampine )`, `pirock<2, true>( alpha_fixed<double>( 1. ), eig, shampine )` | tol 1e-5 | 161, 173 (1 rejected each) | 8–9, 9 |
| `advdiff_da` | `pirock_DA`, `pirock_DA_b0` | #107 | `pirock_DA<1>( eig )`, `pirock_DA_b0( eig )` (identical data) | dt 0.01 | 50 | 11 |
| `advdiff_da` | `pirock_DA_a1` | #107 | `pirock_DA_a1( eig )` | dt 0.01 | 50 | 10 |
| `advdiff_da` | `pirock_DA_b0_embedded`, `pirock_DA_a1_embedded` | #107 | `pirock_DA<1, true>( beta_0<double>(), eig )`, `pirock_DA<2, true>( alpha_fixed<double>( 1. ), eig )` | tol 1e-5 | 170, 181 | 8–10, 9–10 |
| `bruss_rda` | `pirock_RDA`, `pirock_RDA_b0` | #107 | `pirock_RDA<1>( eig )`, `pirock_RDA_b0( eig )` (identical data) | dt 0.02 | 25 | 13 |
| `bruss_rda` | `pirock_RDA_a1` | #107 | `pirock_RDA_a1( eig )` | dt 0.02 | 25 | 12 |
| `bruss_rda` | `pirock_RDA_b0_shampine`, `pirock_RDA_a1_shampine` | #107 | `pirock_RDA<1, false>( beta_0<double>(), eig, shampine )`, `pirock_RDA<2, false>( alpha_fixed<double>( 1. ), eig, shampine )` | dt 0.02 | 25 | 13, 12 |
| `bruss_rda` | `pirock_RDA_b0_embedded`, `pirock_RDA_a1_embedded` | #107 | `pirock_RDA<1, true>( beta_0<double>(), eig, shampine )`, `pirock_RDA<2, true>( alpha_fixed<double>( 1. ), eig, shampine )` | tol 1e-5 | 123, 111 (1 rejected each) | 10–18, 11–16 |
| `heat_multirate` | `mrkc` | #109 | `mrkc( rho_fast, rho_slow )` | dt 0.0095 | 20 | 3 |
| `heat_multirate` | `mrock2` | #109 | `mrock2( rho_fast, rho_slow )` | dt 0.0095 | 20 | 6 |
| `heat_multirate` | `mrkc_embedded` | #109 | `mrkc<true>( rho_fast, rho_slow )` | tol 1e-4 | 91 (5 rejected) | 2–3 |
| `heat_multirate` | `mrock2_embedded` | #109 | `mrock2<true>( rho_fast, rho_slow )` | tol 1e-4 | 70 (1 rejected) | 3–6 |
| `heat_multirate` | `rkc1` | #109 | `rkc1( eig )` on the whole operator, $\rho = \rho_F$ | dt 0.0095 | 20 | 12 |

`pirock`, `pirock_DA` and `pirock_RDA` with a single argument build $\ell = 1$ with $\beta = 0$, so they give the same data as the `_b0` factories; both files are kept because both factories are public.

## Cases not generated

| Case and method | Reason |
|---|---|
| RKC2, RKL1, RKL2, embedded | `main` has no embedded variant of these methods (`is_embedded = false`). |
| ROCK4 embedded on `heat1d` | The high modes of $\sin(\pi x)$ only hold round-off errors, which the finishing procedure of ROCK4 amplifies by about $(\rho\Delta t)^4$; the error estimate is driven by them at every tolerance tried ($10^{-6}$ to $10^{-10}$). Two builds of the same code (with and without fused multiply-add) then differ by up to $10^{-3}$ on the steps. `lin_rock4_embedded` covers the embedded ROCK4. |
| ROCK2 and ROCK4 on `heat1d` at their stability limit | Same amplification on fixed steps: with $\Delta t = 0.01$ ($\rho\Delta t = 169$), two builds differ by $4 \times 10^{-12}$ (ROCK2) and $2 \times 10^{-9}$ (ROCK4). The runs use $\Delta t = 0.0025$ and $0.00125$ (8 and 9 stages). |
| PIROCK embedded without Shampine's trick | In PR #107 the embedded RD and RDA variants compute the reaction error only with Shampine's trick; `pirock<l, true>` needs a Shampine caller. |
| PIROCK DA with Shampine's trick | DA has no reaction, so no Shampine's trick. |
| PIROCK RD and RDA on a `std::valarray` or scalar state | The implicit stages of PR #107 need `linear_algebra` for the Jacobian type, and Shampine's trick a `shampine_trick` for the state type: the only non-samurai ones are Eigen types (and `double` without Shampine's trick). |
| samurai states | Out of scope: the cases use plain C++ state types. |

## Validation

### Determinism

Two successive runs of `generate.py` give byte-identical files (`cmp` on the 41 files).

### Order

`generate.py --check-order` runs every case again with steps halved from `dt` (fixed step) or tolerances divided by 10 (adaptive), and measures the relative error at $t_{end}$ against a fine solution: the exact solution for `lin` and `heat1d`, `ponio::runge_kutta::rk_44` (classical RK4) with 20 000 to 40 000 steps otherwise, through `ponio::solve` of the source. Its distance to the same computation with half as many steps is $4.8 \times 10^{-15}$ (`bruss_rda`) to $4.7 \times 10^{-13}$ (`nagumo_rd`): the solvers of PR #107 and PR #109 sum the time steps without compensation, so the shortened last step carries the rounding of $t$ (PR #122).
A fixed step run is consistent when the slope between the last two levels whose error is 10 times above round-off ($100\,\varepsilon$ per attempt) and above the accuracy of the fine solution exceeds the announced order minus 0.35, so that rounding cannot move the level that gives the verdict; an adaptive run when its error decreases by at least a factor 2 per decade of tolerance.
A run with fewer than two levels above this floor is reported as not checked, and fails the check.
All 41 runs are consistent:

| Case | Error at the reference step | Last slope |
|---|---|---|
| `lin` | $10^{16}$ to $10^{21}$ relative to $e^{-50}$ ($\lambda\Delta t = 5$ is far from the asymptotic regime) | 2.000 (ROCK2, RKC2, RKL2), 4.009 (ROCK4), 0.995 (RKL1) |
| `heat1d` | $4.5 \times 10^{-5}$ (ROCK2), $4.5 \times 10^{-11}$ (ROCK4), $7.5 \times 10^{-5}$ (RKC2), $1.3 \times 10^{-2}$ and $3.7 \times 10^{-3}$ (RKL1), $3.6 \times 10^{-5}$ and $2.7 \times 10^{-6}$ (RKL2) | 2.001, 3.804, 2.001, 1.001, 1.000, 2.001, 2.000 |
| `nagumo_rd` | $2.3$ to $5.1 \times 10^{-3}$ | 1.991 to 2.004 |
| `advdiff_da` | $1.3$ to $2.2 \times 10^{-4}$ | 2.002 to 2.003 |
| `bruss_rda` | $6.6 \times 10^{-7}$ to $4.4 \times 10^{-6}$ | 1.987 to 2.008 |
| `heat_multirate` | $1.1 \times 10^{-2}$ (mRKC), $1.9 \times 10^{-3}$ (mROCK2), $1.5 \times 10^{-2}$ (RKC1) | 0.980, 1.995, 0.965 |

At their reference tolerance, the adaptive runs end with relative errors from $4.5 \times 10^{-7}$ (`heat1d`, ROCK2) to $2.3 \times 10^{-3}$ (`heat_multirate`, mRKC), and $2 \times 10^{-2}$ to $5 \times 10^{-2}$ on `lin` (relative tolerance $10^{-3}$ over 50 e-folds).
The error decreases by a factor 3 (mRKC) to 10 per decade of tolerance.
### Sensitivity to rounding

`generate.py --check-fp` builds the C++ generators again with `-O3 -ffp-contract=fast` (fused multiply-add on aarch64, other rounding) and compares their output with the files under the comparison rules above.
Every run passes: the largest step gap is $4.6 \times 10^{-12}$ (`heat_multirate_mrkc_embedded`) and the largest final-state gap $3.2 \times 10^{-13}$ (`heat1d_rock4`).
A new implementation that only reorders operations should therefore stay within the criteria; if it does not, run `--check-fp` first to tell a real difference from rounding.
The check only measures something where `-ffp-contract=fast` emits fused multiply-adds: on x86-64 without `-march`, the two builds can give the same bits and every gap is 0.

## Behaviour of the sources

The generators only call the public API of each source, but some behaviours shape how they do it:

- **Shampine's trick of PR #107 cannot be copied.** `ponio::shampine_trick::shampine_trick<Eigen::VectorXd>` holds an `Eigen::SparseLU`, which is neither copyable nor movable (Eigen 3.4 and 5). Passed as an lvalue, it makes PIROCK keep a reference to it, and that PIROCK can be copied: `pirock_runs.hpp` keeps one object for the whole process (`shampine()`), which every PIROCK of PR #107 with Shampine's trick refers to; in this checkout the object only turns Shampine's trick on, and the reaction solver held by each method applies the filter with its own factorization.
- **The sparse solver of PR #107 is global.** `linear_algebra<Eigen::SparseMatrix<double>>` keeps its `SparseLU` and its "pattern analyzed" flag in static storage, so problems with different sparsity patterns cannot share a process: `gen_pr107` runs one case per process, and so does `gen_branch`, which shares its runs.
- **`info().number_of_eval` can differ from the calls.** The embedded ROCK2 of `main` adds one evaluation that it does not make (`rock.hpp`, `_info.number_of_eval += 1` in the embedded branch); mROCK2 of PR #109 derives its counts from it (40 fast and 4 slow calls reported for 30 and 3). The files count the calls themselves.
- **The solvers differ between the sources.** PR #109 predates the last-step rule of `main` (PR #112), PR #107 and PR #109 predate the compensated sum of the time steps (PR #122). The driver uses the solver of each source, so the files record what `ponio::make_solver_range` of that source does.
- **The reaction stages of PR #107 keep the last reaction value of the Newton iteration.** `pirock_newton` returns the iterate after the last correction without evaluating $F_R$ on it, and PIROCK uses the value of the previous iterate. The difference is of the order of the last correction (below $10^{-10}$ in mean absolute value), which is not negligible against $10^{-12}$: an implementation must keep this rule to match.
