# Graph-based nodal Newton–Noda iteration (N-NNI)

MATLAB code and logs for the paper

> C.-S. Liu, *A Graph-Based Nodal Newton–Noda Iteration for Computing Excited States of
> Nonlinear Schrödinger Equations*, submitted to SIAM Journal on Scientific Computing.

## Requirements

MATLAB R2022a (the version used for the paper), run with one computational thread
(`maxNumCompThreads(1)`, set by every driver).  The functions `graph` and `conncomp` of MATLAB are
used for the nodal partition.  The folder `octave_shim/` contains stand-ins for these two functions
and is added to the path only under GNU Octave; MATLAB never uses it.

## Run

From this folder, in MATLAB:

```matlab
run_loop_1d        % Tables 5.1-5.3
run_loop_2d        % Example 5.3, Figure 5.1, Table 5.5
run_loop_3d        % Table 5.4, Figure 5.2, Example 5.4 with Gamma = 10, 100
run_loop_revision  % Table 5.6 (about 15-25 minutes)
```

Each driver writes a log `nnni_loop_*.txt` and a file `nnni_loop_*.mat` in the current folder.
The logs used for the paper are included in this repository.  A single part of a driver can be
run with an option, for example `run_loop_2d(struct('parts','A'))`.

## Paper map

| Paper | Driver (part) | Log |
|---|---|---|
| Table 5.1 | `run_loop_1d` (R) | `nnni_loop_1d.txt` |
| Table 5.2 | `run_loop_1d` (C) | `nnni_loop_1d.txt` |
| Table 5.3 | `run_loop_1d` (H) | `nnni_loop_1d.txt` |
| Example 5.1, times for K = 1 (text) | `run_loop_1d` (T) | `nnni_loop_1d.txt` |
| Example 5.3 (results in the text), Figure 5.1 | `run_loop_2d` (G) | `nnni_loop_2d.txt`, `nodal_states_loop.pdf` |
| Table 5.4, Example 5.4 with Gamma = 10, 100 | `run_loop_3d` (A, C) | `nnni_loop_3d.txt` |
| Figure 5.2 | `run_loop_3d` (B) | `nnni_loop_3d.txt`, `nodal3d_loop.pdf` |
| Table 5.5, N-NNI columns | `run_loop_2d` (A) | `nnni_loop_2d.txt` |
| Table 5.5, Newton columns | `run_loop_2d` (P) | `nnni_loop_2d.txt` |
| Times after Table 5.5 (text) | `run_loop_2d` (A, P) | `nnni_loop_2d.txt` |
| Table 5.6, Gaussian columns | `run_loop_revision` (A, "summary A") | `nnni_loop_revision.txt` |
| Table 5.6, ring columns | `run_loop_revision` (C, "summary C") | `nnni_loop_revision.txt` |

In the logs, `out` is the number of outer iterations, `inn` the number of inner steps, and
"damped" denotes Newton's method with backtracking.

## Main functions

- `nnni_loop_solve` — Algorithm 3.2 (N-NNI): partition, interface potential, inner iteration,
  bordered Newton step, re-partition.
- `nnni_loop_partition` — Algorithm 2.1 (nodal partition from a vector).
- `nnni_loop_cutW` — interface potential on the sign-change edges.
- `nnni_inner_robin` — Algorithm 3.1 (subdomain NNI with block elimination).
- `nnni_loop_newton` — bordered Newton step with renormalization.
- `nnni_bnewton` — Newton's method and Newton's method with backtracking used for comparison.
- `nnni_match`, `nnni_rcount` — check of Definition 2.3 and count of nodal domains.

## Stopping rules

N-NNI and both Newton methods stop when eta < 1e-14 (eq. (5.1) of the paper) and the last
correction of lambda satisfies |dlambda| <= 1e-7 (1 + |lambda|), or when eta < 1e-16.  The inner
iteration stops when its residual is below 1e-12.  The Newton methods start from phi_K with the
Rayleigh quotient and take at most 80 steps; the backtracking halves the step while the norm of
the residual is not reduced by the factor 1 - t/2, with t >= 2^-10.
