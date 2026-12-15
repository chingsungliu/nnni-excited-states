# Graph-based nodal Newton–Noda iteration (N-NNI)

MATLAB code and logs for the paper

> C.-S. Liu, *A Graph-Based Nodal Newton–Noda Iteration for Computing Excited States of
> Nonlinear Schrödinger Equations*, submitted to Journal of Computational Physics.

## Requirements

MATLAB R2022a (the version used for the paper), run with one computational thread
(`maxNumCompThreads(1)`, set by every driver).  The functions `graph` and `conncomp` of MATLAB are
used for the nodal partition.  The folder `octave_shim/` contains stand-ins for these two functions
and is added to the path only under GNU Octave; MATLAB never uses it.

## Run

From this folder, in MATLAB:

```matlab
run_loop_1d        % Tables 1-2 and the results for K up to 100 in Section 5.1
run_loop_2d        % Example 5.3, Table 4
run_loop_3d        % Table 3, Example 5.4 with Gamma = 10, 100
run_loop_revision  % Table 5 (about 15-25 minutes)
```

The folder `jcp_figures/` holds the drivers for Figures 2-5.  They use the unchanged solver files of
this folder, with the same set-up and parameters as the drivers above, and only save more output or
change the layout of a figure.  From `jcp_figures/`, in MATLAB:

```matlab
run_loop_figs                       % data of Figures 2 and 3 (run_loop_figs.mat)
run_loop_2d_jcp(struct('parts','G','log','run_loop_2d_jcp_G.txt'))   % Figure 4 (nodal_states_jcp.pdf)
run_loop_3d_jcp(struct('parts','B'))   % Figure 5 (nodal3d_jcp.pdf)
```

Figures 2 and 3 are then drawn by `python3 plot_jcp_figs.py` (numpy, scipy, matplotlib).  The figure files and `run_loop_figs.mat`
(9.5 MB) are not stored in this repository; the commands above write them.

Each driver writes a log `nnni_loop_*.txt` and a file `nnni_loop_*.mat` in the current folder.
The logs used for the paper are included in this repository.  A single part of a driver can be
run with an option, for example `run_loop_2d(struct('parts','A'))`.

## Paper map

| Paper | Driver (part) | Log |
|---|---|---|
| Table 1 | `run_loop_1d` (R) | `nnni_loop_1d.txt` |
| Figure 2 | `jcp_figures/run_loop_figs`, `plot_jcp_figs.py` | `jcp_figures/run_loop_figs.txt` (also the `ohist` lines of Table 1 in `nnni_loop_1d.txt`) |
| Table 2 | `run_loop_1d` (C) | `nnni_loop_1d.txt` |
| Section 5.1, results for K = 1, 5, 10, 20, 50, 100 | `run_loop_1d` (H) | `nnni_loop_1d.txt` |
| Figure 3 | `jcp_figures/run_loop_figs`, `plot_jcp_figs.py` | `jcp_figures/run_loop_figs.txt` |
| Example 5.3 (results in the text) | `run_loop_2d` (G) | `nnni_loop_2d.txt` |
| Figure 4 | `jcp_figures/run_loop_2d_jcp` (G) | `jcp_figures/run_loop_2d_jcp_G.txt`, `nodal_states_jcp.pdf` |
| Table 3, Example 5.4 with Gamma = 10, 100 | `run_loop_3d` (A, C) | `nnni_loop_3d.txt` |
| Figure 5 | `jcp_figures/run_loop_3d_jcp` (B) | `jcp_figures/run_loop_3d_jcp.txt`, `nodal3d_jcp.pdf` |
| Table 4, N-NNI columns | `run_loop_2d` (A) | `nnni_loop_2d.txt` |
| Table 4, Newton columns | `run_loop_2d` (P) | `nnni_loop_2d.txt` |
| Table 5, Gaussian columns | `run_loop_revision` (A, "summary A") | `nnni_loop_revision.txt` |
| Table 5, ring columns | `run_loop_revision` (C, "summary C") | `nnni_loop_revision.txt` |

The numbers in the logs of `jcp_figures/` agree with those in the logs of this folder, except for
the computing times.  The files `nodal_states_loop.pdf` and `nodal3d_loop.pdf` are the earlier
versions of Figures 4 and 5.

In the logs, `out` is the number of outer iterations, `inn` the number of inner steps, and
"damped" denotes Newton's method with backtracking.  The column "Time" of Table 1 is `t_tot` in
`nnni_loop_1d.txt`, and the columns "Time" of Table 4 are `time`, `t_pl` and `t_dmp` in
`nnni_loop_2d.txt`.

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

N-NNI and both Newton methods stop when eta < 1e-14 (eq. (28) of the paper) and the last
correction of lambda satisfies |dlambda| <= 1e-7 (1 + |lambda|), or when eta < 1e-16.  The inner
iteration stops when its residual is below 1e-12.  The Newton methods start from phi_K with the
Rayleigh quotient and take at most 80 steps; the backtracking halves the step while the norm of
the residual is not reduced by the factor 1 - t/2, with t >= 2^-10.
