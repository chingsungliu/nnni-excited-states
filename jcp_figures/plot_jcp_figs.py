"""Figures 2 and 3 of the JCP version from run_loop_figs.mat (written by run_loop_figs.m).

Usage:  python3 plot_jcp_figs.py   (needs numpy, scipy, matplotlib)
Writes fig_outer_conv.pdf and fig_highK_states.pdf next to this file.
"""
from pathlib import Path
import numpy as np
import scipy.io as sio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = Path(__file__).resolve().parent
m = sio.loadmat(here / "run_loop_figs.mat", squeeze_me=True, struct_as_record=False)
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "pdf.fonttype": 42,
                     "savefig.bbox": "tight", "savefig.dpi": 400})

# Figure 2: backward error after each outer iteration, Example 5.1, K = 2, Gamma = 1
fig, ax = plt.subplots(figsize=(4.2, 3.0))
for r, mk in zip(m["R2"], ["o", "s", "^", "D", "v"]):
    cols = list(r.ocols)
    oh = np.atleast_2d(r.ohist)
    eta = oh[:, cols.index("eta")]
    k = np.arange(1, len(eta) + 1)
    ax.semilogy(k, eta, marker=mk, ms=4, lw=1, label=f"$N={r.N:,}$".replace(",", "{,}"))
ax.axhline(1e-14, color="#6B6B6B", lw=0.8, ls="--")
ax.text(3.95, 1.6e-14, "tol", color="#6B6B6B", fontsize=7, ha="right", va="bottom")
ax.set_xlabel("Outer iteration $k$")
ax.set_ylabel(r"Backward error $\eta(\mathbf{u}^{(k)},\lambda^{(k)})$")
ax.set_xticks([1, 2, 3, 4]); ax.set_ylim(1e-17, 1e-6); ax.margins(x=0.06)
ax.legend(loc="upper right")
fig.savefig(here / "fig_outer_conv.pdf"); plt.close(fig)

# Figure 3: states u_ref, Example 5.1 without trap, Gamma = 10, N = 262144, K = 10, 50, 100
fig, axs = plt.subplots(3, 1, figsize=(5.2, 4.4), sharex=True)
for ax, s in zip(axs, m["H1"]):
    x = np.asarray(s.x); u = np.asarray(s.uref)
    ax.plot(x[::4], u[::4], lw=0.5, color="#1f4e9c")
    ax.axhline(0, color="#6B6B6B", lw=0.4)
    ax.set_ylabel(f"$K={s.K}$")
    ax.set_xlim(-8, 8); ax.set_ylim(-0.42, 0.42); ax.set_yticks([-0.3, 0, 0.3])
axs[-1].set_xlabel("$x$")
fig.align_ylabels(axs)
fig.savefig(here / "fig_highK_states.pdf"); plt.close(fig)
print("wrote fig_outer_conv.pdf and fig_highK_states.pdf")
