"""Bunch-charge scan of OPAL's GAUSSMATCHED linear space-charge match on the Injector 2 orbit,
OPAL 2024.1.0 unpatched against patched (run.sh: unpatched/Q_<pC>pC/, patched/Q_<pC>pC/).

For each run: converged or not, and the rms sizes of its matched beam matrix
(data/MatchedDistributions.dat: x, x', z, z', l, dp/p in m and rad). The limit of each
build is the largest charge of the longest unbroken run of matched charges.

Writes gaussmatched_scan.csv, sc_limits.csv and fig_scan.png (from Q_MIN_PLOT up).
Run from this folder: python plot_scan.py   (numpy, pandas, matplotlib)
"""
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).parent
BUILDS = {"unpatched": ("OPAL 2024.1.0, unpatched", "red"),
          "patched": ("OPAL 2024.1.0, patched", "black")}
Q_MIN_PLOT = 20  # pC, lowest charge in fig_scan.png
COLS = ["sigma_x (mm)", "sigma_z (mm)", "sigma_l (mm)", "sigma_dp/p (%)"]
LABELS = ["Radial rms size σ_x (mm)", "Vertical rms size σ_z (mm)",
          "Bunch rms length σ_l (mm)", "Momentum spread σ_δ (%)"]


def opal_sigma(folder):
    """Matched beam matrix of a GAUSSMATCHED run folder, or None if it did not converge."""
    f = folder / "data" / "MatchedDistributions.dat"
    if not f.exists() or "Converged" not in f.read_text():
        return None
    text = f.read_text().splitlines()
    k = next(j for j, line in enumerate(text) if "Sigma-Matrix" in line)
    return np.array([re.findall(r"[-+]?\d[\d.]*(?:e[-+]?\d+)?", text[k + 1 + r])
                     for r in range(6)], float)


def limit(charges, ok):
    """First and last charge of the longest unbroken run of matched charges (sorted by
    charge)."""
    best, start = (0, 0, -1), None
    for k, good in enumerate(list(ok) + [False]):
        if good and start is None:
            start = k
        if not good and start is not None:
            best = max(best, (k - start, start, k - 1))
            start = None
    return (charges[best[1]], charges[best[2]]) if best[0] else (np.nan, np.nan)


rows = []
for build in BUILDS:
    for folder in (HERE / build).glob("Q_*pC"):
        q = float(folder.name[2:-2])
        sig = opal_sigma(folder)
        sizes = ([np.nan] * 4 if sig is None
                 else list(np.sqrt(np.diag(sig))[[0, 2, 4, 5]] * [1e3, 1e3, 1e3, 1e2]))
        rows.append([build, q, sig is not None, *sizes])
scan = pd.DataFrame(rows, columns=["Build", "Charge per bunch (pC)", "Converged", *COLS])
scan = scan.sort_values(["Build", "Charge per bunch (pC)"])
scan.to_csv(HERE / "gaussmatched_scan.csv", index=False, float_format="%.6g")

limits = []
for build, (label, _) in BUILDS.items():
    s = scan[scan["Build"] == build]
    limits.append([label, *limit(s["Charge per bunch (pC)"].to_numpy(), s["Converged"].to_numpy())])
lim = pd.DataFrame(limits, columns=["Build", "Lowest charge of the unbroken run (pC)", "Limit (pC)"])
lim.to_csv(HERE / "sc_limits.csv", index=False)
print(lim.to_string(index=False))

plt.rcParams.update({"font.size": 13})
fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
for ax, col, ylabel in zip(axes.flat, COLS, LABELS):
    for build, (label, colour) in BUILDS.items():
        s = scan[(scan["Build"] == build) & scan["Converged"]
                 & (scan["Charge per bunch (pC)"] >= Q_MIN_PLOT)]
        ax.plot(s["Charge per bunch (pC)"], s[col], "o", ms=5, color=colour, label=label)
    ax.set_xlim(left=Q_MIN_PLOT - 1)
    ax.set_ylabel(ylabel)
    ax.grid(alpha=0.3)
for ax in axes[1]:
    ax.set_xlabel("Charge per bunch (pC)")
axes[0, 0].legend(fontsize=11)
fig.suptitle("PSI Injector 2, 10 MeV orbit: OPAL GAUSSMATCHED matched beam against charge",
             fontsize=15)
fig.tight_layout()
fig.savefig(HERE / "fig_scan.png", dpi=150)
