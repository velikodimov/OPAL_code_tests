"""Figures and numbers of the 50-turn tracking test (run.sh): does each build's GAUSSMATCHED
beam, at that build's bunch-charge limit, keep its rms sizes turn by turn in multiparticle
tracking with space charge? Run folders: unpatched/ and patched/.

From the phase-space dumps (one at the start and one per turn at 45 deg; bunch-centre frame,
OPAL: x radial, y along the orbit, z vertical; m and beta gamma):
- rms_by_turn.csv: rms sizes and rms emittances at every turn;
- variation_summary.csv: per run and quantity, its start value, its mean over turns 40-50,
  and the largest deviation from that mean over turns 0-10 and over all turns (%);
- fig_phase_space_<build>.png: radial (x-x'), vertical (z-z') and longitudinal (l-dp/p)
  phase space at injection and after turns 20 and 50, the same axes for both builds;
- fig_injection_ellipses.png: rms ellipses of the two injected beams, rms emittances in the
  legend (geometric; l-dp/p in mm %).
From the statistics files (.stat, every 2.5 deg: 144 rows per turn; same frame: rms_x radial,
rms_y along the orbit, rms_s vertical; emit_* normalised, m):
- fig_rms_<size>.png (sigma_x, sigma_z, sigma_l, sigma_delta): one size per figure, the two
  builds one above the other, turns 0-20, one scale;
- fig_emittance_vs_turn.png: normalised rms emittances against turn, at the four valley
  centres only (the row nearest 45, 135, 225, 315 deg), each as its deviation from its mean
  over turns 40-50 at the same valley. Inside the magnets OPAL's statistics are taken at
  fixed time in a straight frame along the mean momentum: a particle l ahead has its
  momentum turned by l / rho, which adds to x' and raises the radial emittance about
  fourfold at the magnet centres (rho = 0.43 m); in the field-free valleys they are correct.

Run from this folder: python plot_tracking.py   (numpy, pandas, matplotlib, h5py)
"""
import re
from pathlib import Path

import h5py
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).parent
BUILDS = {"unpatched": ("OPAL 2024.1.0, unpatched", "red"),
          "patched": ("OPAL 2024.1.0, patched", "black")}
LATE = (40, 50)  # turns over which the settled mean is taken
EARLY = 10  # turns 0..EARLY: the initial mismatch oscillation
PMASS_EV = 0.93827208816e9  # eV, proton rest energy (OPAL's PMASS)
SIZES = ["sigma_x (mm)", "sigma_z (mm)", "sigma_l (mm)", "sigma_dp/p (%)"]
EMITS = ["eps_x (mm mrad)", "eps_z (mm mrad)", "eps_l (mm %)"]
Q = {b: re.search(r"Q_BUNCH = ([\d.]+)", (HERE / b / "charge.dat").read_text())[1]
     for b in BUILDS}  # pC


def eps(u, v):
    """rms emittance of the pair (u, v)."""
    return np.sqrt(np.linalg.det(np.cov(u, v, bias=True)))


def dumps(build):
    """Centred (x, x', z, z', l, dp/p) of every phase-space dump of a run (m, rad)."""
    with h5py.File(HERE / build / "track_gaussmatched.h5") as f:
        steps = sorted((k for k in f if k.startswith("Step#")), key=lambda k: int(k[5:]))
        for step in steps:
            s = f[step]
            x, px, y, py, z, pz = (np.asarray(s[v]) for v in ("x", "px", "y", "py", "z", "pz"))
            p = py.mean()
            yield tuple(w - w.mean() for w in (x, px / p, z, pz / p, y, py / p - 1))


# %% Turn-by-turn rms values from the dumps
rows, ps = [], {}
PS_TURNS = [0, 20, 50]  # dumps: 0 is injection, n is after turn n
for build in BUILDS:
    ps[build] = {}
    for turn, (x, xp, z, zp, l, d) in enumerate(dumps(build)):
        rows.append([build, float(Q[build]), turn, x.std() * 1e3, z.std() * 1e3, l.std() * 1e3,
                     d.std() * 1e2, eps(x, xp) * 1e6, eps(z, zp) * 1e6, eps(l, d) * 1e5])
        if turn in PS_TURNS:
            ps[build][turn] = [(x * 1e3, xp * 1e3), (z * 1e3, zp * 1e3), (l * 1e3, d * 1e2)]
df = pd.DataFrame(rows, columns=["Build", "Charge per bunch (pC)", "Turn", *SIZES, *EMITS])
df.to_csv(HERE / "rms_by_turn.csv", index=False, float_format="%.6g")

summary = []
for build in BUILDS:
    r = df[df["Build"] == build]
    late = r[(r["Turn"] >= LATE[0]) & (r["Turn"] <= LATE[1])]
    for col in [*SIZES, *EMITS]:
        m = late[col].mean()
        dev = (r[col] / m - 1) * 100
        summary.append([build, r["Charge per bunch (pC)"].iloc[0], col, r[col].iloc[0], m,
                        dev[r["Turn"] <= EARLY].abs().max(), dev.abs().max()])
summ = pd.DataFrame(summary, columns=["Build", "Charge per bunch (pC)", "Quantity", "Start",
                                      f"Mean turns {LATE[0]}-{LATE[1]}",
                                      f"Largest deviation turns 0-{EARLY} (%)",
                                      "Largest deviation all turns (%)"])
summ.to_csv(HERE / "variation_summary.csv", index=False, float_format="%.4g")
print(summ.to_string(index=False))


# %% Statistics files
def read_stat(path):
    """Columns of an OPAL .stat file (SDDS, ascii) as a DataFrame."""
    text = path.read_text().splitlines()
    names = [re.search(r"name=([^,]+)", text[i + 1])[1]
             for i, line in enumerate(text) if line.startswith("&column")]
    start = max(i for i, line in enumerate(text) if line.strip() == "&end") + 4  # 3 parameters
    return pd.DataFrame(np.loadtxt(text[start:]), columns=names)


STAT_SIZES = {  # file name: label, function of the .stat columns, unit
    "sigma_x": ("Radial rms size σ_x", lambda d, bg: d["rms_x"] * 1e3, "mm"),
    "sigma_z": ("Vertical rms size σ_z", lambda d, bg: d["rms_s"] * 1e3, "mm"),
    "sigma_l": ("Bunch rms length σ_l", lambda d, bg: d["rms_y"] * 1e3, "mm"),
    "sigma_delta": ("Momentum spread σ_δ", lambda d, bg: d["rms_py"] / bg * 100, "%"),
}
STAT_EMITS = {
    "Radial ε_x": (lambda d, bg: d["emit_x"] * 1e6, "mm mrad"),
    "Vertical ε_z": (lambda d, bg: d["emit_s"] * 1e6, "mm mrad"),
    "Longitudinal ε_l (l–Δ(βγ))": (lambda d, bg: d["emit_y"] * 1e6, "mm mrad"),
}
stats = {}
for build in BUILDS:
    d = read_stat(HERE / build / "track_gaussmatched.stat")
    d["turn"] = (np.unwrap(d["azimuth"], period=360) - d["azimuth"].iloc[0]) / 360
    ekin = d["energy"].iloc[0] * 1e6  # eV
    stats[build] = (d, np.sqrt((1 + ekin / PMASS_EV) ** 2 - 1))  # beta gamma
TITLE = "PSI Injector 2, 10 MeV orbit"

# one figure per rms size, turns 0-20, the two builds one above the other
T_SHOW = (0, 20)  # turns
plt.rcParams.update({"font.size": 14})
for fname, (label, f, unit) in STAT_SIZES.items():
    shown = {b: (d["turn"] >= T_SHOW[0]) & (d["turn"] <= T_SHOW[1]) for b, (d, bg) in stats.items()}
    vals = np.concatenate([f(d, bg)[shown[b]] for b, (d, bg) in stats.items()])
    pad = 0.03 * (vals.max() - vals.min())
    fig, axes = plt.subplots(len(BUILDS), 1, figsize=(24, 8), sharex=True, sharey=True)
    for ax, (build, (blabel, colour)) in zip(axes, BUILDS.items()):
        d, bg = stats[build]
        ax.plot(d["turn"][shown[build]], f(d, bg)[shown[build]], "-", lw=1.1, color=colour)
        ax.set_xlim(*T_SHOW)
        ax.set_ylim(vals.min() - pad, vals.max() + pad)
        ax.grid(alpha=0.3)
        ax.set_title(f"{blabel}, {Q[build]} pC", fontsize=14, loc="left")
        ax.set_ylabel(f"{label.rsplit(' ', 1)[0]} ({unit})")
    axes[-1].set_xlabel("Turn")
    fig.suptitle(f"{TITLE}, {label}: turns {T_SHOW[0]}–{T_SHOW[1]}, statistics every 2.5°, "
                 "each beam at its build's limit", fontsize=16)
    fig.tight_layout()
    fig.savefig(HERE / f"fig_rms_{fname}.png", dpi=150)
    plt.close(fig)

# emittances at the four valley centres, deviation from the settled beam
plt.rcParams.update({"font.size": 13})
fig, axes = plt.subplots(len(STAT_EMITS), len(BUILDS), figsize=(15, 3 * len(STAT_EMITS) + 0.8),
                         sharex=True, sharey="row")
for i, (label, (f, unit)) in enumerate(STAT_EMITS.items()):
    for j, (build, (blabel, colour)) in enumerate(BUILDS.items()):
        d, bg = stats[build]
        az = np.unwrap(d["azimuth"], period=360)
        quarter = np.floor(az / 90).astype(int)  # valley centres at 45 + 90 k deg
        keep = pd.Series(np.abs(az - (90 * quarter + 45))).groupby(quarter).idxmin().to_numpy()
        v, turn, valley = f(d, bg).to_numpy()[keep], d["turn"].to_numpy()[keep], quarter[keep] % 4
        late = (turn >= LATE[0]) & (turn < LATE[1])
        m_valley = pd.Series(v[late]).groupby(valley[late]).mean().to_numpy()[valley]
        ax = axes[i, j]
        ax.plot(turn, (v / m_valley - 1) * 100, "-", lw=1.5, color=colour)
        ax.axhline(0, color="#555555", lw=0.8)
        ax.text(0.98, 0.95, f"mean turns {LATE[0]}–{LATE[1]}: {v[late].mean():.4g} {unit}",
                transform=ax.transAxes, ha="right", va="top", fontsize=12)
        ax.grid(alpha=0.3)
        if i == 0:
            ax.set_title(f"{blabel}, {Q[build]} pC", fontsize=14)
        if j == 0:
            ax.set_ylabel(f"{label}\ndeviation from settled beam (%)")
        if i == len(STAT_EMITS) - 1:
            ax.set_xlabel("Turn")
fig.suptitle(f"{TITLE}, 50 turns with space charge, each beam at its build's limit "
             "(statistics at the 4 valley centres)", fontsize=16)
fig.tight_layout()
fig.savefig(HERE / "fig_emittance_vs_turn.png", dpi=150)
plt.close(fig)
plt.rcParams.update({"font.size": plt.rcParamsDefault["font.size"]})

# %% Phase space at injection and after turns 20 and 50, one figure per build
PLANES = [("Radial", "x (mm)", "x′ (mrad)"), ("Vertical", "z (mm)", "z′ (mrad)"),
          ("Longitudinal", "l (mm)", "δ (%)")]
lims = [[max(np.abs(ps[b][t][k][c]).max() for b in BUILDS for t in PS_TURNS) * 1.05
         for c in (0, 1)] for k in range(3)]  # largest |value| over both builds and turns
for build, (blabel, colour) in BUILDS.items():
    fig, axes = plt.subplots(len(PS_TURNS), 3, figsize=(13, 4 * len(PS_TURNS)))
    for i, turn in enumerate(PS_TURNS):
        for k, (plane, xl, yl) in enumerate(PLANES):
            u, v = ps[build][turn][k]
            ax = axes[i, k]
            ax.scatter(u, v, s=0.3, alpha=0.3, color=colour, rasterized=True)
            ax.set_xlim(-lims[k][0], lims[k][0])
            ax.set_ylim(-lims[k][1], lims[k][1])
            ax.set_xlabel(xl)
            ax.set_ylabel(yl)
            ax.set_title(f"{plane}, {'injection' if turn == 0 else f'after turn {turn}'}")
            ax.grid(alpha=0.3)
    fig.suptitle(f"{TITLE}, 45°: {blabel}, {Q[build]} pC, {len(u)} particles")
    fig.tight_layout()
    fig.savefig(HERE / f"fig_phase_space_{build}.png", dpi=150)
    plt.close(fig)


# %% rms ellipses of the two injected beams
def rms_ellipse(u, v):
    """Points of the rms ellipse of (u, v) about its centre, and its rms emittance."""
    c = np.cov(u, v, bias=True)
    a = np.linspace(0, 2 * np.pi, 400)
    return np.linalg.cholesky(c) @ np.array([np.cos(a), np.sin(a)]), np.sqrt(np.linalg.det(c))


EMIT_UNITS = ["mm mrad", "mm mrad", "mm %"]
ell = {b: [rms_ellipse(*ps[b][0][k]) for k in range(3)] for b in BUILDS}
elims = [[max(np.abs(ell[b][k][0][c]).max() for b in BUILDS) * 1.15 for c in (0, 1)]
         for k in range(3)]
fig, axes = plt.subplots(1, 3, figsize=(14, 4.6))
for k, (plane, xl, yl) in enumerate(PLANES):
    ax = axes[k]
    for build, (blabel, colour) in BUILDS.items():
        pts, e = ell[build][k]
        ax.plot(pts[0], pts[1], "-", lw=2, color=colour,
                label=f"{blabel}, {Q[build]} pC: ε {e:.3g} {EMIT_UNITS[k]}")
    ax.set_xlim(-elims[k][0], elims[k][0])
    ax.set_ylim(-elims[k][1], 1.5 * elims[k][1])  # room for the legend above
    ax.set_xlabel(xl)
    ax.set_ylabel(yl)
    ax.set_title(plane)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper center")
fig.suptitle(f"{TITLE}, 45°: rms ellipses of the injected beams")
fig.tight_layout()
fig.savefig(HERE / "fig_injection_ellipses.png", dpi=150)
