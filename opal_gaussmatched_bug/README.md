# OPAL GAUSSMATCHED: vertical and longitudinal space-charge terms swapped

In OPAL 2024.1.0, and still on `master`, the linear space-charge match behind
`DISTRIBUTION, TYPE=GAUSSMATCHED` applies the **vertical** space-charge strength to the
**longitudinal** coordinate and the **longitudinal** strength to the **vertical** coordinate.
At zero current the match is unaffected. With current, the matched beam is wrong: it is
mismatched in OPAL's own tracking, and the bunch-charge limit of the match is wrong (too low
in the example below).

This repository shows the effect on a public machine, the PSI Injector 2 field map of the OPAL
manual's tutorial. It compares OPAL 2024.1.0 as released (**unpatched**) with the same version
with the two-line fix in [`sc_swap.patch`](sc_swap.patch) (**patched**). Reported to OPAL as
issue [#1771](https://github.com/OPALX-project/OPAL/issues/1771), with the fix as pull request
[#1772](https://github.com/OPALX-project/OPAL/pull/1772).

| | Unpatched | Patched |
|---|---|---|
| Bunch-charge limit of the match | **41 pC** | **70 pC** |
| Largest swing of the rms sizes in the first 10 turns of tracking, at each build's limit | **12–19 %** (σ_x, σ_l, σ_δ) | **3–6 %** |

## The bug

`src/Distribution/SigmaGenerator.cpp`, the space-charge Hamiltonian `Hsc_m`:

```cpp
Hsc_m = [&](double sigx, double sigy, double sigz) {
    ...
    double tmp = sx * sy;
    double f = std::sqrt(tmp) / (3.0 * gamma_m * sz);
    double kxy = K3 * std::abs(1.0 - f) / ((sx + sy) * sz);

    double Kx = kxy / sx;
    double Ky = kxy / sy;
    double Kz = K3 * f / (tmp * sz);

    return -0.5 * Kx * x_m * x_m
           -0.5 * Kz * z_m * z_m              // line 148
           -0.5 * Ky * l_m * l_m * gamma2_m;  // line 149
};
```

`Hsc_m` is called as `Hsc_m(sigma(0,0), sigma(2,2), sigma(4,4))`. Its arguments are therefore
the radial, **vertical** and **longitudinal** beam sizes, in that order:

- `sy` is the vertical size, so `Ky = kxy/sy` is the vertical strength;
- `sz` is the longitudinal size, so `Kz` (with the form factor `f`) is the longitudinal strength.

The coordinates are `z_m` = variable 2 (vertical) and `l_m` = variable 4 (longitudinal). Lines
148–149 multiply the vertical coordinate by `Kz` and the longitudinal one by `Ky`, so the two
strengths are swapped. The comment above the function ("y/l: longitudinal, z: vertical") names
the beam sizes the other way round from how the function is called.

**How it came in.** Commit
[`a9acdb4`](https://github.com/OPALX-project/OPAL/commit/a9acdb41b97fafa45f7517373465a33704c955a4)
(8 July 2020, "SigmaGenerator: remove some writers; l longidutinal, z vertical") renamed the
variables. Before it, variable 2 was `y` (vertical) and variable 4 was `z` (longitudinal), and
the return line was `Ky*y*y + Kz*z*z*gamma2`, which is correct. After the renaming it reads
`Kz*z*z + Ky*l*l*gamma2`, so the strengths were swapped along with the names.

**Fix** ([`sc_swap.patch`](sc_swap.patch); it applies to 2024.1.0 and to `master`):

```diff
         return -0.5 * Kx * x_m * x_m
-               -0.5 * Kz * z_m * z_m
-               -0.5 * Ky * l_m * l_m * gamma2_m;
+               -0.5 * Ky * z_m * z_m
+               -0.5 * Kz * l_m * l_m * gamma2_m;
```

This restores the behaviour from before `a9acdb4`. Only the `GAUSSMATCHED` distribution is
affected. Space charge in tracking (the FFT field solver) does not use this code, but a run
that starts from a `GAUSSMATCHED` beam starts mismatched.

## Test case

| | |
|---|---|
| Machine | PSI Injector 2, field map `ZYKL9Z.NAR` of the OPAL manual's tutorial, full ring (`SYMMETRY=1`) |
| Orbit | Closed orbit at 10 MeV (protons), match at 45° (a valley centre) |
| RF | None: fixed energy. `RFFREQ` = 50.637 MHz, harmonic 10 (the tutorial's `Injector2.in`) set only the charge per bunch, Q = `BCURRENT / RFFREQ` |
| Emittances | Normalised rms: radial 0.994, vertical 0.491, longitudinal 0.993 mm mrad, from the tutorial's space-charge distribution `Distribution/scdist.opal` |
| Builds | OPAL 2024.1.0 as released, and with `sc_swap.patch` |

Source of the tutorial files: the OPAL manual's repository,
[OPALX-project/opal-manual](https://github.com/OPALX-project/opal-manual), folder
[`sections/tutorial`](https://github.com/OPALX-project/opal-manual/tree/master/sections/tutorial),
branch `master`, commit `d3e6eb2c788cf4074fa176ed2ac39d05da1052ed` (24 July 2026). The field map
is not copied here. [`get_fieldmap.sh`](get_fieldmap.sh) downloads it from that commit.

## 1. Bunch-charge scan of the match

`GAUSSMATCHED` at every charge from 20 to 120 pC in steps of 1 pC, with both builds (match
only, no tracking). The limit is the largest charge of the longest unbroken run of charges
that converge.

| Build | Converges (pC) | Limit (pC) |
|---|---|---|
| Unpatched | 20–41 | **41** |
| Patched | 20–70 | **70** |

![Matched beam against charge](1_bunch_charge_scan/fig_scan.png)

- **The two builds find different matched beams and different bunch-charge limits.** The
  current release (unpatched) underestimates the bunch-charge limit of this orbit: 41 pC
  against 70 pC with the fix, 41 % lower. Every charge from 42 to 120 pC fails without the
  fix, and every charge from 71 to 120 pC with it.
- **The matched beams differ at every charge.** At 41 pC the unpatched match is 28 % wider
  radially (σ_x 4.38 against 3.42 mm), 8 % shorter (σ_l 4.57 against 4.99 mm) and has 39 %
  more momentum spread (σ_δ 0.304 against 0.218 %). The vertical sizes differ by 2 %.

## 2. 50 turns of tracking

Each build's own `GAUSSMATCHED` beam at that build's limit (unpatched 41 pC, patched 70 pC):
50 000 particles, 50 turns at fixed energy, FFT space charge on a 16³ grid with open
boundaries, 3600 steps per turn. A matched beam repeats the same rms sizes every turn. A
mismatched one swings from turn to turn.

![Radial rms size](2_tracking_50_turns/fig_rms_sigma_x.png)
![Vertical rms size](2_tracking_50_turns/fig_rms_sigma_z.png)
![Bunch rms length](2_tracking_50_turns/fig_rms_sigma_l.png)
![Momentum spread](2_tracking_50_turns/fig_rms_sigma_delta.png)

The figures above use OPAL's statistics file (`.stat`), every 2.5°. The large swings within
each turn (σ_x 3.5–6 mm, σ_z 1.2–2.5 mm) are the normal focusing of the hills and valleys and
appear in both builds.

Largest deviation of each rms size from its mean over turns 40–50, over turns 0–10 (at 45°,
from the phase-space dump once per turn):

| Build | Charge (pC) | σ_x | σ_z | σ_l | σ_δ |
|---|---|---|---|---|---|
| Unpatched | 41 | **19 %** | 3 % | **12 %** | **19 %** |
| Patched | 70 | 5 % | 3 % | 4 % | 6 % |

![Emittances against turn](2_tracking_50_turns/fig_emittance_vs_turn.png)

- **The unpatched beam is mismatched**, although it carries little more than half the charge
  of the patched beam (41 against 70 pC).
  σ_x falls from 4.38 to about 3.3 mm, σ_δ from 0.303 to 0.217 %, and σ_l changes by up to
  12 %. It settles after about 15 turns, with a momentum spread 10 % and a longitudinal
  emittance 9 % above the patched beam's.
- **The patched beam is close to matched at 70 pC.** It swings by 4–6 % over the first 10
  turns and then stays flat.
- **The vertical emittance falls by 3–4 % over 50 turns in both builds.** It is not
  related to the fix.
- **OPAL's particle generation is not the cause.** The first dump has σ_x 4.384 mm
  (unpatched) and 3.527 mm (patched), against 4.384 and 3.531 mm in the matched matrices.

The emittance figure uses only the four valley centres per turn. Inside the magnets, OPAL's
radial emittance in `.stat` is about four times too large. OPAL computes the statistics at
fixed time in a straight frame along the mean momentum. A particle a distance l ahead on the
curved orbit then has its momentum turned by l/ρ (ρ = 0.43 m in the magnets), which counts as
extra x′ for the 5 mm long bunch. In the field-free valleys the statistics are correct.

### Phase space

At 45°, at injection and after turns 20 and 50:

![Phase space, unpatched](2_tracking_50_turns/fig_phase_space_unpatched.png)
![Phase space, patched](2_tracking_50_turns/fig_phase_space_patched.png)

rms ellipses of the two injected beams:

![Injected rms ellipses](2_tracking_50_turns/fig_injection_ellipses.png)

## Reproduce

Requirements: OPAL 2024.1.0, a second build of it with `sc_swap.patch` applied, and Python 3
with numpy, pandas, matplotlib and h5py.

```bash
# patched build: the OPAL 2024.1.0 source with the fix, built as OPAL's own instructions say
git clone --branch OPAL-2024.1.0 https://github.com/OPALX-project/OPAL.git opal-2024.1.0-fixed
cd opal-2024.1.0-fixed && git apply /path/to/sc_swap.patch

./get_fieldmap.sh                         # fieldmap/ZYKL9Z.NAR

export OPAL_UNPATCHED=/path/to/opal OPAL_PATCHED=/path/to/opal-patched
source /path/to/opal/etc/profile.d/opal.sh

cd 1_bunch_charge_scan && ./run.sh && python plot_scan.py && cd ..
cd 2_tracking_50_turns && ./run.sh && python plot_tracking.py
```

Run from this folder. The scan is 202 serial runs of under a minute each (`N_JOBS` at a
time). The tracking is two MPI runs of about 50 min each with 16 processes (`NP` in
`run.sh`). The generated beam does not depend on the number of processes: a check with 4
processes reproduced the first statistics of the 16-process runs to 10⁻¹². The run folders
and OPAL's outputs are not kept in this repository.

## Files

| Path | Contents |
|---|---|
| `sc_swap.patch` | The fix: lines 148–149 of `src/Distribution/SigmaGenerator.cpp` |
| `get_fieldmap.sh` | Downloads the tutorial's field map into `fieldmap/` |
| `1_bunch_charge_scan/gaussmatched.in` | `GAUSSMATCHED` match at one charge (charge in `charge.dat`, written by `run.sh`) |
| `1_bunch_charge_scan/run.sh` | Both builds, 20–120 pC |
| `1_bunch_charge_scan/plot_scan.py` | `gaussmatched_scan.csv`, `sc_limits.csv`, `fig_scan.png` |
| `2_tracking_50_turns/track_gaussmatched.in` | `GAUSSMATCHED` beam tracked 50 turns with space charge |
| `2_tracking_50_turns/run.sh` | Unpatched at 41 pC, patched at 70 pC |
| `2_tracking_50_turns/plot_tracking.py` | `rms_by_turn.csv`, `variation_summary.csv` and the figures of section 2 |
