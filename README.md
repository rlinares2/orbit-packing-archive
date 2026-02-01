# Orbit Packing / Flower Constellation Archive

This repository contains code and analysis from several related efforts on **Flower Constellations (FC)** and **orbit packing**: finding constellation designs (parameters and phasing) that maximize the minimum separation between satellites, for slotting and collision avoidance.

**Use this README to:** understand what each folder and file does, when to use which code, and how outputs are produced and combined. No code edits are required to use these files in a new project.

---

## Quick reference: what lives where

| Goal | Where to look |
|------|----------------|
| Best FCs by **angular** separation (fast, GPU) | `best-fc/best-fc-opencl.c` + `best-fc-loop.sh` |
| Best FCs with **J2** dynamics and **distance** in km | `best-fc/best-j2-fc.c` + `best-fc-loop-x.sh` or `best-j2-fc-loop.sh` |
| Merge many per-inclination CSV results | `best-fc/joincsv.c` (angular), `best-fc/join-j2.c` (J2) |
| Analytic min angle for one FC (no propagation) | `Martin MATLAB/min_angle2.m` |
| Best 2D FC for a given Nsat (MATLAB) | `Martin MATLAB/find_best_2dLFC.m`, `find_best_Nc_incl.m` |
| Batch search over Nsat, plots | `Martin MATLAB/main_loop.m` |
| Random constellation with min angular separation | `programs-in-c/mega1x.c` |
| Exhaustive FC check (pass/fail at 1° separation) | `programs-in-c/mega2x.c` |
| Best FCs by Nsat (C, single inclination) | `programs-in-c/mega3x.c` |
| 3D / multi-inclination FC search | `programs-in-c/mega4x.c` |
| IAC 2020 paper: single best FC per Nsat (CPU/OpenCL) | `IAC2020-Martin/best-fc-cpu.c`, `best-fc-opencl.c` |
| LaTeX analysis (inclination, feasibility, sun-sync) | `David's Analysis/`, `IAC2020-Martin/presentation/` |

---

## Concepts

### Flower Constellation (FC)

A FC is defined by three integers and a reference orbit:

- **N_o** — number of orbital planes (RAAN spaced by 2π/N_o).
- **N_so** — number of satellites per plane.
- **N_c** — configuration (phasing) number, 0 ≤ N_c < N_o.

Total satellites: **N_sat = N_o × N_so**.

Satellite (i, j) has RAAN = 2π·i/N_o and mean anomaly related to (j·N_o − i·N_c) mod N_sat. The code searches over (N_o, N_so, N_c) to maximize the minimum separation.

### Two kinds of “separation”

1. **Angular separation (rad or deg)**  
   Used when you care about slotting independent of altitude. Same formula everywhere: minimum angle between any two satellites over the repeat cycle.  
   **Used in:** `best-fc-opencl.c`, `best-fc-cpu.c`, MATLAB (`min_angle2`, `find_best_*`), `mega2x`, `mega3x`, `mega4x`.

2. **Minimum distance (km)**  
   Uses orbit propagation (e.g. J2 + RK4) and actual positions; depends on radius and dynamics.  
   **Used in:** `best-j2-fc.c` only.

When combining results (e.g. with `joincsv.c` / `join-j2.c`), do not mix “angle” and “distance” columns.

---

## Directory and file guide

### `best-fc/` — Main C tools (production-style)

| File | Purpose |
|------|--------|
| **best-j2-fc.c** | Propagates orbits with J2, finds best eccentricity for repeat period, then for each Nsat finds best **k** FCs by **minimum distance (km)**. Writes one CSV per run (e.g. per inclination). |
| **best-fc-opencl.c** | Same FC geometry; uses **angular** separation only (no propagation). OpenCL over (N_o, N_c). Writes best **k** FCs per Nsat (angle in deg). Requires OpenCL and GPU device name. |
| **joincsv.c** | Reads many CSV files named by inclination (e.g. `01.csv` … `180.csv` from `best-fc-opencl`), merges into one wide CSV (e.g. `fc2k.csv`). |
| **join-j2.c** | Same idea for J2 runs: reads `XX-j2.csv`, writes one merged CSV (e.g. `best10-j2-fc-30sat.csv`) with dmin columns. |
| **makefile** | Builds `best-fc-opencl` and `best-j2-fc`. OpenCL include path may need adjustment per machine. |
| **best-fc-loop.sh** | Runs `best-fc-opencl` for incl 1–90°, one CSV per inclination; hardcodes GPU name (e.g. "GeForce RTX 2080 Ti"). |
| **best-j2-fc-loop.sh** | Runs `best-j2-fc` for incl 1–90°, Nsat 1–30, r=7000 km, best 10 FCs per Nsat; writes `XX-j2.csv`. |
| **best-j2-fc-parallel.sh** | Same as above but Nsat 1–300, using `parallel` (e.g. 20 jobs). |
| **best-fc-loop-x.sh** | Similar loop; check script for exact Nsat/radius. |
| **ProcessedBest10FCs.csv** | Example merged/processed output. |
| **best10-*.zip**, **best-j2-fc-300sat-7000km.zip** | Archived CSV or result data. |

**Typical use:**  
- Angular, many Nsat, many inclinations → build `best-fc-opencl`, run `best-fc-loop.sh`, then `joincsv` to get one big CSV.  
- J2, distance in km, specific radius (e.g. 7000 km) → build `best-j2-fc`, run `best-j2-fc-loop.sh` (or parallel), then `join-j2` to merge.

---

### `IAC2020-Martin/` — IAC 2020 version (single best FC per Nsat)

| File | Purpose |
|------|--------|
| **best-fc-cpu.c** | One inclination; finds **one** best FC per Nsat by **angular** separation. Output: Nsat, No, Nso, Nc, ang_dist [deg]. |
| **best-fc-opencl.c** | Same logic on GPU; one best FC per Nsat. CLI: Nsat_min, Nsat_max, incl, output file, GPU name. |
| **makefile** | Builds the CPU and OpenCL executables. |
| **abstract-martin-400.tex** | Paper abstract: FC slotting, angular separation, OpenCL, and the 25% reduction (even N_o, even N_so+N_c). |
| **presentation/** | Slides (TeX/PDF) and figures for the conference. |
| **instructions/** | Submission/presentation guidelines. |
| **joincsv.c** | Joins per-inclination CSVs (same idea as `best-fc/joincsv.c`). |
| **backup1/** | Older backups of C and makefile. |
| **fc*.zip**, **fc10k.csv**, etc. | Data from runs. |

Use this folder when you need the **exact** “one best FC per Nsat” formulation from the IAC 2020 work or to reproduce those results.

---

### `Martin MATLAB/` — MATLAB analysis and theory

| File | Purpose |
|------|--------|
| **min_angle2.m** | **Core function:** given (N_o, N_so, N_c, incl), returns the **minimum angular separation** over the repeat period (closed form, no propagation). Used by all “find best” scripts. |
| **find_best_Nc.m** | For fixed (N_o, N_so, incl), loops over N_c and returns best N_c and angle. |
| **find_best_incl.m** | For fixed (N_o, N_so, N_c), scans inclination and plots angle vs incl; finds best inclination. |
| **find_best_Nc_incl.m** | For (N_o, N_so), searches over N_c and inclination; returns best angle, N_c, and inclination. |
| **find_best_2dLFC.m** | For a given **N_sat**, loops over divisors N_o (N_so = N_sat/N_o), calls `find_best_Nc_incl`, returns best (angle, N_o, N_so, N_c, inclination). |
| **main_loop.m** | Runs `find_best_2dLFC` for a range of Nsat (e.g. 200–250), skips primes, plots N_o, N_so, N_c, inclination, and angle. |
| **Find_Nc.m** | Theory: given Ns, N_o, computes a candidate N_c via Diophantine relation (Nd, Np, Nc). |
| **diophantine.m** | Solves a·x + b·y = c (integer); returns [], [] if no solution. |
| **test1.m** | Small test/script. |
| **teoria1.pdf**, **teoria2.pdf**, **theory3.pdf** | Theory notes (PDF). |

Use this folder for **analytic** min angle, quick parameter sweeps, and plots without C or OpenCL.

---

### `programs-in-c/` — Standalone C experiments

| File | Purpose |
|------|--------|
| **mega1x.c** | **Random packing:** adds satellites with random (incl, RAAN, M0) that satisfy a minimum angular separation (e.g. 1°). Prints orbit params and max number of points. Uses same `angular_distance()` as other C codes. |
| **mega2x.c** | **Exhaustive check:** one inclination (e.g. 45°), one min angle (e.g. 1°); loops No, Nso, Nc and prints FCs with N_sat ≥ 1200 that pass the separation check. |
| **mega3x.c** | **Best FC by Nsat:** one inclination (e.g. 90°), one min angle; finds all FCs that meet the angle, sorts by N_sat, prints top 10. |
| **mega4x.c** | **3D / multi-inclination FC:** parameters (N_i, N_o, N_so, N_io, N_iso, N_oso). Searches over these and prints best FCs by total N_sat. |
| **best10.txt**, **mega1x_1deg*.txt** | Example text outputs from runs. |

No makefile; compile with `gcc -O2 -lm` (e.g. `gcc -O2 -lm -o mega1x mega1x.c`). Inclination and min angle are often hardcoded in `main()`.

---

### `David's Analysis/` — LaTeX and figures

| Content | Purpose |
|--------|--------|
| **dependency_inclination.tex** (.pdf) | Analysis of dependency on inclination. |
| **feasibility_slot_strategies.tex** (.pdf) | Feasibility of slotting strategies. |
| **sun-synchronous-limits.tex** (.pdf) | Sun-synchronous orbit limits. |
| ***.png** | Figures (e.g. a_s3, e_variation, deadband, dr, dv_1, inc_rel_1, tml7, dal7). |

No executable code; use for understanding the analysis and reusing figures or equations.

---

### `IAC2020-Martin/presentation/` — Conference slides

| Content | Purpose |
|--------|--------|
| **presentation.tex** (.pdf) | Main slide deck. |
| **fig1–fig5** (.eps, .pdf, .ggb, .ods) | Figures and sources. |
| **fc1.png**, **fc2.png**, **fc3.png** | FC illustrations. |

---

## Data flow (for AI / reuse)

1. **Angular separation, many Nsat and inclinations**  
   `best-fc-opencl` (or IAC2020 `best-fc-opencl`) → one CSV per inclination → `joincsv` → single wide CSV (Nsat × incl × best-k columns).

2. **J2, distance in km, one radius**  
   `best-j2-fc` → one CSV per inclination (e.g. `XX-j2.csv`) → `join-j2` → one merged CSV (e.g. best 10 FCs per Nsat per inclination, dmin in km).

3. **MATLAB-only**  
   `find_best_2dLFC(Nsat)` or `main_loop` → best (N_o, N_so, N_c, inclination, angle) for a range of Nsat; no CSV merge.

4. **One-off C experiments**  
   `mega1x`–`mega4x` write to stdout or small files; use as reference implementations or for custom incl/angle/parameter sets.

---

## Building and running (no code edits)

- **best-fc:**  
  `cd best-fc && make`  
  Then run e.g. `./best-j2-fc 1 30 7000.0 45.0 10 out.csv` or `./best-fc-opencl 1 2000 45.0 10 out.csv "GPU name"`.  
  Loop scripts: `./best-fc-loop.sh`, `./best-j2-fc-loop.sh` (adjust GPU name in the script if needed).

- **IAC2020-Martin:**  
  `cd IAC2020-Martin && make`  
  Run CPU or OpenCL with the argument order shown in the program’s usage message.

- **programs-in-c:**  
  `gcc -O2 -lm -o mega1x mega1x.c` (and similarly for mega2x, mega3x, mega4x). Run the binary; change inclination or min angle by editing the constants in `main()` and recompiling.

- **Martin MATLAB:**  
  Run in MATLAB; ensure `min_angle2.m` and `find_best_Nc_incl.m` are on the path when using `find_best_2dLFC` or `main_loop`.

---

## Summary for AI agents

- This repo is about **Flower Constellations** and **orbit packing**: (N_o, N_so, N_c) and optionally inclination/radius.
- **Angular** separation = altitude-independent slotting; **distance (km)** = J2 propagation in `best-j2-fc.c` only.
- **best-fc/** = main C pipeline (OpenCL angular + J2 distance + CSV join).  
- **IAC2020-Martin/** = same idea, one-best-FC-per-Nsat, for paper reproducibility.  
- **Martin MATLAB/** = analytic min angle and “best FC” search + plots.  
- **programs-in-c/** = standalone C (random, exhaustive, best-10, 3D FC).  
- **David's Analysis/** and **IAC2020-Martin/presentation/** = LaTeX and figures only.
- To reuse: pick the metric (angle vs distance), the platform (C/OpenCL vs MATLAB), and the output format (per-incl CSV vs merged CSV vs stdout); then follow the file and script names in this README.
