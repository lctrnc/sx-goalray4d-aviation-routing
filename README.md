# SX-GoalRay4D (v2.0 — Audited 4D Civil Aviation Storm-Avoidance Release)

**Author:** Andrés Sebastián Pirolo (ORCID: 0009-0004-3899-1222)  
**Concept DOI:** https://doi.org/10.5281/zenodo.24567149  
**Date:** November 26, 2026  

## Overview
This Zenodo repository accompanies the manuscript:
> *Anisotropic Sparse Sub-Lattice Gating for Real-Time 4D Space-Time Storm-Avoidance Routing in Civil Aviation*

All evaluated planners (`A*-4D`, canonical `SIPP` [ICRA 2011], `AA-SIPP` [ICAPS 2017], and six `SX-GoalRay4D` sub-lattice gates) are benchmarked on unbiased `A*`-selected strictly obstructed fixed-wing routes across a moving squall line and two real NOAA NEXRAD composite reflectivity events (`2023-06-29 Midwest Derecho` and `2024-05-06 OK/TX Severe Outbreak`, >=40 dBZ extruded to Flight Levels), audited with an independent 8-subsample both-slice (`t` and `t+1`) 4D validator (`IndCols = 0`).

## Package Contents
- `Pirolo2026_SX_GoalRay4D_v2.pdf` — Final audited v2.0 manuscript (standalone Title Page, qualitative Abstract, Nature-style Introduction, formal propositions, pseudocode, figures, and benchmarks).
- `latex/Pirolo2026_SX_GoalRay4D_v2.tex` & `latex/fig*` — Complete compilable LaTeX source and figures.
- `code/sx_goalray4d_definitive.cpp` — Standalone C++17 benchmark (A*-4D, Canonical SIPP, AA-SIPP, 6 SX-GoalRay4D gates, independent validator, prioritized multi-aircraft deconfliction).
- `notebooks/SX_GoalRay4D_Definitive_Colab.ipynb` — One-click Google Colab reproduction notebook (downloads both real NOAA NEXRAD events from IEM, compiles with `g++ -O3 -std=c++17`, and runs all 3 scenarios).
- `results/aviation_4d_definitive_summary.csv` — Complete 3-scenario summary table (mean, median, IQR, length ratio, `IndCols=0`).
- `LICENSE.txt` — PolyForm Noncommercial License 1.0.0 + Statement of Prior Art.
- `DISCLAIMER.txt` — Research software and aviation safety disclaimer.

## Licensing
- **Manuscript text:** CC BY-NC-ND 4.0.
- **Source code and notebooks:** PolyForm Noncommercial License 1.0.0 (https://polyformproject.org/licenses/noncommercial/1.0.0). Commercial licensing inquiries: `lctrnc1@gmail.com`.
