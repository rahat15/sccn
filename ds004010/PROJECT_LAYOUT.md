# Project Layout

This file gives a stable overview of where preserved work lives and where new work should go.

## Shared data

- `data/`
  Source dataset and raw inputs shared across all phases.

## Analysis phases

- `analysis/phase1_subset_approximation/`
  Preserved subset-based Figure 3B approximation, including code, notes, reports, and outputs.
- `analysis/phase2_paper_faithful/`
  Strict Figure 3B reconstruction workspace with canonical Python and MATLAB outputs in `results/python/` and `results/matlab/`.

## Root-level files

The root-level MATLAB files are kept in place only for the original project utilities that are separate from the preserved phase-based attention ROI work.

Preservation rule:
- treat `analysis/phase1_subset_approximation/` as the preserved reference snapshot
- add all new Figure 3B work under `analysis/phase2_paper_faithful/`
- old and temporary Phase 2 outputs are preserved under `analysis/phase2_paper_faithful/archive/`
