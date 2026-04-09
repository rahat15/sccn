# Phase 2: Paper-Faithful Rebuild

This folder contains the stricter Figure 3B reconstruction pass, aligned more closely with Waschke et al. (2021) while preserving Phase 1 as a separate approximation snapshot.

Implemented priorities:
- ICA-based artifact removal
- average reference
- `0.05-100 Hz` FIR filtering
- epoching from `-1 to 5 s` around auditory noise onset
- baseline correction using `-1 to 0 s`
- automated bad-epoch rejection
- scalp current density transform using reconstructed standard channel geometry
- trial-level analysis windows from `600 ms post-onset` to target onset
- early-target exclusion
- FOOOF/specparam-style spectral parameterization over `3-55 Hz`
- separate alpha handling
- residualization against alpha power and trial number
- exact central and occipital Figure 3B ROIs
- subject-level ROI x Attention summaries and QC outputs

Layout:
- `matlab_code/`: MATLAB implementation for the paper-faithful pipeline
- `python_code/`: Python implementation for the paper-faithful pipeline
- `notes/`: method notes, assumptions, and validation logs
- `reports/`: phase-specific report outputs
- `results/matlab/`: MATLAB-generated outputs
- `results/python/`: Python-generated outputs
- `archive/`: older and temporary result folders preserved during strict promotion

Nothing from Phase 1 should be edited in place. New work should be added here so both phases remain directly comparable.

Current entrypoints:
- MATLAB strict: `matlab_code/run_attention_roi_phase2_strict_subset.m`
- Python strict: `python_code/run_attention_roi_phase2_strict_subset.py`
- Earlier Phase 2 approximation entrypoints are still present but are no longer the canonical outputs.

Shared data:
- Both implementations read from the repository-root `data/` directory.
- Phase 2 writes only into `analysis/phase2_paper_faithful/results/...`.

Current outputs:
- Python canonical results are in `results/python/`.
- MATLAB canonical results are in `results/matlab/`.
- `sub-1` and `sub-5` are included in the strict subset result.
- `sub-3` is documented as excluded because the strict rejection path found no usable epochs.

Current best-available limitations:
- The shared BIDS export does not currently expose trial-level auditory and visual stimulus exponent metadata.
- The strict residualization therefore uses alpha power and trial number, not auditory and visual stimulus exponent covariates.
- Channel geometry is reconstructed from the labeled standard 10-20 channels because the export does not provide complete coordinates.
- MATLAB uses bounded ICA settings so the native pipeline finishes reproducibly on the current machine.
