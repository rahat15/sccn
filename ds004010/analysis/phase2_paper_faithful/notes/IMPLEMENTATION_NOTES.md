# Phase 2 Implementation Notes

This phase keeps the shared dataset at the repository root in `data/` and writes the active strict outputs under `analysis/phase2_paper_faithful/results/`.

Implemented upgrades relative to Phase 1:
- ICA-based artifact removal in both Python and MATLAB
- average reference
- `0.05-100 Hz` FIR filtering
- epoching from `-1 to 5 s` around auditory noise onset
- baseline correction from `-1 to 0 s`
- automated bad-epoch rejection
- scalp current density transform using reconstructed standard montage coordinates
- trial-level analysis windows from `600 ms post-onset` to first target onset when available
- early-target exclusion logic
- mirror padding before spectral estimation
- FOOOF/specparam-style spectral parameterization over `3-55 Hz`
- separate alpha handling
- residualization using alpha power and trial number
- exact central and occipital Figure 3B ROIs
- subject-level ROI x Attention summaries
- QC summaries per subject and across the run

Active outputs:
- Python: `../results/python/`
- MATLAB: `../results/matlab/`
- Archived old/temp outputs: `../archive/`

Subject status:
- `sub-1`: included
- `sub-3`: excluded because no epochs survived the strict rejection path
- `sub-5`: included

Important limitations:
- The shared BIDS export does not currently expose trial-level auditory and visual stimulus exponent metadata.
- Phase 2 therefore does not yet residualize against auditory and visual stimulus exponents.
- MATLAB and Python are native implementations, not byte-identical ports, so their strict outputs differ numerically.
- MATLAB uses bounded ICA settings to make the native run finish on the current machine.

This means Phase 2 is now materially closer to the paper than Phase 1, while still making the remaining data-availability gap explicit.
