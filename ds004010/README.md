# ds004010 — MAVIS (Visual vs Auditory attention blocks)
This folder computes a per-subject effect (Visual − Auditory) using the **spectral exponent (1/f slope)** over a parieto-occipital ROI.

---

## Preprocessing: paper vs. this code
| Step | Processing (from paper) | Comments (what differs in this code) |
|---|---|---|
| Recording | 64-channel EEG, **1000 Hz**, BrainProducts; artifacts removed using independent component analysis based on power spectra, time-series, topography and dipole fit. | Standard EEG preprocessing as described |
| Bandpass | **0.05–100 Hz** acausal FIR (order 207). | We use **1.0–45.0 Hz** instead |
| Re-referencing | Average reference applied | `parameters.m` sets `preproc.rereference = 'average'` (correct field name) |
| Epoching | Trials: **−1 to +5 s** relative to **noise onset (trial start)**; baseline = **−1…0 s**. | We epoch on **attention block** onsets using triggers `{'Viusal attention block', 'Visual attention block', 'Auditory attention block'}` with window **[−0.2, 3.2] s**. **No baseline** correction (`preproc.baseline = []`). |
| Trial rejection | Visual inspection; a few trials rejected per subject. | None implemented (no amplitude thresholds / visual reject). |

## Effect size calculation
| Step | Processing (from paper) | Comments (what differs in this code) |
|---|---|---|
| CSD transform | Convert time series to **scalp current density** before spectra. | Not applied. We operate on average-referenced sensor data. |
| Spectral estimation | Single-trial Welch spectra **1–100 Hz**, **0.5 Hz** resolution; spectra computed in **0.6 s after noise onset → pre-target** window; mirror padding used. | We average **ROI time series** per epoch, detrend, use Welch with adaptive `nperseg` and compute **slope** from **2–40 Hz** **excluding 8–13 Hz (alpha)**, on **0.6–3.2 s** within the available epoch (clamped). No mirror padding. |
| Alpha control | Paper controls for alpha explicitly (parameterization / covariates). | We **exclude 8–13 Hz** from the slope fit; no explicit covariate/FOOOF control. |
| Statistics / Readout | Attention effects analysed with ROI × Attention in mixed models; occipital flattening during visual attention emphasized. | We compute **Hedges' g (Visual − Auditory)** on per-epoch ROI slopes. |

---

## Effect metric implemented here
- **ROI:** PO7, PO3, POz, PO4, PO8, Pz, Oz, O1, O2 (case-insensitive exact label matches)
- **Time window for slope:** 0.6–3.2 s post block onset (clamped to available times)  
- **Fit band:** 2–40 Hz, with 8–13 Hz excluded (alpha)
- **Effect size:** Hedges' g of slope (Visual − Auditory), requires ≥2 valid epochs per condition; returns `NaN` with warnings if insufficient data

---

## Key methodology notes
- **Block-based analysis:** Unlike trial-by-trial designs, this task manipulates attention at the block level, with participants attending to one modality for entire blocks of trials
- **Spectral exponent interpretation:** Lower exponents (flatter 1/f slope) indicate increased excitation/inhibition ratio; paper shows visual attention flattens spectra over occipital regions
- **Time window rationale:** 0.6–3.2 s window avoids early evoked responses while capturing sustained attention effects throughout the block