# Attention ROI Analysis: Technical Comparison Report

## Abstract

This report compares the earlier Phase 1 subset analysis, the current stricter Phase 2 analysis, and the published attention ROI result from the paper. The target comparison is the within-subject interaction between attention condition and region of interest on residualized EEG spectral exponent. Relative to Phase 1, Phase 2 introduces a much closer approximation to the published analysis by adding artifact removal, filtering, epoching, baseline correction, scalp current density, target-truncated windows, and spectral parameterization. Across the currently usable subset, the Phase 2 Python implementation produces the closest qualitative match to the paper, whereas the Phase 2 MATLAB implementation remains more weakly aligned. None of the subset-level results reproduce the paper's inferential result, which is expected given the small effective sample and remaining methodological differences.

## Analysis Objective

The target effect is the attention-by-ROI interaction on residualized EEG spectral exponent for a central region of interest composed of `FC1, FC2, Fz, C1, C2, Cz` and an occipital region of interest composed of `PO3, PO4, POz, O1, O2, Oz`. This comparison is important because the paper interprets the interaction as evidence that modality-selective attention modulates the aperiodic structure of EEG activity in a regionally specific manner. The published benchmark for this effect is `F(1,92) = 12.91, p = 0.0005, partial eta squared = 0.123`, implying that spectral exponents decrease under visual relative to auditory attention, with a larger decrease at occipital than at central electrodes.

## Methodological Overview

A preliminary approximation was implemented in Phase 1 as a compact version of the attention ROI analysis. This condition used the subset `sub-1`, `sub-3`, and `sub-5`, a fixed `0.6 to 3.2 s` post-onset window, a simple slope-style spectral estimate over `3 to 55 Hz`, and residualization against alpha power and trial number. MATLAB and Python implementations were both available and produced nearly identical numerical outputs, indicating that the results of this condition reflect the analytical approximation itself rather than language-specific behavior.

A stricter preprocessing and spectral estimation condition was applied in Phase 2 to move closer to the published method. This condition introduced ICA-based artifact removal, average reference, `0.05-100 Hz` FIR filtering, epoching from `-1 to 5 s` around auditory noise onset, baseline correction from `-1 to 0 s`, automated bad-epoch rejection, scalp current density transformation, and trial-wise windows extending from `600 ms` after onset to target onset. Spectral exponents were estimated with FOOOF/specparam-style parameterization over `3 to 55 Hz`, while alpha was handled separately. The exact published ROI definitions were retained. Under this stricter condition, `sub-1` and `sub-5` remained analyzable, whereas `sub-3` was excluded because no epochs survived the strict rejection path. Native implementations were again available in Python and MATLAB, although the MATLAB run required bounded ICA settings to complete reliably on the current system.

## Results

The paper provides the strongest point of reference for interpretation. Its reported ROI x Attention interaction, `F(1,92) = 12.91, p = 0.0005`, indicates a robust attentional modulation of spectral exponent with clear regional specificity. In directional terms, the paper implies that visual attention is associated with flatter spectra, particularly over occipital electrodes.

The Phase 1 approximation produced a weaker and only partially consistent pattern. The mean central delta was `-0.03656`, which is directionally compatible with the paper, but the mean occipital delta was `0.02177`, reversing the expected sign. The resulting mean interaction contrast was `0.05833`, and the pilot interaction statistic was `F(1,2) = 1.11, p = 0.402`. This indicates that the compact approximation captured part of the expected central effect but failed to recover the occipital component that is central to the published interpretation.

The Phase 2 Python implementation altered this pattern substantially. The mean central delta was `-0.04277` and the mean occipital delta was `-0.06374`, yielding a mean interaction contrast of `-0.02097` and a pilot interaction statistic of `F(1,1) = 1.27, p = 0.462`. Although the inferential result remained weak, the directional structure now matched the paper more closely: both regions showed decreases under visual attention, and the occipital decrease exceeded the central decrease. This is the strongest qualitative correspondence to the published result among the currently available reproductions.

The Phase 2 MATLAB implementation yielded a different pattern. The mean central delta was `0.19754`, while the mean occipital delta was `-0.01033`, resulting in an interaction contrast of `-0.20786` and a pilot interaction statistic of `F(1,1) = 0.93, p = 0.511`. The negative occipital effect moves in the expected direction, but the positive central effect does not. As a result, the MATLAB strict result is methodologically closer to the paper than the Phase 1 approximation, yet empirically less aligned with the published sign structure than the strict Python result.

The main numerical comparison is summarized below.

| Analysis | Subjects Used | Mean Central Delta | Mean Occipital Delta | Mean Interaction Contrast | ROI x Attention F | p |
|---|---:|---:|---:|---:|---:|---:|
| Paper | full cohort | negative | more negative | paper-consistent | 12.91 | 0.0005 |
| Phase 1 subset approximation | 3 | -0.0366 | 0.0218 | 0.0583 | 1.11 | 0.402 |
| Phase 2 strict Python | 2 | -0.0428 | -0.0637 | -0.0210 | 1.27 | 0.462 |
| Phase 2 strict MATLAB | 2 | 0.1975 | -0.0103 | -0.2079 | 0.93 | 0.511 |

## Comparative Analysis

The most important change from Phase 1 to Phase 2 is the behavior of the occipital effect. In the Phase 1 approximation, the occipital delta was positive, directly contradicting the published pattern. In the strict Python implementation, that value became negative and larger in magnitude than the central delta. This is not simply a numerical adjustment; it changes the qualitative interpretation of the subset from non-paper-like to paper-like. The stricter preprocessing and spectral parameterization therefore appear to matter directly for recovering the spatial structure of the reported effect.

The Phase 2 MATLAB result also differs substantially from Phase 1, but in a more mixed way. Its occipital effect moved toward the paper's expected direction, while its central effect moved away from it. Consequently, the stricter MATLAB condition improved methodological fidelity without producing as compelling a qualitative agreement as the strict Python implementation. The comparison across methods therefore suggests that the move from approximation to stricter analysis is scientifically meaningful, but that implementation details still affect the exact subset outcome.

Relative to the paper, all local analyses remain much weaker in inferential terms. However, significance is not the only criterion of interest in this comparison. The more informative question is whether the local implementations recover the expected directional structure of the published effect. On that criterion, the strict Python condition performs best, the strict MATLAB condition performs partially well, and the compact approximation performs least well.

## Discussion

The differences across conditions are most plausibly explained by methodological fidelity. The Phase 1 approximation relied on a simplified time window, a slope-style spectral estimate, and a reduced covariate model. Such a pipeline can preserve broad descriptive information while still missing the regionally specific spectral effects that define the paper's interpretation. By contrast, the stricter Phase 2 condition incorporated multiple elements that are likely to influence this comparison directly, including artifact removal, baseline treatment, scalp current density, target-truncated windows, and explicit separation of aperiodic structure from oscillatory peaks. The recovery of the expected sign pattern in the strict Python result suggests that these additions are not merely cosmetic refinements but important analytical steps.

The difference between the strict Python and strict MATLAB results also carries methodological implications. Both pipelines target the same conceptual analysis, yet they are not numerically identical. In the present case, the MATLAB implementation required bounded ICA settings to ensure convergence and completion, which likely affected data retention and subsequent summaries. This does not invalidate the MATLAB result, but it does show that cross-implementation agreement remains a nontrivial issue in subset-scale reproductions.

Several limitations remain important. The current analyses are based on a very small usable subset rather than the full cohort analyzed in the paper. Under strict rejection, `sub-3` was lost entirely, reducing the effective sample to two subjects in Phase 2. In addition, the shared export does not provide the trial-level auditory and visual stimulus exponent covariates used in the paper's residualization model. Finally, the original manual rejection decisions and ICA component selections are not recoverable from the available export. These limitations constrain the strength of any inferential claim, even though they do not prevent a meaningful directional comparison.

## Conclusion

The present comparison shows that methodological tightening materially changes the interpretation of the attention ROI analysis. The preliminary approximation captured only part of the expected pattern and failed to recover the published occipital effect. The stricter Phase 2 condition improved correspondence to the paper, especially in the Python implementation, where both central and occipital effects followed the expected direction and the occipital decrease exceeded the central decrease. The stricter MATLAB implementation remains useful as a native companion analysis, but under the current subset it does not align with the paper as closely as the Python result.

Taken together, these findings support a clear technical conclusion: the strict Python implementation currently provides the strongest subset-level comparison to the published attention ROI effect. Although this does not constitute a full replication, it demonstrates that a closer approximation to the paper's methodology can recover the expected qualitative structure of the result.

## Future Work

The most important remaining methodological gap is the absence of trial-level auditory and visual stimulus exponent covariates in the shared export. Incorporating those covariates would bring the residualization model much closer to the published analysis. Additional work should extend the current framework to the full usable cohort, improve alignment between the MATLAB and Python strict implementations, and further assess the effects of subject exclusion and ICA configuration on the stability of the recovered ROI pattern.

## Figures

### Phase 1 MATLAB

Group plot:

![Phase 1 MATLAB Group](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase1_subset_approximation\results\matlab\subset_attention_roi_group_plot.png)

Subject `sub-1`:

![Phase 1 MATLAB sub-1](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase1_subset_approximation\results\matlab\sub-1_attention_roi_plot.png)

Subject `sub-3`:

![Phase 1 MATLAB sub-3](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase1_subset_approximation\results\matlab\sub-3_attention_roi_plot.png)

Subject `sub-5`:

![Phase 1 MATLAB sub-5](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase1_subset_approximation\results\matlab\sub-5_attention_roi_plot.png)

### Phase 1 Python

Group plot:

![Phase 1 Python Group](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase1_subset_approximation\results\python\subset_attention_roi_group_plot.png)

Subject `sub-1`:

![Phase 1 Python sub-1](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase1_subset_approximation\results\python\sub-1_attention_roi_plot.png)

Subject `sub-3`:

![Phase 1 Python sub-3](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase1_subset_approximation\results\python\sub-3_attention_roi_plot.png)

Subject `sub-5`:

![Phase 1 Python sub-5](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase1_subset_approximation\results\python\sub-5_attention_roi_plot.png)

### Phase 2 MATLAB

Group plot:

![Phase 2 MATLAB Group](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase2_paper_faithful\results\matlab\phase2_strict_attention_roi_group_plot.png)

Subject `sub-1`:

![Phase 2 MATLAB sub-1](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase2_paper_faithful\results\matlab\sub-1_phase2_strict_attention_roi_plot.png)

Subject `sub-5`:

![Phase 2 MATLAB sub-5](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase2_paper_faithful\results\matlab\sub-5_phase2_strict_attention_roi_plot.png)

### Phase 2 Python

Group plot:

![Phase 2 Python Group](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase2_paper_faithful\results\python\phase2_strict_attention_roi_group_plot.png)

Subject `sub-1`:

![Phase 2 Python sub-1](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase2_paper_faithful\results\python\sub-1_phase2_strict_attention_roi_plot.png)

Subject `sub-5`:

![Phase 2 Python sub-5](C:\Users\rahat\OneDrive\Desktop\sccn\ds004010\analysis\phase2_paper_faithful\results\python\sub-5_phase2_strict_attention_roi_plot.png)
