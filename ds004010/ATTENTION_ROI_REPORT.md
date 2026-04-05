# Figure 3B Reproduction Report for `ds004010` (MAVIS)

## Goal

This report documents a focused reproduction effort for the selective-attention analysis corresponding to **Figure 3B** in Waschke et al. (2021), using the MAVIS dataset (`ds004010`).

The target effect described by the paper is the **ROI x Attention** interaction on the **residualized EEG spectral exponent**, where:

- ROI = `central` versus `occipital`
- Attention = `auditory` versus `visual`

The published result is reported as:

- `F(1,92) = 12.91`
- `p = 0.0005`

Our work here had three aims:

1. Understand the paper logic clearly and isolate the Figure 3B computation.
2. Recreate that logic in MATLAB in a compact, inspectable form.
3. Recreate the same pipeline again in pure Python, without MATLAB dependencies.

Because only a **3-subject subset** was used locally (`sub-1`, `sub-3`, `sub-5`), the present outputs are a **descriptive subset reproduction**, not a full statistical replication of the paper’s group-level ANOVA.

After the initial descriptive subset analysis, we also added a **pilot same-format interaction statistic** for the 3-subject subset. This yields a paper-style result in the form `F(1, df2) = ..., p = ...`, but it should be interpreted strictly as a **pilot subset statistic**, not as a replication of the published full-sample result.

## What The Paper Does

The paper’s Figure 3B analysis has a clear structure:

1. Compute **single-trial EEG spectral exponents** at each electrode.
2. For each participant and electrode, **residualize** EEG spectral exponent using multiple regression.
3. The paper states that the following covariates were controlled:
   - auditory stimulus exponent
   - visual stimulus exponent
   - alpha power
   - trial number
4. After residualization, average the residuals across trials separately for:
   - auditory attention
   - visual attention
5. Collapse electrodes into two ROIs:
   - central ROI: `FC1, FC2, Fz, C1, C2, Cz`
   - occipital ROI: `PO3, PO4, POz, O1, O2, Oz`
6. Test the resulting values with a **2 x 2 repeated-measures model**:
   - ROI (`central`, `occipital`)
   - Attention (`auditory`, `visual`)
7. Evaluate the key **ROI x Attention interaction**.

### Important paper details

From the paper text:

- Spectral exponents were fit between **3 and 55 Hz**
- Attention-related spectra were taken from **600 ms after stimulus onset to target onset**
- Alpha power was treated as a covariate
- The reported Figure 3B values are based on a **group analysis**, not a single subject

## What We Implemented

We built a compact reproduction pipeline that follows the same conceptual structure as Figure 3B:

1. Read each subject’s EEG `.set` file directly.
2. Read block onset labels from the BIDS `events.tsv`.
3. Identify attention blocks:
   - `Auditory attention block`
   - `Visual attention block`
   - and the dataset typo `Viusal attention block`
4. Use the paper’s Figure 3B ROIs:
   - Central: `FC1, FC2, Fz, C1, C2, Cz`
   - Occipital: `PO3, PO4, POz, O1, O2, Oz`
5. Extract the analysis window from **0.6 s to 3.2 s** after each block onset.
6. Average the ROI time series within each epoch.
7. Estimate a spectral slope proxy over **3 to 55 Hz**.
8. Estimate alpha power over **8 to 12 Hz**.
9. Residualize spectral slope using:
   - alpha power
   - trial number
10. Average residualized values into the four Figure 3B cells:
   - Central + Auditory
   - Central + Visual
   - Occipital + Auditory
   - Occipital + Visual

This yields the same basic Figure 3B structure as the paper, but at subset scale.

## How Our MATLAB Version Works

### Main MATLAB files

- [figure3b_subject_summary.m](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/figure3b_subject_summary.m)
- [run_figure3b_subset.m](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/run_figure3b_subset.m)
- [single_subject_figure3b_sub1.m](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/single_subject_figure3b_sub1.m)

### MATLAB logic

The MATLAB implementation is the reference version of our compact reproduction:

- It loads `.set` files directly as MAT-style data.
- It parses the BIDS event file to recover human-readable block labels.
- It computes ROI-level spectral slope and alpha power per epoch.
- It residualizes spectral slope with a linear model:
  - intercept
  - alpha power
  - z-scored trial number
- It writes:
  - one per-subject summary CSV
  - one per-subject epoch table
  - one per-subject plot
  - one subset-level summary CSV
  - one subset-level subject table
  - one subset-level plot

### MATLAB output location

All MATLAB outputs are stored in:

- [data/matlab_results](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/data/matlab_results)

This now includes:

- per-subject summaries
- per-subject epoch tables
- per-subject plots
- subset summary tables
- subset plot
- pilot same-format ANOVA table

## How The Pure Python Version Works

### Main Python files

- [python_code/run_figure3b_subset.py](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/python_code/run_figure3b_subset.py)
- [python_code/requirements.txt](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/python_code/requirements.txt)

### Python environment

A local virtual environment was created in:

- [\.venv](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/.venv)

The pure Python stack uses:

- `numpy`
- `scipy`
- `pandas`
- `matplotlib`

### Python logic

The Python implementation reproduces the same algorithmic steps without calling MATLAB:

1. Load `.set` data using `scipy.io.loadmat`
2. Load `events.tsv` using `pandas`
3. Match the same central and occipital ROI channels
4. Extract the same block-based 0.6 to 3.2 s windows
5. Compute spectral slope and alpha power with a native Welch-style PSD implementation
6. Residualize slope using `numpy.linalg.lstsq`
7. Save per-subject and group outputs to a Python-specific results folder

### Python output location

All pure Python outputs are stored in:

- [data/python_results](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/data/python_results)

This now includes:

- per-subject summaries
- per-subject epoch tables
- per-subject plots
- subset summary tables
- subset plot
- pilot same-format ANOVA table

## MATLAB Versus Python

The MATLAB and Python scripts now implement the same compact Figure 3B-style pipeline.

### Shared analysis behavior

- same subject subset: `sub-1`, `sub-3`, `sub-5`
- same ROIs
- same block parsing
- same 0.6 to 3.2 s time window
- same spectral fit band: `3 to 55 Hz`
- same alpha band: `8 to 12 Hz`
- same residualization covariates:
  - alpha power
  - trial number
- same final summary cells and interaction contrast

### Implementation differences

The two versions are structurally very close, but they differ in language-level details:

- MATLAB version:
  - uses native matrix operations and local helper functions
  - directly mirrors EEGLAB-style data handling
  - serves as the original compact reference implementation

- Python version:
  - uses `scipy.io.loadmat` for `.set` loading
  - uses `pandas` tables instead of MATLAB tables
  - uses `numpy.linalg.lstsq` instead of MATLAB backslash regression
  - uses `matplotlib` instead of MATLAB plotting

### Numerical agreement

The MATLAB and Python subset summaries match to floating-point precision. For example:

| Metric | MATLAB | Python |
|---|---:|---:|
| MeanCentralAuditory | 0.0182797270997913 | 0.018279727099791376 |
| MeanCentralVisual | -0.0182797270997914 | -0.018279727099791084 |
| MeanOccipitalAuditory | -0.0108865245674062 | -0.010886524567405402 |
| MeanOccipitalVisual | 0.0108865245674063 | 0.010886524567407081 |
| MeanCentralDelta | -0.0365594541995827 | -0.03655945419958246 |
| MeanOccipitalDelta | 0.0217730491348125 | 0.021773049134812483 |
| MeanInteractionContrast | 0.0583325033343952 | 0.058332503334394936 |

This close agreement is strong evidence that the Python implementation is a faithful recreation of the MATLAB logic.

The same is true for the new pilot same-format interaction statistic:

| Metric | MATLAB | Python |
|---|---:|---:|
| SubjectsUsed | 3 | 3 |
| DF1 | 1 | 1 |
| DF2 | 2 | 2 |
| MeanInteractionContrast | 0.0583325033343952 | 0.058332503334394936 |
| TValue | 1.05551928927463 | 1.055519289274629 |
| FValue | 1.11412097003083 | 1.114120970030818 |
| PValue | 0.401866075895801 | 0.4018660758958023 |
| PartialEtaSquared | 0.357764191164288 | 0.35776419116428615 |

## Subset Results

### Per-subject pure Python results

From [data/python_results/subset_figure3b_subject_results.csv](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/data/python_results/subset_figure3b_subject_results.csv):

| Subject | CentralAuditory | CentralVisual | OccipitalAuditory | OccipitalVisual | CentralDelta | OccipitalDelta | InteractionContrast |
|---|---:|---:|---:|---:|---:|---:|---:|
| sub-1 | 0.0364053897 | -0.0364053897 | 0.0137306638 | -0.0137306638 | -0.0728107793 | -0.0274613275 | 0.0453494518 |
| sub-3 | -0.0522593016 | 0.0522593016 | -0.0371423803 | 0.0371423803 | 0.1045186033 | 0.0742847605 | -0.0302338428 |
| sub-5 | 0.0706930933 | -0.0706930933 | -0.0092478572 | 0.0092478572 | -0.1413861865 | 0.0184957144 | 0.1598819010 |

### Group summary

From [data/python_results/subset_figure3b_group_summary.csv](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/data/python_results/subset_figure3b_group_summary.csv):

| Metric | Value |
|---|---:|
| MeanCentralAuditory | 0.0182797271 |
| MeanCentralVisual | -0.0182797271 |
| MeanOccipitalAuditory | -0.0108865246 |
| MeanOccipitalVisual | 0.0108865246 |
| MeanCentralDelta | -0.0365594542 |
| MeanOccipitalDelta | 0.0217730491 |
| MeanInteractionContrast | 0.0583325033 |
| SubjectsUsed | 3 |

### Pilot same-format interaction statistic

To produce a smaller same-format statistic analogous to the paper’s reported `ROI x Attention` result, we used the 2 x 2 within-subject structure of the subset data and evaluated the subject-wise **difference-of-differences**:

- `(OccipitalVisual - OccipitalAuditory) - (CentralVisual - CentralAuditory)`

For a 2 x 2 repeated-measures design, this interaction can be summarized by a one-sample test on that contrast across subjects, which can then be expressed in the same style as the paper using `F(1, df2)`.

From MATLAB:

- [data/matlab_results/subset_figure3b_pilot_anova.csv](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/data/matlab_results/subset_figure3b_pilot_anova.csv)

From Python:

- [data/python_results/subset_figure3b_pilot_anova.csv](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/data/python_results/subset_figure3b_pilot_anova.csv)

The result is the same in both implementations:

| Effect | SubjectsUsed | DF1 | DF2 | MeanInteractionContrast | TValue | FValue | PValue | PartialEtaSquared |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ROI x Attention | 3 | 1 | 2 | 0.0583325033 | 1.0555192893 | 1.1141209700 | 0.4018660759 | 0.3577641912 |

So the subset pilot statistic can be reported as:

- `ROI x Attention: F(1, 2) = 1.11, p = 0.402`

This is the correct same-format pilot result for the available 3-subject subset.

## How To Interpret These Results

At the subset level, both implementations produce the same descriptive pattern:

- central residualized exponent decreases from auditory to visual attention on average
- occipital residualized exponent increases from auditory to visual attention on average
- the resulting mean interaction contrast is positive: `0.05833`

This means the subset does show a crossover-like ROI x Attention pattern in the aggregated descriptive summary.

At the inferential pilot level, however, the effect is **not significant**:

- `F(1, 2) = 1.11`
- `p = 0.402`

That is not surprising, because the subset contains only 3 subjects and the subject-level interaction patterns are heterogeneous.

However, the per-subject patterns are not fully consistent:

- `sub-1` shows a positive interaction contrast
- `sub-3` shows a negative interaction contrast
- `sub-5` shows a positive interaction contrast

So this 3-subject subset is useful as a pipeline validation set, but not strong enough to stand in for the full paper-level analysis.

## Where Our Recreation Matches The Paper Well

- We focused on the exact Figure 3B logic rather than a different summary statistic.
- We used the same two ROIs reported in the paper.
- We used block-level auditory versus visual attention labels.
- We used the same core interpretation target: ROI x Attention on residualized spectral exponent.
- We now have both a MATLAB implementation and a fully independent pure Python implementation.
- MATLAB and Python produce essentially identical numbers.

## Where Our Recreation Still Differs From The Paper

This is the most important section scientifically.

### 1. We used only 3 subjects

The paper’s reported `F(1,92)` is a group result across many more participants. A 3-subject subset cannot reproduce that inferential statistic.

### 2. Our residualization is simpler

The paper residualizes EEG spectral exponent for:

- auditory stimulus exponent
- visual stimulus exponent
- alpha power
- trial number

Our compact scripts currently residualize only:

- alpha power
- trial number

This is a meaningful methodological difference.

### 3. We use a compact spectral-slope proxy

The paper uses a spectral parameterization approach to estimate EEG spectral exponent. Our scripts use a simpler log-log slope fit over Welch PSD estimates. This is conceptually similar but not identical.

### 4. We summarize descriptively, not inferentially

The paper’s final statistic is a repeated-measures model / ANOVA over the full cohort. Our current workflow now does estimate a **pilot same-format interaction statistic** for the 3-subject subset, but it still does not estimate the published full-cohort result.

### 5. The analysis window is simplified

The paper describes using a post-onset window beginning at 600 ms and ending at target onset. In our compact subset scripts, we use `0.6 to 3.2 s` as a practical fixed window aligned with the available event structure.

## Why This Still Matters

Even with those differences, the current project achieves something important:

- it isolates the paper’s key Figure 3B logic into a small, auditable workflow
- it shows that the logic can be reproduced cleanly in MATLAB
- it shows that the same logic can be ported to Python with essentially identical numeric output

That makes this a useful proof of:

- understanding of the paper’s computation
- ability to reorganize the data and code cleanly
- ability to implement and validate a MATLAB-to-Python port

## Recommended Message To A Professor

A fair summary would be:

> I focused on Figure 3B as requested and reconstructed the analysis logic around residualized EEG spectral exponent for central and occipital ROIs under auditory versus visual attention. I first implemented a compact MATLAB version on a 3-subject subset to validate the event parsing, ROI definitions, residualization, and condition summaries, then recreated the same workflow in pure Python. The MATLAB and Python results match to numerical precision, which gives confidence in the port. This is not yet a full replication of the published `F(1,92) = 12.91, p = 0.0005`, because the current run uses only a 3-subject subset and a simplified residualization model, but it demonstrates the Figure 3B pipeline end-to-end and makes the remaining gaps explicit.

If desired, that summary can now be sharpened slightly by adding the pilot subset statistic:

> On the 3-subject subset, the pilot ROI x Attention interaction was `F(1,2) = 1.11, p = 0.402`, which is not significant but is useful as a same-format subset benchmark.

## Files Produced

### MATLAB code

- [figure3b_subject_summary.m](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/figure3b_subject_summary.m)
- [run_figure3b_subset.m](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/run_figure3b_subset.m)
- [single_subject_figure3b_sub1.m](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/single_subject_figure3b_sub1.m)

### Python code

- [python_code/run_figure3b_subset.py](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/python_code/run_figure3b_subset.py)
- [python_code/requirements.txt](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/python_code/requirements.txt)

### Results

- MATLAB: [data/matlab_results](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/data/matlab_results)
- Python: [data/python_results](C:/Users/rahat/OneDrive/Desktop/sccn/ds004010/data/python_results)

## Bottom Line

We did not fully reproduce the paper’s published Figure 3B statistic.

What we did do is:

- extract the exact Figure 3B logic from the paper
- recreate it in a compact MATLAB analysis
- port the same workflow into pure Python
- verify that MATLAB and Python agree numerically
- produce a clean 3-subject subset result and organized outputs
- produce a same-format pilot interaction statistic in both MATLAB and Python:
  - `F(1,2) = 1.11, p = 0.402`

That is a strong technical progress point, and it makes the next gap very clear: scaling from the 3-subject descriptive subset to the full paper-level model.
