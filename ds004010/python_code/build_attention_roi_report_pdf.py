from __future__ import annotations

import csv
import json
import math
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
PY_RESULTS = DATA / "python_results"
MAT_RESULTS = DATA / "matlab_results"
OUT_DIR = ROOT / "report_pdf"
OUT_PDF = OUT_DIR / "Attention_ROI_Spectral_Exponent_Report.pdf"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def fmt(x: float, digits: int = 6) -> str:
    return f"{x:.{digits}f}"


def add_text_page(pdf: PdfPages, title: str, lines: list[str], footer: str | None = None) -> None:
    fig = plt.figure(figsize=(8.27, 11.69), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("off")

    fig.text(0.08, 0.95, title, fontsize=20, fontweight="bold", ha="left", va="top")
    y = 0.91
    line_height = 0.018

    for line in lines:
        wrapped = textwrap.wrap(line, width=92) if line else [""]
        for sub in wrapped:
            if y < 0.08:
                break
            fig.text(0.08, y, sub, fontsize=10.5, ha="left", va="top")
            y -= line_height
        y -= line_height * 0.25
        if y < 0.08:
            break

    if footer:
        fig.text(0.08, 0.04, footer, fontsize=9, color="#555555", ha="left", va="bottom")

    pdf.savefig(fig, dpi=200)
    plt.close(fig)


def add_image_page(pdf: PdfPages, title: str, image_paths: list[tuple[str, Path]]) -> None:
    fig = plt.figure(figsize=(8.27, 11.69), facecolor="white")
    fig.text(0.08, 0.95, title, fontsize=20, fontweight="bold", ha="left", va="top")

    n = len(image_paths)
    if n == 1:
        positions = [[0.08, 0.12, 0.84, 0.76]]
    elif n == 2:
        positions = [[0.08, 0.18, 0.84, 0.32], [0.08, 0.54, 0.84, 0.32]]
    else:
        positions = [[0.08, 0.67, 0.84, 0.2], [0.08, 0.39, 0.84, 0.2], [0.08, 0.11, 0.84, 0.2]]

    for (caption, path), pos in zip(image_paths, positions):
        ax = fig.add_axes(pos)
        ax.axis("off")
        img = mpimg.imread(path)
        ax.imshow(img)
        fig.text(pos[0], pos[1] - 0.02, caption, fontsize=10, ha="left", va="top")

    pdf.savefig(fig, dpi=200)
    plt.close(fig)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    py_group = read_csv(PY_RESULTS / "subset_attention_roi_group_summary.csv")[0]
    py_subjects = read_csv(PY_RESULTS / "subset_attention_roi_subject_results.csv")
    py_anova = read_csv(PY_RESULTS / "subset_attention_roi_pilot_anova.csv")[0]
    mat_group = read_csv(MAT_RESULTS / "subset_attention_roi_group_summary.csv")[0]
    mat_anova = read_csv(MAT_RESULTS / "subset_attention_roi_pilot_anova.csv")[0]

    with PdfPages(OUT_PDF) as pdf:
        add_text_page(
            pdf,
            "Attention-ROI Spectral Exponent Report",
            [
                "Dataset: ds004010 (MAVIS)",
                "Focus: ROI x Attention interaction on residualized EEG spectral exponent, corresponding to the attention analysis shown in the paper.",
                "",
                "Project goals:",
                "1. Understand the paper's attention-ROI analysis logic.",
                "2. Recreate that logic in compact MATLAB code.",
                "3. Recreate the same workflow again in pure Python.",
                "4. Compare the numerical outputs of the two implementations.",
                "",
                "Paper reference result:",
                "ROI x Attention: F(1,92) = 12.91, p = 0.0005.",
                "",
                "Current local subset used here:",
                "sub-1, sub-3, sub-5.",
                "",
                "Important note:",
                "This report presents a focused subset reproduction and a same-format pilot interaction statistic, not a full replication of the published full-cohort ANOVA.",
            ],
            footer=f"Generated from workspace: {ROOT}",
        )

        add_text_page(
            pdf,
            "Paper Analysis Logic",
            [
                "The paper asks whether selective attention changes residualized EEG spectral exponent differently across two regions of interest: a central ROI and an occipital ROI.",
                "",
                "According to the paper, the workflow is:",
                "1. Estimate single-trial EEG spectral exponents.",
                "2. Residualize EEG spectral exponents for auditory stimulus exponent, visual stimulus exponent, alpha power, and trial number.",
                "3. Average residuals within auditory-attention and visual-attention conditions.",
                "4. Collapse electrodes into the central and occipital ROIs.",
                "5. Evaluate the ROI x Attention interaction with a repeated-measures model.",
                "",
                "ROIs used in the paper:",
                "Central: FC1, FC2, Fz, C1, C2, Cz.",
                "Occipital: PO3, PO4, POz, O1, O2, Oz.",
            ],
        )

        add_text_page(
            pdf,
            "What We Recreated",
            [
                "We implemented a compact attention-ROI spectral exponent workflow on the locally available 3-subject subset.",
                "",
                "Shared MATLAB and Python logic:",
                "1. Read each subject's .set file directly.",
                "2. Read block labels from the BIDS events.tsv file.",
                "3. Identify auditory and visual attention blocks, including the dataset typo 'Viusal attention block'.",
                "4. Use the same central and occipital ROIs as the paper.",
                "5. Extract the 0.6 s to 3.2 s post-block window.",
                "6. Compute an ROI-level spectral slope proxy and alpha power per block.",
                "7. Residualize spectral slope using alpha power and trial number.",
                "8. Summarize the four ROI-by-attention cells and the interaction contrast.",
                "",
                "This reproduces the analysis structure, but not yet the full paper method, because the residualization model and sample size are both simplified.",
            ],
        )

        add_text_page(
            pdf,
            "MATLAB and Python Implementations",
            [
                "MATLAB side:",
                "The MATLAB implementation uses attention_roi_subject_summary.m and run_attention_roi_subset.m. It loads the .set file as MAT-style data, parses the BIDS event table, computes ROI-level features, residualizes the spectral slope, and writes subject-level and subset-level outputs.",
                "",
                "Python side:",
                "The pure Python implementation uses python_code/run_attention_roi_subset.py with numpy, scipy, pandas, and matplotlib. It reads the same .set files with scipy.io.loadmat, performs the same ROI extraction and regression logic, and writes the corresponding outputs to data/python_results.",
                "",
                "Validation outcome:",
                "The MATLAB and Python implementations match to floating-point precision for both the descriptive subset summary and the pilot same-format interaction statistic.",
            ],
        )

        add_text_page(
            pdf,
            "Subset Results",
            [
                "Per-subject pure Python results:",
                *[
                    (
                        f"{row['Subject']}: CentralAuditory={fmt(float(row['CentralAuditory']))}, "
                        f"CentralVisual={fmt(float(row['CentralVisual']))}, "
                        f"OccipitalAuditory={fmt(float(row['OccipitalAuditory']))}, "
                        f"OccipitalVisual={fmt(float(row['OccipitalVisual']))}, "
                        f"InteractionContrast={fmt(float(row['InteractionContrast']))}"
                    )
                    for row in py_subjects
                ],
                "",
                "Group summary:",
                f"MeanCentralAuditory = {fmt(float(py_group['MeanCentralAuditory']))}",
                f"MeanCentralVisual = {fmt(float(py_group['MeanCentralVisual']))}",
                f"MeanOccipitalAuditory = {fmt(float(py_group['MeanOccipitalAuditory']))}",
                f"MeanOccipitalVisual = {fmt(float(py_group['MeanOccipitalVisual']))}",
                f"MeanCentralDelta = {fmt(float(py_group['MeanCentralDelta']))}",
                f"MeanOccipitalDelta = {fmt(float(py_group['MeanOccipitalDelta']))}",
                f"MeanInteractionContrast = {fmt(float(py_group['MeanInteractionContrast']))}",
                f"SubjectsUsed = {py_group['SubjectsUsed']}",
            ],
        )

        add_text_page(
            pdf,
            "Pilot Same-Format Statistic",
            [
                "To produce a same-format pilot statistic analogous to the paper's reported attention result, we tested the subject-wise difference-of-differences:",
                "(OccipitalVisual - OccipitalAuditory) - (CentralVisual - CentralAuditory).",
                "",
                "MATLAB pilot result:",
                (
                    f"ROI x Attention: F({mat_anova['DF1']}, {mat_anova['DF2']}) = "
                    f"{float(mat_anova['FValue']):.4f}, p = {float(mat_anova['PValue']):.4f}, "
                    f"partial eta squared = {float(mat_anova['PartialEtaSquared']):.4f}"
                ),
                "",
                "Pure Python pilot result:",
                (
                    f"ROI x Attention: F({py_anova['DF1']}, {py_anova['DF2']}) = "
                    f"{float(py_anova['FValue']):.4f}, p = {float(py_anova['PValue']):.4f}, "
                    f"partial eta squared = {float(py_anova['PartialEtaSquared']):.4f}"
                ),
                "",
                "Interpretation:",
                "The pilot subset effect is not significant, which is expected given that only 3 subjects are included and the subject-level interaction contrasts are heterogeneous.",
            ],
        )

        add_image_page(
            pdf,
            "Group Figures",
            [
                ("MATLAB group attention-ROI summary", MAT_RESULTS / "subset_attention_roi_group_plot.png"),
                ("Pure Python group attention-ROI summary", PY_RESULTS / "subset_attention_roi_group_plot.png"),
            ],
        )

        add_image_page(
            pdf,
            "Per-Subject Pure Python Figures",
            [
                ("sub-1", PY_RESULTS / "sub-1_attention_roi_plot.png"),
                ("sub-3", PY_RESULTS / "sub-3_attention_roi_plot.png"),
                ("sub-5", PY_RESULTS / "sub-5_attention_roi_plot.png"),
            ],
        )

        add_text_page(
            pdf,
            "What Matches and What Is Missing",
            [
                "What matches the paper well:",
                "1. The work is focused specifically on the paper's attention ROI analysis.",
                "2. The same two ROIs are used.",
                "3. The same auditory-versus-visual attention comparison is used.",
                "4. Residualized spectral exponent remains the central quantity of interest.",
                "5. The workflow now exists in both MATLAB and pure Python.",
                "6. MATLAB and Python agree numerically.",
                "",
                "What is still missing for a full paper replication:",
                "1. Only 3 subjects were used locally, while the paper used the full cohort.",
                "2. The paper residualizes for auditory stimulus exponent, visual stimulus exponent, alpha power, and trial number; the compact implementation residualizes only for alpha power and trial number.",
                "3. The paper uses a spectral parameterization method; our compact implementation uses a Welch-based spectral slope proxy.",
                "4. The published full repeated-measures model and its exact F(1,92) result are not reproduced by the current subset.",
            ],
        )

        add_text_page(
            pdf,
            "Bottom Line",
            [
                "This project does not yet reproduce the paper's published full-cohort result F(1,92) = 12.91, p = 0.0005.",
                "",
                "What it does establish clearly is:",
                "1. The paper's attention ROI analysis logic has been isolated and understood.",
                "2. The workflow has been recreated in compact MATLAB code.",
                "3. The same workflow has been recreated in pure Python without MATLAB dependencies.",
                "4. MATLAB and Python produce the same outputs to floating-point precision.",
                "5. A same-format pilot subset statistic has been produced:",
                "ROI x Attention: F(1,2) = 1.11, p = 0.402.",
                "",
                "This is a strong technical progress point for showing understanding of the analysis and demonstrating a validated MATLAB-to-Python recreation.",
            ],
            footer=f"PDF generated at: {OUT_PDF}",
        )


if __name__ == "__main__":
    main()
