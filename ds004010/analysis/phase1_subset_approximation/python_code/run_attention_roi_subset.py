from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.stats import f as f_dist


DEFAULT_SUBJECTS = ["sub-1", "sub-3", "sub-5"]
CENTRAL_LABELS = ["FC1", "FC2", "Fz", "C1", "C2", "Cz"]
OCCIPITAL_LABELS = ["PO3", "PO4", "POz", "O1", "O2", "Oz"]


def load_subject_mat(subject_dir: Path) -> dict:
    sid = subject_dir.name
    set_path = subject_dir / f"{sid}_task-MAVIS_eeg.set"
    return loadmat(set_path, squeeze_me=True, struct_as_record=False)


def load_subject_events(subject_dir: Path) -> pd.DataFrame:
    sid = subject_dir.name
    events_path = subject_dir / f"{sid}_task-MAVIS_events.tsv"
    return pd.read_csv(events_path, sep="\t")


def chan_labels(chanlocs: np.ndarray) -> list[str]:
    return [str(ch.labels) for ch in np.atleast_1d(chanlocs)]


def find_roi_indices(chanlocs: np.ndarray, roi_labels: list[str]) -> np.ndarray:
    labels = [label.lower() for label in chan_labels(chanlocs)]
    idx = [i for i, label in enumerate(labels) if label in {x.lower() for x in roi_labels}]
    if not idx:
        raise ValueError(f"ROI labels not found: {roi_labels}")
    return np.asarray(sorted(set(idx)), dtype=int)


def classify_attention(value: str) -> str:
    text = str(value).lower()
    if "auditory attention block" in text:
        return "Auditory"
    if "visual attention block" in text or "viusal attention block" in text:
        return "Visual"
    return "Unknown"


def basic_zscore(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    std = values.std(ddof=1)
    if std == 0 or np.isnan(std):
        return np.zeros_like(values)
    return (values - values.mean()) / std


def simple_welch(x: np.ndarray, fs: float, nperseg: int, noverlap: int) -> tuple[np.ndarray, np.ndarray]:
    x = np.asarray(x, dtype=float).reshape(-1)
    step = nperseg - noverlap
    if step <= 0:
        raise ValueError("nperseg must be greater than noverlap")

    if len(x) < nperseg:
        nperseg = len(x)
    starts = list(range(0, len(x) - nperseg + 1, step))
    if not starts:
        starts = [0]

    win = np.hanning(nperseg)
    win_power = np.sum(win ** 2)
    nfft = 1 << int(math.ceil(math.log2(max(1, nperseg))))
    accum = np.zeros(nfft // 2 + 1, dtype=float)

    for start in starts:
        seg = x[start : start + nperseg] * win
        spectrum = np.fft.rfft(seg, n=nfft)
        power = (np.abs(spectrum) ** 2) / (fs * win_power)
        if nfft > 2:
            power[1:-1] *= 2
        accum += power

    pxx = accum / len(starts)
    freqs = np.fft.rfftfreq(nfft, d=1.0 / fs)
    return pxx, freqs


def slope_and_alpha(x: np.ndarray, fs: float) -> tuple[float, float]:
    x = np.asarray(x, dtype=float).reshape(-1)
    if x.size < 64:
        return np.nan, np.nan

    t = np.arange(x.size, dtype=float)
    coeffs = np.polyfit(t, x, 1)
    detrended = x - np.polyval(coeffs, t)

    nperseg = min(512, max(64, x.size // 2))
    noverlap = nperseg // 2
    pxx, freqs = simple_welch(detrended, fs, nperseg, noverlap)

    fit_mask = (freqs >= 3) & (freqs <= 55)
    alpha_mask = (freqs >= 8) & (freqs <= 12)
    lf = np.log10(freqs[fit_mask])
    lp = np.log10(np.maximum(pxx[fit_mask], np.finfo(float).tiny))
    slope = np.polyfit(lf, lp, 1)[0]
    alpha_power = np.log10(np.maximum(pxx[alpha_mask], np.finfo(float).tiny)).mean()
    return float(slope), float(alpha_power)


def residualize(y: np.ndarray, alpha: np.ndarray, trial_num: np.ndarray) -> np.ndarray:
    X = np.column_stack([np.ones(len(y)), alpha.astype(float), basic_zscore(trial_num.astype(float))])
    beta, *_ = np.linalg.lstsq(X, y.astype(float), rcond=None)
    return y - X @ beta


def compute_subject_summary(subject_dir: Path, results_dir: Path) -> dict:
    sid = subject_dir.name
    mat = load_subject_mat(subject_dir)
    events = load_subject_events(subject_dir)
    data = np.asarray(mat["data"], dtype=float)
    srate = float(np.asarray(mat["srate"]).squeeze())
    pnts = int(np.asarray(mat["pnts"]).squeeze())
    chanlocs = np.atleast_1d(mat["chanlocs"])

    central_idx = find_roi_indices(chanlocs, CENTRAL_LABELS)
    occipital_idx = find_roi_indices(chanlocs, OCCIPITAL_LABELS)

    block_mask = events["value"].astype(str).str.lower().isin(
        ["auditory attention block", "visual attention block", "viusal attention block"]
    )
    blocks = events.loc[block_mask, ["sample", "value"]].drop_duplicates().reset_index(drop=True)

    win_start = round(0.6 * srate)
    win_end = round(3.2 * srate)

    rows: list[dict] = []
    for epoch_num, row in enumerate(blocks.itertuples(index=False), start=1):
        attention = classify_attention(row.value)
        block_sample = int(row.sample) + 1
        start = block_sample + win_start
        stop = block_sample + win_end
        if start < 1 or stop > pnts:
            continue

        central_ts = data[central_idx, start - 1 : stop].mean(axis=0)
        occipital_ts = data[occipital_idx, start - 1 : stop].mean(axis=0)
        central_slope, central_alpha = slope_and_alpha(central_ts, srate)
        occipital_slope, occipital_alpha = slope_and_alpha(occipital_ts, srate)
        rows.append(
            {
                "Epoch": epoch_num,
                "Attention": attention,
                "CentralSlope": central_slope,
                "OccipitalSlope": occipital_slope,
                "CentralAlpha": central_alpha,
                "OccipitalAlpha": occipital_alpha,
            }
        )

    epoch_table = pd.DataFrame(rows)
    epoch_table = epoch_table.loc[epoch_table["Attention"] != "Unknown"].dropna().reset_index(drop=True)
    if len(epoch_table) < 4:
        raise ValueError(f"Too few valid block epochs after processing for {sid}")

    epoch_table["CentralResid"] = residualize(
        epoch_table["CentralSlope"].to_numpy(),
        epoch_table["CentralAlpha"].to_numpy(),
        epoch_table["Epoch"].to_numpy(),
    )
    epoch_table["OccipitalResid"] = residualize(
        epoch_table["OccipitalSlope"].to_numpy(),
        epoch_table["OccipitalAlpha"].to_numpy(),
        epoch_table["Epoch"].to_numpy(),
    )

    aud = epoch_table["Attention"] == "Auditory"
    vis = epoch_table["Attention"] == "Visual"
    if not aud.any() or not vis.any():
        raise ValueError(f"{sid} lacks both attention conditions")

    summary = pd.DataFrame(
        {
            "ROI": ["Central", "Central", "Occipital", "Occipital"],
            "Attention": ["Auditory", "Visual", "Auditory", "Visual"],
            "MeanResidualExponent": [
                epoch_table.loc[aud, "CentralResid"].mean(),
                epoch_table.loc[vis, "CentralResid"].mean(),
                epoch_table.loc[aud, "OccipitalResid"].mean(),
                epoch_table.loc[vis, "OccipitalResid"].mean(),
            ],
            "EpochCount": [int(aud.sum()), int(vis.sum()), int(aud.sum()), int(vis.sum())],
        }
    )

    summary_path = results_dir / f"{sid}_attention_roi_summary.csv"
    epoch_path = results_dir / f"{sid}_attention_roi_epoch_table.csv"
    fig_path = results_dir / f"{sid}_attention_roi_plot.png"
    summary.to_csv(summary_path, index=False)
    epoch_table.to_csv(epoch_path, index=False)
    make_single_plot(epoch_table, sid, fig_path)

    return {
        "Subject": sid,
        "CentralAuditory": float(epoch_table.loc[aud, "CentralResid"].mean()),
        "CentralVisual": float(epoch_table.loc[vis, "CentralResid"].mean()),
        "OccipitalAuditory": float(epoch_table.loc[aud, "OccipitalResid"].mean()),
        "OccipitalVisual": float(epoch_table.loc[vis, "OccipitalResid"].mean()),
    }


def make_single_plot(epoch_table: pd.DataFrame, sid: str, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 7), facecolor="white")
    central_color = (0.76, 0.31, 0.74)
    occipital_color = (0.39, 0.79, 0.77)
    rng = np.random.default_rng(1)

    def jitter(n: int) -> np.ndarray:
        return 0.06 * rng.standard_normal(n)

    aud_c = epoch_table.loc[epoch_table["Attention"] == "Auditory", "CentralResid"].to_numpy()
    vis_c = epoch_table.loc[epoch_table["Attention"] == "Visual", "CentralResid"].to_numpy()
    aud_o = epoch_table.loc[epoch_table["Attention"] == "Auditory", "OccipitalResid"].to_numpy()
    vis_o = epoch_table.loc[epoch_table["Attention"] == "Visual", "OccipitalResid"].to_numpy()

    ax.scatter(np.full(len(aud_c), 1 - 0.08) + jitter(len(aud_c)), aud_c, s=120, color=central_color, alpha=0.45)
    ax.scatter(np.full(len(vis_c), 2 - 0.08) + jitter(len(vis_c)), vis_c, s=120, color=central_color, alpha=0.45)
    ax.scatter(np.full(len(aud_o), 1 + 0.08) + jitter(len(aud_o)), aud_o, s=120, color=occipital_color, alpha=0.45)
    ax.scatter(np.full(len(vis_o), 2 + 0.08) + jitter(len(vis_o)), vis_o, s=120, color=occipital_color, alpha=0.45)

    ax.plot([0.92, 1.92], [aud_c.mean(), vis_c.mean()], color=central_color, linewidth=3)
    ax.plot([1.08, 2.08], [aud_o.mean(), vis_o.mean()], color=occipital_color, linewidth=3)
    ax.plot([0.82, 1.02], [aud_c.mean(), aud_c.mean()], color="black", linewidth=4)
    ax.plot([1.82, 2.02], [vis_c.mean(), vis_c.mean()], color="black", linewidth=4)
    ax.plot([0.98, 1.18], [aud_o.mean(), aud_o.mean()], color="black", linewidth=4)
    ax.plot([1.98, 2.18], [vis_o.mean(), vis_o.mean()], color="black", linewidth=4)

    ax.set_xlim(0.5, 2.5)
    ax.set_xticks([1, 2], ["Auditory", "Visual"])
    ax.set_ylabel("Residualized EEG spectral exponent (proxy)")
    ax.set_title(f"{sid} attention-ROI spectral exponent summary")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def make_group_plot(results: pd.DataFrame, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 7), facecolor="white")
    central_color = (0.76, 0.31, 0.74)
    occipital_color = (0.39, 0.79, 0.77)

    for row in results.itertuples(index=False):
        ax.plot([1, 2], [row.CentralAuditory, row.CentralVisual], color=(*central_color, 0.45), linewidth=2)
        ax.plot([1, 2], [row.OccipitalAuditory, row.OccipitalVisual], color=(*occipital_color, 0.45), linewidth=2)
        ax.scatter([1, 2], [row.CentralAuditory, row.CentralVisual], s=90, color=central_color, alpha=0.6)
        ax.scatter([1, 2], [row.OccipitalAuditory, row.OccipitalVisual], s=90, color=occipital_color, alpha=0.6)

    ax.plot([1, 2], [results["CentralAuditory"].mean(), results["CentralVisual"].mean()], color="black", linewidth=4)
    ax.plot([1, 2], [results["OccipitalAuditory"].mean(), results["OccipitalVisual"].mean()], color="black", linewidth=4)
    ax.set_xlim(0.8, 2.2)
    ax.set_xticks([1, 2], ["Auditory", "Visual"])
    ax.set_ylabel("Residualized EEG spectral exponent (proxy)")
    ax.set_title(f"Subset attention-ROI spectral exponent summary (n = {len(results)})")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def read_csv_rows(path: Path) -> list[dict]:
    return pd.read_csv(path).to_dict(orient="records")


def compute_pilot_anova(results: pd.DataFrame) -> pd.DataFrame:
    contrast = results["InteractionContrast"].to_numpy(dtype=float)
    n = len(contrast)
    if n < 2:
        raise ValueError("Need at least 2 subjects for a pilot interaction statistic")

    df1 = 1
    df2 = n - 1
    mean_contrast = float(contrast.mean())
    sd = float(contrast.std(ddof=1))
    se = sd / math.sqrt(n)
    t_value = mean_contrast / se
    f_value = t_value ** 2
    p_value = float(f_dist.sf(f_value, df1, df2))
    partial_eta_squared = (df1 * f_value) / (df1 * f_value + df2)

    return pd.DataFrame(
        [
            {
                "Effect": "ROI x Attention",
                "SubjectsUsed": n,
                "DF1": df1,
                "DF2": df2,
                "MeanInteractionContrast": mean_contrast,
                "TValue": t_value,
                "FValue": f_value,
                "PValue": p_value,
                "PartialEtaSquared": partial_eta_squared,
            }
        ]
    )


def main() -> int:
    workspace = Path(__file__).resolve().parents[1]
    dataset_dir = workspace / "data"
    results_dir = dataset_dir / "python_results"
    results_dir.mkdir(parents=True, exist_ok=True)

    subject_rows = []
    for sid in DEFAULT_SUBJECTS:
        subject_rows.append(compute_subject_summary(dataset_dir / sid, results_dir))

    results = pd.DataFrame(subject_rows)
    results["CentralDelta"] = results["CentralVisual"] - results["CentralAuditory"]
    results["OccipitalDelta"] = results["OccipitalVisual"] - results["OccipitalAuditory"]
    results["InteractionContrast"] = results["OccipitalDelta"] - results["CentralDelta"]

    group_summary = pd.DataFrame(
        [
            {
                "MeanCentralAuditory": results["CentralAuditory"].mean(),
                "MeanCentralVisual": results["CentralVisual"].mean(),
                "MeanOccipitalAuditory": results["OccipitalAuditory"].mean(),
                "MeanOccipitalVisual": results["OccipitalVisual"].mean(),
                "MeanCentralDelta": results["CentralDelta"].mean(),
                "MeanOccipitalDelta": results["OccipitalDelta"].mean(),
                "MeanInteractionContrast": results["InteractionContrast"].mean(),
                "SubjectsUsed": len(results),
            }
        ]
    )
    pilot_anova = compute_pilot_anova(results)

    subject_csv = results_dir / "subset_attention_roi_subject_results.csv"
    group_csv = results_dir / "subset_attention_roi_group_summary.csv"
    group_plot = results_dir / "subset_attention_roi_group_plot.png"
    anova_csv = results_dir / "subset_attention_roi_pilot_anova.csv"
    summary_json = results_dir / "attention_roi_python_run_summary.json"

    results.to_csv(subject_csv, index=False)
    group_summary.to_csv(group_csv, index=False)
    pilot_anova.to_csv(anova_csv, index=False)
    make_group_plot(results, group_plot)

    payload = {
        "implementation": "pure_python",
        "subjects_requested": DEFAULT_SUBJECTS,
        "subject_results_csv": str(subject_csv),
        "group_summary_csv": str(group_csv),
        "group_plot_png": str(group_plot),
        "pilot_anova_csv": str(anova_csv),
        "subject_rows": read_csv_rows(subject_csv),
        "group_rows": read_csv_rows(group_csv),
        "pilot_anova_rows": read_csv_rows(anova_csv),
    }
    summary_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print(f"Pure Python attention-ROI subset run completed for: {', '.join(DEFAULT_SUBJECTS)}")
    print(f"Subject results: {subject_csv}")
    print(f"Group summary:   {group_csv}")
    print(f"Group plot:      {group_plot}")
    print(f"Pilot ANOVA:     {anova_csv}")
    print(f"JSON summary:    {summary_json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
