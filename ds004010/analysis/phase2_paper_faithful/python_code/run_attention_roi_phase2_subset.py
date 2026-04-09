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
    return loadmat(subject_dir / f"{sid}_task-MAVIS_eeg.set", squeeze_me=True, struct_as_record=False)


def load_subject_events(subject_dir: Path) -> pd.DataFrame:
    sid = subject_dir.name
    df = pd.read_csv(subject_dir / f"{sid}_task-MAVIS_events.tsv", sep="\t")
    return df[["sample", "value"]].drop_duplicates().sort_values("sample").reset_index(drop=True)


def chan_labels(chanlocs: np.ndarray) -> list[str]:
    return [str(ch.labels) for ch in np.atleast_1d(chanlocs)]


def find_roi_indices(chanlocs: np.ndarray, roi_labels: list[str]) -> np.ndarray:
    labels = [label.lower() for label in chan_labels(chanlocs)]
    roi_set = {label.lower() for label in roi_labels}
    idx = [i for i, label in enumerate(labels) if label in roi_set]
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
    win_power = np.sum(win**2)
    nfft = 1 << int(math.ceil(math.log2(max(1, nperseg))))
    accum = np.zeros(nfft // 2 + 1, dtype=float)
    for start in starts:
        seg = x[start : start + nperseg] * win
        spectrum = np.fft.rfft(seg, n=nfft)
        power = (np.abs(spectrum) ** 2) / (fs * win_power)
        if nfft > 2:
            power[1:-1] *= 2
        accum += power
    return accum / len(starts), np.fft.rfftfreq(nfft, d=1.0 / fs)


def estimate_aperiodic_features(x: np.ndarray, fs: float) -> tuple[float, float, float]:
    x = np.asarray(x, dtype=float).reshape(-1)
    if x.size < 128:
        return np.nan, np.nan, np.nan
    t = np.arange(x.size, dtype=float)
    coeffs = np.polyfit(t, x, 1)
    detrended = x - np.polyval(coeffs, t)
    mirrored = np.concatenate([detrended[::-1], detrended, detrended[::-1]])
    nperseg = min(1024, max(256, mirrored.size // 3))
    noverlap = nperseg // 2
    pxx, freqs = simple_welch(mirrored, fs, nperseg, noverlap)

    fit_mask = (freqs >= 3) & (freqs <= 55)
    alpha_mask = (freqs >= 8) & (freqs <= 12)
    if fit_mask.sum() < 10 or not np.any(alpha_mask):
        return np.nan, np.nan, np.nan

    log_freq = np.log10(freqs[fit_mask])
    log_power = np.log10(np.maximum(pxx[fit_mask], np.finfo(float).tiny))
    coef0 = np.polyfit(log_freq, log_power, 1)
    resid0 = log_power - np.polyval(coef0, log_freq)
    keep_mask = resid0 <= np.quantile(resid0, 0.8)
    if keep_mask.sum() < 5:
        keep_mask = np.ones_like(resid0, dtype=bool)
    coef = np.polyfit(log_freq[keep_mask], log_power[keep_mask], 1)
    fit_line = np.polyval(coef, log_freq)
    ss_res = np.sum((log_power - fit_line) ** 2)
    ss_tot = np.sum((log_power - log_power.mean()) ** 2)
    fit_r2 = 1.0 - (ss_res / max(ss_tot, np.finfo(float).tiny))

    alpha_log_power = np.log10(np.maximum(pxx[alpha_mask], np.finfo(float).tiny))
    alpha_fit = np.polyval(coef, np.log10(freqs[alpha_mask]))
    alpha_resid = alpha_log_power - alpha_fit
    alpha_proxy = float(np.max(alpha_resid))
    if not np.isfinite(alpha_proxy):
        alpha_proxy = float(alpha_log_power.mean())
    return float(coef[0]), alpha_proxy, float(fit_r2)


def residualize_phase2(
    y: np.ndarray,
    alpha: np.ndarray,
    trial_num: np.ndarray,
    auditory_stim: np.ndarray,
    visual_stim: np.ndarray,
    stim_available: np.ndarray,
) -> np.ndarray:
    y = np.asarray(y, dtype=float)
    alpha = np.asarray(alpha, dtype=float)
    trial_z = basic_zscore(np.asarray(trial_num, dtype=float))
    if np.any(stim_available):
        aud = np.asarray(auditory_stim, dtype=float).copy()
        vis = np.asarray(visual_stim, dtype=float).copy()
        valid = np.isfinite(aud) & np.isfinite(vis)
        if valid.any():
            aud[~valid] = np.nanmean(aud[valid])
            vis[~valid] = np.nanmean(vis[valid])
            X = np.column_stack([np.ones(len(y)), aud, vis, alpha, trial_z])
        else:
            X = np.column_stack([np.ones(len(y)), alpha, trial_z])
    else:
        X = np.column_stack([np.ones(len(y)), alpha, trial_z])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


def build_trial_table(events: pd.DataFrame, srate: float, pnts: int) -> pd.DataFrame:
    auditory_noise = events.loc[events["value"] == "Auditory noise onset", "sample"].to_numpy(dtype=int)
    blocks = events.loc[
        events["value"].isin(["Auditory attention block", "Visual attention block", "Viusal attention block"]),
        ["sample", "value"],
    ].reset_index(drop=True)

    rows: list[dict] = []
    for i, onset_sample in enumerate(auditory_noise, start=1):
        onset = int(onset_sample) + 1
        next_noise = int(auditory_noise[i]) + 1 if i < len(auditory_noise) else pnts + 1
        prior_blocks = blocks.loc[blocks["sample"] <= onset_sample]
        attention = classify_attention(prior_blocks.iloc[-1]["value"]) if not prior_blocks.empty else "Unknown"
        in_trial = events[(events["sample"] > onset_sample) & (events["sample"] < next_noise)]
        target_candidates = in_trial.loc[
            in_trial["value"].isin(["Auditory target onset", "Visual target onset"]), "sample"
        ].to_numpy(dtype=int)
        has_target = target_candidates.size > 0
        target = int(target_candidates.min()) + 1 if has_target else np.nan
        analysis_start = onset + round(0.6 * srate)
        analysis_stop = (target - 1) if has_target else min(onset + round(4.0 * srate), next_noise - 1)
        if attention == "Unknown" or analysis_stop <= analysis_start:
            continue
        rows.append(
            {
                "TrialNumber": i,
                "Attention": attention,
                "NoiseSample": onset,
                "NextNoiseSample": next_noise,
                "TargetSample": target,
                "HasTarget": has_target,
                "WindowStartSample": analysis_start,
                "WindowStopSample": analysis_stop,
                "WindowLengthSeconds": (analysis_stop - analysis_start + 1) / srate,
            }
        )
    return pd.DataFrame(rows)


def compute_subject_summary(subject_dir: Path, results_dir: Path) -> tuple[dict, dict]:
    sid = subject_dir.name
    mat = load_subject_mat(subject_dir)
    events = load_subject_events(subject_dir)
    data = np.asarray(mat["data"], dtype=float)
    srate = float(np.asarray(mat["srate"]).squeeze())
    pnts = int(np.asarray(mat["pnts"]).squeeze())
    chanlocs = np.atleast_1d(mat["chanlocs"])
    central_idx = find_roi_indices(chanlocs, CENTRAL_LABELS)
    occipital_idx = find_roi_indices(chanlocs, OCCIPITAL_LABELS)
    trials = build_trial_table(events, srate, pnts)
    if trials.empty:
        raise ValueError(f"No analyzable trials found for {sid}")

    central_exp, occipital_exp, central_alpha, occipital_alpha, central_r2, occipital_r2 = ([] for _ in range(6))
    for row in trials.itertuples(index=False):
        start = int(row.WindowStartSample) - 1
        stop = int(row.WindowStopSample)
        central_ts = data[central_idx, start:stop].mean(axis=0)
        occipital_ts = data[occipital_idx, start:stop].mean(axis=0)
        c_exp, c_alpha, c_r2 = estimate_aperiodic_features(central_ts, srate)
        o_exp, o_alpha, o_r2 = estimate_aperiodic_features(occipital_ts, srate)
        central_exp.append(c_exp)
        occipital_exp.append(o_exp)
        central_alpha.append(c_alpha)
        occipital_alpha.append(o_alpha)
        central_r2.append(c_r2)
        occipital_r2.append(o_r2)

    trial_table = trials.copy()
    trial_table["CentralExponent"] = central_exp
    trial_table["OccipitalExponent"] = occipital_exp
    trial_table["CentralAlpha"] = central_alpha
    trial_table["OccipitalAlpha"] = occipital_alpha
    trial_table["CentralFitR2"] = central_r2
    trial_table["OccipitalFitR2"] = occipital_r2
    trial_table["AuditoryStimulusExponent"] = np.nan
    trial_table["VisualStimulusExponent"] = np.nan
    trial_table["StimulusCovariatesAvailable"] = False
    trial_table = trial_table.dropna(subset=["CentralExponent", "OccipitalExponent"]).reset_index(drop=True)
    if len(trial_table) < 4:
        raise ValueError(f"Too few valid trials after spectral estimation for {sid}")

    trial_table["CentralResidual"] = residualize_phase2(
        trial_table["CentralExponent"].to_numpy(),
        trial_table["CentralAlpha"].to_numpy(),
        trial_table["TrialNumber"].to_numpy(),
        trial_table["AuditoryStimulusExponent"].to_numpy(),
        trial_table["VisualStimulusExponent"].to_numpy(),
        trial_table["StimulusCovariatesAvailable"].to_numpy(),
    )
    trial_table["OccipitalResidual"] = residualize_phase2(
        trial_table["OccipitalExponent"].to_numpy(),
        trial_table["OccipitalAlpha"].to_numpy(),
        trial_table["TrialNumber"].to_numpy(),
        trial_table["AuditoryStimulusExponent"].to_numpy(),
        trial_table["VisualStimulusExponent"].to_numpy(),
        trial_table["StimulusCovariatesAvailable"].to_numpy(),
    )

    aud = trial_table["Attention"] == "Auditory"
    vis = trial_table["Attention"] == "Visual"
    if not aud.any() or not vis.any():
        raise ValueError(f"{sid} lacks both attention conditions")

    summary = pd.DataFrame(
        {
            "ROI": ["Central", "Central", "Occipital", "Occipital"],
            "Attention": ["Auditory", "Visual", "Auditory", "Visual"],
            "MeanResidualExponent": [
                trial_table.loc[aud, "CentralResidual"].mean(),
                trial_table.loc[vis, "CentralResidual"].mean(),
                trial_table.loc[aud, "OccipitalResidual"].mean(),
                trial_table.loc[vis, "OccipitalResidual"].mean(),
            ],
            "TrialCount": [int(aud.sum()), int(vis.sum()), int(aud.sum()), int(vis.sum())],
        }
    )

    qc = {
        "Subject": sid,
        "TrialsParsed": int(len(trials)),
        "TrialsUsed": int(len(trial_table)),
        "TargetTrials": int(trials["HasTarget"].sum()),
        "NoTargetTrials": int((~trials["HasTarget"]).sum()),
        "MeanWindowLengthSeconds": float(trial_table["WindowLengthSeconds"].mean()),
        "MeanCentralFitR2": float(trial_table["CentralFitR2"].mean()),
        "MeanOccipitalFitR2": float(trial_table["OccipitalFitR2"].mean()),
        "StimulusCovariatesAvailable": bool(trial_table["StimulusCovariatesAvailable"].any()),
    }

    summary.to_csv(results_dir / f"{sid}_phase2_attention_roi_summary.csv", index=False)
    trial_table.to_csv(results_dir / f"{sid}_phase2_attention_roi_trial_table.csv", index=False)
    pd.DataFrame([qc]).to_csv(results_dir / f"{sid}_phase2_attention_roi_qc.csv", index=False)
    make_single_plot(trial_table, sid, results_dir / f"{sid}_phase2_attention_roi_plot.png")

    row = {
        "Subject": sid,
        "CentralAuditory": float(trial_table.loc[aud, "CentralResidual"].mean()),
        "CentralVisual": float(trial_table.loc[vis, "CentralResidual"].mean()),
        "OccipitalAuditory": float(trial_table.loc[aud, "OccipitalResidual"].mean()),
        "OccipitalVisual": float(trial_table.loc[vis, "OccipitalResidual"].mean()),
    }
    return row, qc


def make_single_plot(trial_table: pd.DataFrame, sid: str, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 7), facecolor="white")
    central_color = (0.76, 0.31, 0.74)
    occipital_color = (0.39, 0.79, 0.77)
    rng = np.random.default_rng(1)

    def jitter(n: int) -> np.ndarray:
        return 0.05 * rng.standard_normal(n)

    aud_c = trial_table.loc[trial_table["Attention"] == "Auditory", "CentralResidual"].to_numpy()
    vis_c = trial_table.loc[trial_table["Attention"] == "Visual", "CentralResidual"].to_numpy()
    aud_o = trial_table.loc[trial_table["Attention"] == "Auditory", "OccipitalResidual"].to_numpy()
    vis_o = trial_table.loc[trial_table["Attention"] == "Visual", "OccipitalResidual"].to_numpy()
    ax.scatter(np.full(len(aud_c), 0.92) + jitter(len(aud_c)), aud_c, s=70, color=central_color, alpha=0.35)
    ax.scatter(np.full(len(vis_c), 1.92) + jitter(len(vis_c)), vis_c, s=70, color=central_color, alpha=0.35)
    ax.scatter(np.full(len(aud_o), 1.08) + jitter(len(aud_o)), aud_o, s=70, color=occipital_color, alpha=0.35)
    ax.scatter(np.full(len(vis_o), 2.08) + jitter(len(vis_o)), vis_o, s=70, color=occipital_color, alpha=0.35)
    ax.plot([0.92, 1.92], [aud_c.mean(), vis_c.mean()], color=central_color, linewidth=3)
    ax.plot([1.08, 2.08], [aud_o.mean(), vis_o.mean()], color=occipital_color, linewidth=3)
    ax.set_xlim(0.5, 2.5)
    ax.set_xticks([1, 2], ["Auditory", "Visual"])
    ax.set_ylabel("Residualized EEG spectral exponent (Phase 2)")
    ax.set_title(f"{sid} paper-faithful Figure 3B reconstruction")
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
    ax.set_ylabel("Residualized EEG spectral exponent (Phase 2)")
    ax.set_title(f"Phase 2 Figure 3B reconstruction (n = {len(results)})")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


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
    f_value = t_value**2
    p_value = float(f_dist.sf(f_value, df1, df2))
    partial_eta_squared = (df1 * f_value) / (df1 * f_value + df2)
    return pd.DataFrame([{
        "Effect": "ROI x Attention",
        "SubjectsUsed": n,
        "DF1": df1,
        "DF2": df2,
        "MeanInteractionContrast": mean_contrast,
        "TValue": t_value,
        "FValue": f_value,
        "PValue": p_value,
        "PartialEtaSquared": partial_eta_squared,
    }])


def main() -> int:
    phase2_root = Path(__file__).resolve().parents[1]
    workspace = phase2_root.parents[1]
    dataset_dir = workspace / "data"
    results_dir = phase2_root / "results" / "python"
    results_dir.mkdir(parents=True, exist_ok=True)

    subject_rows, qc_rows = [], []
    for sid in DEFAULT_SUBJECTS:
        row, qc = compute_subject_summary(dataset_dir / sid, results_dir)
        subject_rows.append(row)
        qc_rows.append(qc)

    results = pd.DataFrame(subject_rows)
    qc_summary = pd.DataFrame(qc_rows)
    results["CentralDelta"] = results["CentralVisual"] - results["CentralAuditory"]
    results["OccipitalDelta"] = results["OccipitalVisual"] - results["OccipitalAuditory"]
    results["InteractionContrast"] = results["OccipitalDelta"] - results["CentralDelta"]

    group_summary = pd.DataFrame([{
        "MeanCentralAuditory": results["CentralAuditory"].mean(),
        "MeanCentralVisual": results["CentralVisual"].mean(),
        "MeanOccipitalAuditory": results["OccipitalAuditory"].mean(),
        "MeanOccipitalVisual": results["OccipitalVisual"].mean(),
        "MeanCentralDelta": results["CentralDelta"].mean(),
        "MeanOccipitalDelta": results["OccipitalDelta"].mean(),
        "MeanInteractionContrast": results["InteractionContrast"].mean(),
        "SubjectsUsed": len(results),
        "StimulusCovariatesAvailable": bool(qc_summary["StimulusCovariatesAvailable"].any()),
    }])
    pilot_anova = compute_pilot_anova(results)

    subject_csv = results_dir / "phase2_attention_roi_subject_results.csv"
    group_csv = results_dir / "phase2_attention_roi_group_summary.csv"
    qc_csv = results_dir / "phase2_attention_roi_qc_summary.csv"
    anova_csv = results_dir / "phase2_attention_roi_pilot_anova.csv"
    plot_png = results_dir / "phase2_attention_roi_group_plot.png"
    summary_json = results_dir / "phase2_attention_roi_python_run_summary.json"

    results.to_csv(subject_csv, index=False)
    group_summary.to_csv(group_csv, index=False)
    qc_summary.to_csv(qc_csv, index=False)
    pilot_anova.to_csv(anova_csv, index=False)
    make_group_plot(results, plot_png)
    payload = {
        "implementation": "pure_python_phase2",
        "dataset_dir": str(dataset_dir),
        "subjects_requested": DEFAULT_SUBJECTS,
        "stimulus_covariates_available": bool(qc_summary["StimulusCovariatesAvailable"].any()),
        "note": "The shared BIDS export does not include trial-level auditory and visual stimulus exponent metadata, so this Phase 2 run falls back to alpha plus trial number while preserving explicit hooks and QC for those covariates.",
        "subject_results_csv": str(subject_csv),
        "group_summary_csv": str(group_csv),
        "qc_summary_csv": str(qc_csv),
        "pilot_anova_csv": str(anova_csv),
        "group_plot_png": str(plot_png),
    }
    summary_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print(f"Phase 2 Python reconstruction completed for: {', '.join(DEFAULT_SUBJECTS)}")
    print(f"Subject results: {subject_csv}")
    print(f"Group summary:   {group_csv}")
    print(f"QC summary:      {qc_csv}")
    print(f"Pilot ANOVA:     {anova_csv}")
    print(f"Group plot:      {plot_png}")
    print(f"JSON summary:    {summary_json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
