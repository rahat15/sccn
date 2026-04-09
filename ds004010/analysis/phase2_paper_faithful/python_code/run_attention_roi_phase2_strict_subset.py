from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import mne
import numpy as np
import pandas as pd
from mne.preprocessing import ICA, compute_current_source_density
from mne_icalabel import label_components
from scipy.signal import welch
from scipy.stats import f as f_dist
from specparam import SpectralModel


DEFAULT_SUBJECTS = ["sub-1", "sub-3", "sub-5"]
CENTRAL_LABELS = ["FC1", "FC2", "Fz", "C1", "C2", "Cz"]
OCCIPITAL_LABELS = ["PO3", "PO4", "POz", "O1", "O2", "Oz"]
FILTER_LO_HZ = 0.05
FILTER_HI_HZ = 100.0
EPOCH_TMIN = -1.0
EPOCH_TMAX = 5.0
BASELINE = (-1.0, 0.0)
ANALYSIS_START_SEC = 0.6
EARLY_TARGET_EXCLUSION_SEC = 0.5
BAD_EPOCH_PTP_UV = 150.0
ICA_LABEL_THRESHOLD = 0.7
KEEP_LABELS = {"brain", "other"}


def root_paths() -> tuple[Path, Path]:
    phase2_root = Path(__file__).resolve().parents[1]
    workspace = phase2_root.parents[1]
    return workspace, phase2_root


def load_events_tsv(subject_dir: Path) -> pd.DataFrame:
    sid = subject_dir.name
    df = pd.read_csv(subject_dir / f"{sid}_task-MAVIS_events.tsv", sep="\t")
    return df[["sample", "value"]].drop_duplicates().sort_values("sample").reset_index(drop=True)


def classify_attention(value: str) -> str:
    text = str(value).lower()
    if "auditory attention block" in text:
        return "Auditory"
    if "visual attention block" in text or "viusal attention block" in text:
        return "Visual"
    return "Unknown"


def build_trial_table(events: pd.DataFrame, srate: float, n_samples: int) -> pd.DataFrame:
    auditory_noise = events.loc[events["value"] == "Auditory noise onset", "sample"].to_numpy(dtype=int)
    blocks = events.loc[
        events["value"].isin(["Auditory attention block", "Visual attention block", "Viusal attention block"]),
        ["sample", "value"],
    ].reset_index(drop=True)

    rows: list[dict] = []
    for i, onset_sample in enumerate(auditory_noise, start=1):
        onset = int(onset_sample)
        next_noise = int(auditory_noise[i]) if i < len(auditory_noise) else n_samples
        prior_blocks = blocks.loc[blocks["sample"] <= onset]
        attention = classify_attention(prior_blocks.iloc[-1]["value"]) if not prior_blocks.empty else "Unknown"
        in_trial = events[(events["sample"] > onset) & (events["sample"] < next_noise)]
        target_candidates = in_trial.loc[
            in_trial["value"].isin(["Auditory target onset", "Visual target onset"]), "sample"
        ].to_numpy(dtype=int)
        has_target = target_candidates.size > 0
        target_sample = int(target_candidates.min()) if has_target else np.nan
        target_latency_sec = (target_sample - onset) / srate if has_target else np.nan
        rows.append(
            {
                "TrialNumber": i,
                "Attention": attention,
                "NoiseSample": onset,
                "TargetSample": target_sample,
                "HasTarget": has_target,
                "TargetLatencySec": target_latency_sec,
            }
        )
    trials = pd.DataFrame(rows)
    return trials.loc[trials["Attention"] != "Unknown"].reset_index(drop=True)


def basic_zscore(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    std = values.std(ddof=1)
    if std == 0 or np.isnan(std):
        return np.zeros_like(values)
    return (values - values.mean()) / std


def residualize(y: np.ndarray, alpha: np.ndarray, trial_num: np.ndarray) -> np.ndarray:
    X = np.column_stack([np.ones(len(y)), alpha.astype(float), basic_zscore(trial_num.astype(float))])
    beta, *_ = np.linalg.lstsq(X, y.astype(float), rcond=None)
    return y.astype(float) - X @ beta


def detect_good_channels(raw: mne.io.BaseRaw) -> list[str]:
    montage = mne.channels.make_standard_montage("standard_1020")
    standard = set(montage.ch_names)
    return [ch for ch in raw.ch_names if ch in standard]


def preprocess_subject(subject_dir: Path) -> tuple[mne.io.BaseRaw, pd.DataFrame, dict]:
    sid = subject_dir.name
    raw = mne.io.read_raw_eeglab(subject_dir / f"{sid}_task-MAVIS_eeg.set", preload=True, verbose="ERROR")
    events_tsv = load_events_tsv(subject_dir)
    good_chs = detect_good_channels(raw)
    raw.pick(good_chs)
    raw.set_montage(mne.channels.make_standard_montage("standard_1020"), on_missing="warn")
    raw.filter(FILTER_LO_HZ, FILTER_HI_HZ, method="fir", fir_design="firwin", verbose="ERROR")
    raw.set_eeg_reference("average", projection=False, verbose="ERROR")

    # ICLabel expects features from data filtered between 1 and 100 Hz.
    raw_ica = raw.copy().filter(1.0, FILTER_HI_HZ, method="fir", fir_design="firwin", verbose="ERROR")

    ica = ICA(
        n_components=min(len(raw.ch_names) - 1, 20),
        method="infomax",
        fit_params=dict(extended=True),
        random_state=97,
        max_iter="auto",
    )
    ica.fit(raw_ica, verbose="ERROR")
    labels = label_components(raw_ica, ica, method="iclabel")
    y_pred = np.asarray(labels["y_pred_proba"], dtype=float)
    label_names = [str(lbl).lower() for lbl in labels["labels"]]
    exclude = []
    excluded_labels: list[str] = []
    for comp_idx, (best_label, best_prob) in enumerate(zip(label_names, y_pred)):
        if best_label not in KEEP_LABELS and float(best_prob) >= ICA_LABEL_THRESHOLD:
            exclude.append(comp_idx)
            excluded_labels.append(best_label)
    ica.exclude = exclude
    cleaned = raw.copy()
    ica.apply(cleaned, verbose="ERROR")

    qc = {
        "ICAComponentsComputed": int(y_pred.shape[0]),
        "ICAComponentsRemoved": int(len(exclude)),
        "ICARemovedLabels": ",".join(excluded_labels),
    }
    return cleaned, events_tsv, qc


def make_epochs(cleaned: mne.io.BaseRaw, trials: pd.DataFrame) -> tuple[mne.Epochs, np.ndarray]:
    event_array = np.column_stack(
        [
            trials["NoiseSample"].to_numpy(dtype=int),
            np.zeros(len(trials), dtype=int),
            np.ones(len(trials), dtype=int),
        ]
    )
    epochs = mne.Epochs(
        cleaned,
        event_array,
        event_id={"noise_onset": 1},
        tmin=EPOCH_TMIN,
        tmax=EPOCH_TMAX,
        baseline=BASELINE,
        preload=True,
        reject=None,
        flat=None,
        detrend=None,
        verbose="ERROR",
    )
    data_uv = epochs.get_data(copy=False) * 1e6
    peak_to_peak = np.ptp(data_uv, axis=2).max(axis=1)
    target_keep = ~(
        trials["HasTarget"].to_numpy(dtype=bool)
        & (trials["TargetLatencySec"].to_numpy(dtype=float) < EARLY_TARGET_EXCLUSION_SEC)
    )
    amp_keep = peak_to_peak <= BAD_EPOCH_PTP_UV
    keep_mask = target_keep & amp_keep
    return epochs[keep_mask], keep_mask


def trial_channel_features(epochs_csd: mne.Epochs, kept_trials: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    picks = np.arange(len(epochs_csd.ch_names))
    sfreq = float(epochs_csd.info["sfreq"])
    times = epochs_csd.times
    data = epochs_csd.get_data(copy=True)
    roi_trial_rows = []
    channel_rows = []

    for trial_idx, trial in enumerate(kept_trials.itertuples(index=False)):
        target_latency = float(trial.TargetLatencySec) if trial.HasTarget else min(4.0, float(epochs_csd.tmax))
        analysis_stop = min(target_latency, float(epochs_csd.tmax))
        sample_mask = (times >= ANALYSIS_START_SEC) & (times < analysis_stop)
        if sample_mask.sum() < int(0.2 * sfreq):
            continue
        trial_data = data[trial_idx, picks][:, sample_mask]
        for ch_idx, ch_name in enumerate(np.array(epochs_csd.ch_names)[picks]):
            signal = trial_data[ch_idx]
            mirrored = np.concatenate([signal[::-1], signal, signal[::-1]])
            freqs, psd = welch(
                mirrored,
                fs=sfreq,
                window="hann",
                nperseg=min(1024, mirrored.size),
                noverlap=min(512, max(0, min(1024, mirrored.size) // 2)),
                detrend=False,
                scaling="density",
            )
            fit_mask = (freqs >= 3.0) & (freqs <= 55.0)
            if fit_mask.sum() < 10:
                continue
            fm = SpectralModel(
                peak_width_limits=(0.5, 12.0),
                max_n_peaks=np.inf,
                min_peak_height=0.0,
                peak_threshold=2.0,
                aperiodic_mode="fixed",
                verbose=False,
            )
            fm.fit(freqs[fit_mask], psd[fit_mask], [3.0, 55.0])
            aperiodic_params = fm.results.params.aperiodic.asdict()["aperiodic_fit"]
            exponent = float(aperiodic_params[1])
            fit_r2 = float(fm.results.get_metrics("gof"))
            alpha_power = np.nan
            peak_params = fm.results.params.periodic.asdict()["peak_converted"]
            if peak_params is not None and np.size(peak_params) > 0:
                peak_params = np.atleast_2d(peak_params)
                alpha_peaks = peak_params[(peak_params[:, 0] >= 8.0) & (peak_params[:, 0] <= 12.0)]
                if len(alpha_peaks):
                    alpha_power = float(np.max(alpha_peaks[:, 1]))
            if np.isnan(alpha_power):
                alpha_mask = (freqs >= 8.0) & (freqs <= 12.0)
                alpha_power = float(np.mean(np.log10(np.maximum(psd[alpha_mask], np.finfo(float).tiny))))

            channel_rows.append(
                {
                    "TrialNumber": int(trial.TrialNumber),
                    "Attention": trial.Attention,
                    "Channel": ch_name,
                    "Exponent": exponent,
                    "AlphaPower": alpha_power,
                    "FitR2": fit_r2,
                }
            )

    channel_df = pd.DataFrame(channel_rows)
    if channel_df.empty:
        raise RuntimeError("No channel-wise features were extracted.")

    channel_df["Residual"] = np.nan
    for ch_name, grp in channel_df.groupby("Channel"):
        resid = residualize(grp["Exponent"].to_numpy(), grp["AlphaPower"].to_numpy(), grp["TrialNumber"].to_numpy())
        channel_df.loc[grp.index, "Residual"] = resid

    for trial_number, grp in channel_df.groupby("TrialNumber"):
        roi_trial_rows.append(
            {
                "TrialNumber": int(trial_number),
                "Attention": grp["Attention"].iloc[0],
                "CentralResidual": float(grp.loc[grp["Channel"].isin(CENTRAL_LABELS), "Residual"].mean()),
                "OccipitalResidual": float(grp.loc[grp["Channel"].isin(OCCIPITAL_LABELS), "Residual"].mean()),
            }
        )

    roi_df = pd.DataFrame(roi_trial_rows).dropna().sort_values("TrialNumber").reset_index(drop=True)
    return roi_df, channel_df


def make_single_plot(roi_df: pd.DataFrame, sid: str, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 7), facecolor="white")
    central_color = (0.76, 0.31, 0.74)
    occipital_color = (0.39, 0.79, 0.77)
    rng = np.random.default_rng(1)

    def jitter(n: int) -> np.ndarray:
        return 0.05 * rng.standard_normal(n)

    aud_c = roi_df.loc[roi_df["Attention"] == "Auditory", "CentralResidual"].to_numpy()
    vis_c = roi_df.loc[roi_df["Attention"] == "Visual", "CentralResidual"].to_numpy()
    aud_o = roi_df.loc[roi_df["Attention"] == "Auditory", "OccipitalResidual"].to_numpy()
    vis_o = roi_df.loc[roi_df["Attention"] == "Visual", "OccipitalResidual"].to_numpy()

    ax.scatter(np.full(len(aud_c), 0.92) + jitter(len(aud_c)), aud_c, s=70, color=central_color, alpha=0.35)
    ax.scatter(np.full(len(vis_c), 1.92) + jitter(len(vis_c)), vis_c, s=70, color=central_color, alpha=0.35)
    ax.scatter(np.full(len(aud_o), 1.08) + jitter(len(aud_o)), aud_o, s=70, color=occipital_color, alpha=0.35)
    ax.scatter(np.full(len(vis_o), 2.08) + jitter(len(vis_o)), vis_o, s=70, color=occipital_color, alpha=0.35)
    ax.plot([0.92, 1.92], [aud_c.mean(), vis_c.mean()], color=central_color, linewidth=3)
    ax.plot([1.08, 2.08], [aud_o.mean(), vis_o.mean()], color=occipital_color, linewidth=3)
    ax.set_xlim(0.5, 2.5)
    ax.set_xticks([1, 2], ["Auditory", "Visual"])
    ax.set_ylabel("Residualized EEG spectral exponent")
    ax.set_title(f"{sid} strict Phase 2 reconstruction")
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
    ax.set_ylabel("Residualized EEG spectral exponent")
    ax.set_title(f"Strict Phase 2 Figure 3B reconstruction (n = {len(results)})")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def compute_subject_summary(subject_dir: Path, results_dir: Path) -> tuple[dict | None, dict]:
    cleaned, events_tsv, ica_qc = preprocess_subject(subject_dir)
    trials = build_trial_table(events_tsv, cleaned.info["sfreq"], cleaned.n_times)
    epochs, keep_mask = make_epochs(cleaned, trials)
    kept_trials = trials.loc[keep_mask].reset_index(drop=True)
    sid = subject_dir.name
    if len(kept_trials) == 0:
        qc = {
            "Subject": sid,
            "ChannelsUsedForICAAndCSD": int(len(cleaned.ch_names)),
            "TrialsParsed": int(len(trials)),
            "TrialsRejectedEarlyTarget": int(np.sum(trials["HasTarget"] & (trials["TargetLatencySec"] < EARLY_TARGET_EXCLUSION_SEC))),
            "TrialsRejectedBadEpoch": int(np.sum(~keep_mask) - np.sum(trials["HasTarget"] & (trials["TargetLatencySec"] < EARLY_TARGET_EXCLUSION_SEC))),
            "TrialsUsed": 0,
            "AuditoryTrialsUsed": 0,
            "VisualTrialsUsed": 0,
            "MeanFitR2": np.nan,
            "SubjectIncluded": False,
            "ExclusionReason": "No epochs survived automated early-target and bad-epoch rejection.",
            **ica_qc,
        }
        pd.DataFrame([qc]).to_csv(results_dir / f"{sid}_phase2_strict_attention_roi_qc.csv", index=False)
        return None, qc
    epochs_csd = compute_current_source_density(epochs.copy())
    roi_df, channel_df = trial_channel_features(epochs_csd, kept_trials)

    aud = roi_df["Attention"] == "Auditory"
    vis = roi_df["Attention"] == "Visual"
    summary = pd.DataFrame(
        {
            "ROI": ["Central", "Central", "Occipital", "Occipital"],
            "Attention": ["Auditory", "Visual", "Auditory", "Visual"],
            "MeanResidualExponent": [
                roi_df.loc[aud, "CentralResidual"].mean(),
                roi_df.loc[vis, "CentralResidual"].mean(),
                roi_df.loc[aud, "OccipitalResidual"].mean(),
                roi_df.loc[vis, "OccipitalResidual"].mean(),
            ],
            "TrialCount": [int(aud.sum()), int(vis.sum()), int(aud.sum()), int(vis.sum())],
        }
    )

    qc = {
        "Subject": sid,
        "ChannelsUsedForICAAndCSD": int(len(cleaned.ch_names)),
        "TrialsParsed": int(len(trials)),
        "TrialsRejectedEarlyTarget": int(np.sum(trials["HasTarget"] & (trials["TargetLatencySec"] < EARLY_TARGET_EXCLUSION_SEC))),
        "TrialsRejectedBadEpoch": int(np.sum(~keep_mask) - np.sum(trials["HasTarget"] & (trials["TargetLatencySec"] < EARLY_TARGET_EXCLUSION_SEC))),
        "TrialsUsed": int(len(roi_df)),
        "AuditoryTrialsUsed": int(aud.sum()),
        "VisualTrialsUsed": int(vis.sum()),
        "MeanFitR2": float(channel_df["FitR2"].mean()),
        "SubjectIncluded": True,
        "ExclusionReason": "",
        **ica_qc,
    }

    subject_row = {
        "Subject": sid,
        "CentralAuditory": float(roi_df.loc[aud, "CentralResidual"].mean()),
        "CentralVisual": float(roi_df.loc[vis, "CentralResidual"].mean()),
        "OccipitalAuditory": float(roi_df.loc[aud, "OccipitalResidual"].mean()),
        "OccipitalVisual": float(roi_df.loc[vis, "OccipitalResidual"].mean()),
    }

    summary.to_csv(results_dir / f"{sid}_phase2_strict_attention_roi_summary.csv", index=False)
    roi_df.to_csv(results_dir / f"{sid}_phase2_strict_attention_roi_trial_table.csv", index=False)
    channel_df.to_csv(results_dir / f"{sid}_phase2_strict_attention_roi_channel_table.csv", index=False)
    pd.DataFrame([qc]).to_csv(results_dir / f"{sid}_phase2_strict_attention_roi_qc.csv", index=False)
    make_single_plot(roi_df, sid, results_dir / f"{sid}_phase2_strict_attention_roi_plot.png")
    return subject_row, qc


def compute_pilot_anova(results: pd.DataFrame) -> pd.DataFrame:
    contrast = results["InteractionContrast"].to_numpy(dtype=float)
    n = len(contrast)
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
    workspace, phase2_root = root_paths()
    dataset_dir = workspace / "data"
    results_dir = phase2_root / "results" / "python_strict"
    results_dir.mkdir(parents=True, exist_ok=True)

    subject_rows, qc_rows = [], []
    for sid in DEFAULT_SUBJECTS:
        row, qc = compute_subject_summary(dataset_dir / sid, results_dir)
        if row is not None:
            subject_rows.append(row)
        qc_rows.append(qc)

    if not subject_rows:
        raise RuntimeError("No subjects survived the strict Phase 2 inclusion pipeline.")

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
    }])
    pilot_anova = compute_pilot_anova(results)

    results.to_csv(results_dir / "phase2_strict_attention_roi_subject_results.csv", index=False)
    qc_summary.to_csv(results_dir / "phase2_strict_attention_roi_qc_summary.csv", index=False)
    group_summary.to_csv(results_dir / "phase2_strict_attention_roi_group_summary.csv", index=False)
    pilot_anova.to_csv(results_dir / "phase2_strict_attention_roi_pilot_anova.csv", index=False)
    make_group_plot(results, results_dir / "phase2_strict_attention_roi_group_plot.png")

    payload = {
        "implementation": "python_strict_phase2",
        "dataset_dir": str(dataset_dir),
        "subjects_requested": DEFAULT_SUBJECTS,
        "subjects_included": results["Subject"].tolist(),
        "subjects_excluded": qc_summary.loc[~qc_summary["SubjectIncluded"], ["Subject", "ExclusionReason"]].to_dict(orient="records"),
        "notes": [
            "Implements the items that can be supported directly from the current dataset.",
            "Does not include auditory and visual stimulus exponent covariates.",
            "Uses standard_1020 montage reconstruction for the labeled channels present in the export.",
        ],
    }
    (results_dir / "phase2_strict_attention_roi_run_summary.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Strict Phase 2 Python reconstruction completed for: {', '.join(DEFAULT_SUBJECTS)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
