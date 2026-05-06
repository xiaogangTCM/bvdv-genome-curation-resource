#!/usr/bin/env python3
import argparse
import csv
import datetime as dt
import hashlib
import textwrap
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image


OKABE_ITO = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "black": "#000000",
    "grey": "#8A8A8A",
    "light_grey": "#E6E6E6",
}


def md5_file(path):
    h = hashlib.md5()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path, rows, fieldnames):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_markdown_table(path, df):
    path = Path(path)
    headers = list(df.columns)
    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
    for _, row in df.iterrows():
        values = [str(row.get(col, "")) for col in headers]
        lines.append("| " + " | ".join(v.replace("|", "\\|") for v in values) + " |")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def set_style():
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 7,
            "axes.labelsize": 7,
            "axes.titlesize": 7,
            "xtick.labelsize": 6,
            "ytick.labelsize": 6,
            "legend.fontsize": 6,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def save_figure(fig, outstem):
    outstem = Path(outstem)
    paths = []
    for ext in ("pdf", "svg", "png"):
        path = outstem.with_suffix(f".{ext}")
        if ext == "png":
            fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
        else:
            fig.savefig(path, bbox_inches="tight", facecolor="white")
        paths.append(path)
    return paths


def wrap_label(label, width=18):
    return "\n".join(textwrap.wrap(str(label), width=width, break_long_words=False))


def plot_summary(metrics, combined_calls, confusion_long, refusal_summary, outdir):
    set_style()
    fig = plt.figure(figsize=(7.2, 5.6), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[0.95, 1.15], hspace=0.55, wspace=0.62)

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # A. Combined consensus outcome.
    combined_all = metrics[(metrics["caller_id"] == "combined_consensus") & (metrics["metric_scope"] == "all")].iloc[0]
    called = int(combined_all["n_concrete_subtype_calls"])
    no_call = int(combined_all["n_no_call_total"])
    ax_a.barh([0], [called], color=OKABE_ITO["blue"], label="Subtype call")
    ax_a.barh([0], [no_call], left=[called], color=OKABE_ITO["light_grey"], edgecolor=OKABE_ITO["grey"], label="No-call")
    ax_a.text(called / 2, 0, f"{called}", ha="center", va="center", color="white", fontweight="bold")
    ax_a.text(called + no_call / 2, 0, f"{no_call}", ha="center", va="center", color="black")
    ax_a.set_xlim(0, called + no_call)
    ax_a.set_yticks([])
    ax_a.set_xlabel("Accessions (n)")
    ax_a.set_title("A  Combined consensus outcome", loc="left", fontweight="bold")
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), ncols=2, frameon=False)

    # B. Caller-level rates.
    all_metrics = metrics[metrics["metric_scope"] == "all"].copy()
    caller_order = ["e2", "ns4b", "combined_consensus"]
    all_metrics["caller_id"] = pd.Categorical(all_metrics["caller_id"], categories=caller_order, ordered=True)
    all_metrics = all_metrics.sort_values("caller_id")
    x = np.arange(len(all_metrics))
    width = 0.22
    rate_specs = [
        ("call_rate", "Call rate", OKABE_ITO["blue"]),
        ("exact_call_yield", "Exact-call yield", OKABE_ITO["green"]),
        ("concrete_mismatch_rate", "Mismatch / total", OKABE_ITO["vermillion"]),
    ]
    for i, (col, label, color) in enumerate(rate_specs):
        vals = all_metrics[col].astype(float).to_numpy()
        ax_b.bar(x + (i - 1) * width, vals, width=width, color=color, label=label)
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(["E2", "NS4B", "Combined"], rotation=0)
    ax_b.set_ylim(0, 1.05)
    ax_b.set_ylabel("Rate")
    ax_b.set_title("B  Frozen-rule benchmark rates", loc="left", fontweight="bold")
    ax_b.legend(frameon=False, loc="upper right")

    # C. Combined confusion/no-call matrix.
    cm = confusion_long[
        (confusion_long["caller_id"] == "combined_consensus")
        & (confusion_long["matrix_scope"] == "all_outcomes_including_no_call")
    ].copy()
    truth_order = ["BVDV-1a", "BVDV-1b", "BVDV-1c", "BVDV-1d", "BVDV-1m", "BVDV-1p", "BVDV-1v"]
    pred_order = ["BVDV-1a", "BVDV-1b", "BVDV-1c", "NO_CALL"]
    matrix = np.zeros((len(truth_order), len(pred_order)), dtype=int)
    for _, row in cm.iterrows():
        if row["truth_label"] in truth_order and row["predicted_label"] in pred_order:
            matrix[truth_order.index(row["truth_label"]), pred_order.index(row["predicted_label"])] = int(row["n"])
    im = ax_c.imshow(matrix, cmap="Blues", vmin=0, vmax=max(1, matrix.max()))
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix[i, j]
            ax_c.text(j, i, str(value), ha="center", va="center", color="white" if value > matrix.max() / 2 else "black")
    ax_c.set_xticks(np.arange(len(pred_order)))
    ax_c.set_xticklabels(pred_order, rotation=45, ha="right")
    ax_c.set_yticks(np.arange(len(truth_order)))
    ax_c.set_yticklabels(truth_order)
    ax_c.set_xlabel("Predicted label")
    ax_c.set_ylabel("Truth subtype")
    ax_c.set_title("C  Combined confusion/no-call matrix", loc="left", fontweight="bold")
    cbar = fig.colorbar(im, ax=ax_c, fraction=0.046, pad=0.02)
    cbar.ax.tick_params(labelsize=6)

    # D. Combined refusal reasons.
    combined_ref = refusal_summary[(refusal_summary["caller_id"] == "combined_consensus") & (refusal_summary["truth_subtype"] == "ALL")]
    reason_counts = combined_ref.groupby("refusal_reason", as_index=False)["n_refusals"].sum()
    reason_counts["n_refusals"] = reason_counts["n_refusals"].astype(int)
    reason_label_map = {
        "both_regions_group_only_or_unassigned": "Both regions\nunresolved",
        "single_region_subtype_only:e2": "E2 only\nsubtype",
        "single_region_subtype_only:ns4b": "NS4B only\nsubtype",
        "ns4b_1d_1p_singleton_guard": "NS4B 1d/1p\nguard",
        "only_raw_subtype_signal_failed_lwr_alwr_threshold_or_other_region_unresolved": "Low support or\nother region unresolved",
        "e2_and_ns4b_assigned_different_subtypes": "E2/NS4B\nconflict",
    }
    reason_counts["display_reason"] = reason_counts["refusal_reason"].map(reason_label_map).fillna(
        reason_counts["refusal_reason"].map(lambda x: wrap_label(x, 18))
    )
    reason_counts = reason_counts.sort_values("n_refusals", ascending=True)
    y = np.arange(len(reason_counts))
    ax_d.barh(y, reason_counts["n_refusals"], color=OKABE_ITO["orange"])
    ax_d.set_yticks(y)
    ax_d.set_yticklabels(reason_counts["display_reason"])
    ax_d.set_xlabel("No-call accessions (n)")
    ax_d.set_title("D  Combined no-call reasons", loc="left", fontweight="bold")
    for yi, value in zip(y, reason_counts["n_refusals"]):
        ax_d.text(value + 0.2, yi, str(value), va="center")
    ax_d.set_xlim(0, max(reason_counts["n_refusals"].max() + 2, 5))

    for ax in (ax_a, ax_b, ax_c, ax_d):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    return save_figure(fig, Path(outdir) / "figure_phase17_benchmark_summary")


def plot_accession_grid(combined_calls, outdir):
    set_style()
    order = combined_calls.sort_values(["truth_subtype", "query_accession"]).reset_index(drop=True)
    cols = ["e2_observed_subtype", "ns4b_observed_subtype", "combined_observed_subtype"]
    col_labels = ["E2 raw", "NS4B raw", "Combined"]
    status_colors = {
        "match": OKABE_ITO["green"],
        "no_call": OKABE_ITO["light_grey"],
        "mismatch_or_guarded": OKABE_ITO["vermillion"],
        "other_subtype": OKABE_ITO["orange"],
    }
    data = np.zeros((len(order), len(cols)))
    labels = []
    for _, row in order.iterrows():
        row_labels = []
        for col in cols:
            val = row[col] if col != "combined_observed_subtype" else (row[col] if row[col] else "NO_CALL")
            if pd.isna(val) or val == "":
                val = "NO_CALL"
            val = str(val)
            row_labels.append(val if val else "NO_CALL")
        labels.append(row_labels)

    fig_height = max(5.5, len(order) * 0.16)
    fig, ax = plt.subplots(figsize=(5.0, fig_height), dpi=300)
    ax.set_xlim(-0.5, len(cols) - 0.5)
    ax.set_ylim(len(order) - 0.5, -0.5)
    ax.set_xticks(np.arange(len(cols)))
    ax.set_xticklabels(col_labels)
    ax.set_yticks(np.arange(len(order)))
    ax.set_yticklabels([f"{r.query_accession} ({r.truth_subtype})" for r in order.itertuples()], fontsize=5)
    ax.set_title("Supplementary accession-level call grid", loc="left", fontweight="bold")

    for i, row in order.iterrows():
        truth = row["truth_subtype"]
        for j, col in enumerate(cols):
            value = labels[i][j]
            if value in {"group_only", "unassigned", "NO_CALL", ""}:
                color = status_colors["no_call"]
                text_color = "black"
            elif value == truth:
                color = status_colors["match"]
                text_color = "white"
            elif row["combined_reason"] == "ns4b_1d_1p_singleton_guard" or value in {"BVDV-1d", "BVDV-1p"} and truth in {"BVDV-1d", "BVDV-1p"}:
                color = status_colors["mismatch_or_guarded"]
                text_color = "white"
            else:
                color = status_colors["other_subtype"]
                text_color = "black"
            rect = plt.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=color, edgecolor="white", linewidth=0.5)
            ax.add_patch(rect)
            ax.text(j, i, value.replace("BVDV-", ""), ha="center", va="center", fontsize=4.5, color=text_color)
    ax.tick_params(axis="x", bottom=False, top=True, labelbottom=False, labeltop=True)
    ax.tick_params(axis="y", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return save_figure(fig, Path(outdir) / "figure_phase17_accession_call_grid")


def make_tables(phase16_dir, outdir):
    metrics = pd.read_csv(phase16_dir / "v1_8_phase16_benchmark_metrics_summary.tsv", sep="\t")
    combined = pd.read_csv(phase16_dir / "v1_8_phase16_benchmark_combined_two_region_calls.tsv", sep="\t")
    refusal = pd.read_csv(phase16_dir / "v1_8_phase16_benchmark_refusal_no_call_summary.tsv", sep="\t")
    cross = pd.read_csv(phase16_dir / "v1_8_phase16_cross_call_review.tsv", sep="\t")
    per_region = pd.read_csv(phase16_dir / "v1_8_phase16_benchmark_per_region_summary.tsv", sep="\t")

    table1 = metrics[metrics["metric_scope"] == "all"].copy()
    table1 = table1[
        [
            "caller_id",
            "n_eligible_jobs",
            "n_concrete_subtype_calls",
            "n_exact_subtype_matches",
            "n_concrete_subtype_mismatches",
            "n_no_call_total",
            "call_rate",
            "no_call_rate",
            "exact_call_yield",
            "concrete_mismatch_rate",
            "conditional_concordance_among_calls",
        ]
    ]
    table2 = combined[
        [
            "query_accession",
            "truth_subtype",
            "e2_observed_subtype",
            "e2_observed_lwr",
            "ns4b_observed_subtype",
            "ns4b_observed_lwr",
            "combined_call_status",
            "combined_observed_subtype",
            "combined_reason",
            "combined_matches_truth",
        ]
    ].copy()
    table3 = refusal[refusal["truth_subtype"] == "ALL"].copy()
    table3 = table3[["caller_id", "region_id", "refusal_reason", "n_refusals", "n_eligible_jobs", "refusal_rate"]]
    table4 = cross.copy()

    tables = {
        "manuscript_table_1_caller_metrics": table1,
        "manuscript_table_2_combined_consensus_calls": table2,
        "manuscript_table_3_refusal_summary_all": table3,
        "manuscript_table_4_cross_call_review": table4,
        "supplementary_table_phase16_per_region_by_subtype": per_region,
    }
    written = []
    for name, df in tables.items():
        tsv = Path(outdir) / f"{name}.tsv"
        md = Path(outdir) / f"{name}.md"
        df.to_csv(tsv, sep="\t", index=False)
        write_markdown_table(md, df.fillna(""))
        written.extend([tsv, md])
    return tables, written


def image_info(path):
    p = Path(path)
    if p.suffix.lower() != ".png":
        return "", "", ""
    img = Image.open(p)
    dpi = img.info.get("dpi", ("", ""))
    return f"{img.width}x{img.height}", f"{dpi[0]:.1f}x{dpi[1]:.1f}" if dpi[0] else "", img.mode


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--resource-dir", required=True)
    parser.add_argument("--date", default=dt.date.today().isoformat())
    args = parser.parse_args()

    resource_dir = Path(args.resource_dir)
    phase16_dir = resource_dir / "phase16_caller_refusal_benchmark_2026-05-05"
    outdir = resource_dir / f"phase17_manuscript_figures_tables_{args.date}"
    outdir.mkdir(parents=True, exist_ok=True)

    metrics = pd.read_csv(phase16_dir / "v1_8_phase16_benchmark_metrics_summary.tsv", sep="\t")
    combined = pd.read_csv(phase16_dir / "v1_8_phase16_benchmark_combined_two_region_calls.tsv", sep="\t")
    confusion = pd.read_csv(phase16_dir / "v1_8_phase16_benchmark_confusion_matrix_long.tsv", sep="\t")
    refusal = pd.read_csv(phase16_dir / "v1_8_phase16_benchmark_refusal_no_call_summary.tsv", sep="\t")
    validation = pd.read_csv(phase16_dir / "v1_8_phase16_validation.tsv", sep="\t")

    tables, table_paths = make_tables(phase16_dir, outdir)
    fig_paths = []
    fig_paths.extend(plot_summary(metrics, combined, confusion, refusal, outdir))
    fig_paths.extend(plot_accession_grid(combined, outdir))
    plt.close("all")

    captions = [
        "# Phase 17 Figure Captions",
        "",
        "Figure 1. BVDV-1 E2/NS4B consensus caller benchmark under the frozen Phase 16 rule. (A) Combined two-region caller outcomes for 31 eligible BVDV-1 truth-seed accessions. (B) Caller-level call rate, exact-call yield, and concrete mismatch rate. (C) Long-format confusion/no-call matrix for the combined consensus caller. (D) No-call/refusal reasons for the combined caller. Metrics are restricted to the BVDV-1 E2/NS4B leave-one-out panel and are not production classifier performance claims.",
        "",
        "Supplementary Figure 1. Accession-level raw E2, raw NS4B, and combined consensus call grid. Green cells indicate subtype labels matching the Phase 11 truth seed; grey cells indicate group-only, unassigned, or no-call outcomes; red/orange cells flag raw subtype disagreement or guarded BVDV-1d/BVDV-1p behavior.",
    ]
    (outdir / "phase17_figure_captions.md").write_text("\n".join(captions) + "\n", encoding="utf-8")

    readme = [
        "# BVDV v1.8 Phase 17 Manuscript Figures And Tables",
        "",
        "Phase 17 renders manuscript-ready tables and figures from the frozen Phase 16 caller/refusal benchmark.",
        "",
        "Claim boundary: figures and tables summarize the BVDV-1 initial E2/NS4B LOO panel under `phase16_caller_refusal_v1` only. They do not claim production classifier performance, BVDV-2/HoBi-like performance, ROC/AUC, calibration, or broad sparse-subtype recall/F1.",
        "",
        "Core figures:",
        "- `figure_phase17_benchmark_summary.pdf/svg/png`",
        "- `figure_phase17_accession_call_grid.pdf/svg/png`",
        "",
        "Core tables:",
        "- `manuscript_table_1_caller_metrics.tsv`",
        "- `manuscript_table_2_combined_consensus_calls.tsv`",
        "- `manuscript_table_3_refusal_summary_all.tsv`",
        "- `manuscript_table_4_cross_call_review.tsv`",
        "- `supplementary_table_phase16_per_region_by_subtype.tsv`",
    ]
    (outdir / "README_phase17_manuscript_figures_tables.md").write_text("\n".join(readme) + "\n", encoding="utf-8")

    snapshot = [
        f"generated: {dt.datetime.now().isoformat(timespec='seconds')}",
        "release: v1.8.0",
        "phase: 17_manuscript_figures_tables",
        f"resource_dir: {resource_dir}",
        f"phase16_dir: {phase16_dir}",
        f"phase16_metrics_md5: {md5_file(phase16_dir / 'v1_8_phase16_benchmark_metrics_summary.tsv')}",
        f"phase16_combined_calls_md5: {md5_file(phase16_dir / 'v1_8_phase16_benchmark_combined_two_region_calls.tsv')}",
        "figure_style: Science-compatible double-column matplotlib, RGB, vector PDF/SVG plus 300 dpi PNG",
    ]
    (outdir / "v1_8_phase17_input_snapshot.yml").write_text("\n".join(snapshot) + "\n", encoding="utf-8")

    validation_rows = []
    phase16_passed = validation["passed"].astype(str).str.lower() == "true"
    validation_rows.append(
        {
            "check": "phase16_validation_failed_checks",
            "observed": str((~phase16_passed).sum()),
            "expected": "0",
            "passed": str(phase16_passed.all()).lower(),
            "note": "",
        }
    )
    validation_rows.append(
        {
            "check": "core_manuscript_tables",
            "observed": str(sum(1 for p in table_paths if p.exists())),
            "expected": str(len(table_paths)),
            "passed": str(all(p.exists() and p.stat().st_size > 0 for p in table_paths)).lower(),
            "note": "TSV and Markdown versions.",
        }
    )
    validation_rows.append(
        {
            "check": "core_figures",
            "observed": str(sum(1 for p in fig_paths if p.exists())),
            "expected": str(len(fig_paths)),
            "passed": str(all(p.exists() and p.stat().st_size > 0 for p in fig_paths)).lower(),
            "note": "PDF/SVG/PNG for two figures.",
        }
    )
    combined_all = metrics[(metrics["caller_id"] == "combined_consensus") & (metrics["metric_scope"] == "all")].iloc[0]
    validation_rows.append(
        {
            "check": "combined_consensus_expected_counts",
            "observed": f"calls={combined_all['n_concrete_subtype_calls']};exact={combined_all['n_exact_subtype_matches']};no_call={combined_all['n_no_call_total']}",
            "expected": "calls=8;exact=8;no_call=23",
            "passed": str(
                int(combined_all["n_concrete_subtype_calls"]) == 8
                and int(combined_all["n_exact_subtype_matches"]) == 8
                and int(combined_all["n_no_call_total"]) == 23
            ).lower(),
            "note": "",
        }
    )
    for p in fig_paths:
        dims, dpi, mode = image_info(p)
        validation_rows.append(
            {
                "check": f"figure_file:{p.name}",
                "observed": f"exists={p.exists()};bytes={p.stat().st_size if p.exists() else 0};dims={dims};dpi={dpi};mode={mode}",
                "expected": "exists=true;nonzero",
                "passed": str(p.exists() and p.stat().st_size > 0).lower(),
                "note": "PNG dimensions/DPI reported where applicable.",
            }
        )
    write_tsv(outdir / "v1_8_phase17_validation.tsv", validation_rows, ["check", "observed", "expected", "passed", "note"])

    print(f"Phase 17 output: {outdir}")
    failed = [r for r in validation_rows if r["passed"] != "true"]
    print(f"validation_failed={len(failed)}")
    for row in failed:
        print(f"FAILED {row['check']}: {row['observed']} expected {row['expected']} ({row['note']})")


if __name__ == "__main__":
    main()
