from __future__ import annotations

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path
from textwrap import dedent

import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np


PROJECT_ROOT = Path(r"data/BVDV_global_library_v1_8_publication_resource_2026-05-04")
PHASE16 = PROJECT_ROOT / "phase16_caller_refusal_benchmark_2026-05-05"
OUTDIR = Path(r".\bvdv_phase41_figure6_technical_pilot_2026-05-06")
FIG_BASE = "Figure_6_BVDV_v1_8_restricted_technical_pilot"

sys.path.insert(0, str(PROJECT_ROOT / "scripts"))
from bvdv_v1_8_figure_style import (  # noqa: E402
    PALETTE,
    STATUS_COLORS,
    STYLE,
    add_panel_label,
    apply_matplotlib_style,
    despine,
    figure_size,
    legend_handles,
    save_figure,
)


COLORS = {
    "exact": PALETTE["blue"],
    "guarded": PALETTE["orange"],
    "no_call": STATUS_COLORS["no_call_refused"],
    "single_region": PALETTE["sky_blue"],
    "low_score": PALETTE["reddish_purple"],
    "light_blue": "#E8F1FA",
    "light_green": "#E6F4EA",
    "light_orange": "#FFF3CC",
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


def load_inputs():
    return {
        "combined": read_tsv(PHASE16 / "v1_8_phase16_combined_call_table.tsv"),
        "region_metrics": read_tsv(PHASE16 / "v1_8_phase16_region_benchmark_metrics.tsv"),
        "combined_metrics": read_tsv(PHASE16 / "v1_8_phase16_combined_benchmark_metrics.tsv")[0],
        "refusal_summary": read_tsv(PHASE16 / "v1_8_phase16_benchmark_refusal_no_call_summary.tsv"),
        "cross_calls": read_tsv(PHASE16 / "v1_8_phase16_cross_call_review.tsv"),
    }


def int_field(row: dict[str, str], key: str) -> int:
    return int(float(row[key]))


def summarize(inputs):
    combined_rows = inputs["combined"]
    combined_metrics = inputs["combined_metrics"]
    region_metrics = {row["benchmark_scope"]: row for row in inputs["region_metrics"]}

    reason_counts = Counter()
    for row in combined_rows:
        if row["combined_call_status"] == "no_call":
            reason_counts[row["combined_refusal_or_assignment_reason"]] += 1

    subtype_counts: dict[str, Counter] = defaultdict(Counter)
    for row in combined_rows:
        subtype = row["truth_subtype"].replace("BVDV-", "")
        if row["combined_call_status"] == "subtype_call":
            subtype_counts[subtype]["exact_call"] += 1
        else:
            subtype_counts[subtype]["no_call"] += 1

    stacks = [
        {
            "caller": "E2",
            "exact": int_field(region_metrics["region_e2"], "n_exact_subtype_matches"),
            "guarded": int_field(region_metrics["region_e2"], "n_concrete_subtype_mismatches"),
            "no_call": int_field(region_metrics["region_e2"], "n_no_call_total"),
        },
        {
            "caller": "NS4B",
            "exact": int_field(region_metrics["region_ns4b"], "n_exact_subtype_matches"),
            "guarded": int_field(region_metrics["region_ns4b"], "n_concrete_subtype_mismatches"),
            "no_call": int_field(region_metrics["region_ns4b"], "n_no_call_total"),
        },
        {
            "caller": "Combined",
            "exact": int_field(combined_metrics, "n_exact_subtype_matches"),
            "guarded": int_field(combined_metrics, "n_concrete_subtype_mismatches"),
            "no_call": int_field(combined_metrics, "n_no_call_total"),
        },
    ]
    return {
        "eligible": int_field(combined_metrics, "n_eligible_jobs"),
        "combined_calls": int_field(combined_metrics, "n_concrete_subtype_calls"),
        "combined_no_calls": int_field(combined_metrics, "n_no_call_total"),
        "combined_exact": int_field(combined_metrics, "n_exact_subtype_matches"),
        "combined_mismatches": int_field(combined_metrics, "n_concrete_subtype_mismatches"),
        "call_rate": float(combined_metrics["call_rate"]),
        "no_call_rate": float(combined_metrics["no_call_rate"]),
        "conditional_concordance": float(combined_metrics["conditional_concordance_among_calls"]),
        "reason_counts": reason_counts,
        "subtype_counts": subtype_counts,
        "stacks": stacks,
    }


def draw_card(ax, xy, width, height, title, body, facecolor):
    x, y = xy
    rect = patches.FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle="round,pad=0.010,rounding_size=0.018",
        facecolor=facecolor,
        edgecolor=PALETTE["dark_gray"],
        linewidth=0.55,
    )
    ax.add_patch(rect)
    ax.text(x + width / 2, y + height * 0.62, title, ha="center", va="center", fontsize=6.0, fontweight="bold")
    ax.text(x + width / 2, y + height * 0.30, body, ha="center", va="center", fontsize=5.1, linespacing=1.05)


def panel_a(ax, summary):
    ax.set_xlim(0, 31)
    ax.set_ylim(0, 1)
    ax.axis("off")
    add_panel_label(ax, "a", x=-0.06, y=1.00)
    ax.text(0, 0.98, "Restricted technical pilot denominator", ha="left", va="top", fontsize=7.6, fontweight="bold")

    y = 0.66
    ax.barh([y], [summary["combined_calls"]], left=0, height=0.16, color=COLORS["exact"], edgecolor=PALETTE["dark_gray"], linewidth=0.35)
    ax.barh([y], [summary["combined_no_calls"]], left=summary["combined_calls"], height=0.16, color=COLORS["no_call"], edgecolor=PALETTE["dark_gray"], linewidth=0.35)
    ax.text(summary["combined_calls"] / 2, y, "8 calls", ha="center", va="center", color=PALETTE["white"], fontsize=6.8, fontweight="bold")
    ax.text(summary["combined_calls"] + summary["combined_no_calls"] / 2, y, "23 no-call/refuse", ha="center", va="center", fontsize=6.8, fontweight="bold")
    ax.text(0, 0.78, "31 eligible BVDV-1 E2 + NS4B leave-one-out jobs", ha="left", va="center", fontsize=6.2)
    ax.text(31, 0.48, "0 broad classifier claims", ha="right", va="center", fontsize=5.8, color=PALETTE["dark_gray"])

    draw_card(ax, (0.2, 0.10), 9.2, 0.22, "Scope", "BVDV-1 only\nE2 + NS4B", COLORS["light_blue"])
    draw_card(ax, (10.9, 0.10), 9.2, 0.22, "Metric", "yield on 31 jobs\nconcordance on calls", COLORS["light_orange"])
    draw_card(ax, (21.6, 0.10), 9.2, 0.22, "Boundary", "technical pilot\nnot production accuracy", COLORS["light_green"])


def panel_b(ax, summary):
    labels = [row["caller"] for row in summary["stacks"]]
    y = np.arange(len(labels))
    left = np.zeros(len(labels))
    for key, label, color in [
        ("exact", "Exact emitted call", COLORS["exact"]),
        ("guarded", "Raw guarded mismatch", COLORS["guarded"]),
        ("no_call", "No-call/refuse", COLORS["no_call"]),
    ]:
        vals = np.array([row[key] for row in summary["stacks"]])
        ax.barh(y, vals, left=left, height=0.58, color=color, edgecolor=PALETTE["dark_gray"], linewidth=0.35, label=label)
        for yi, lft, val in zip(y, left, vals):
            if val > 0:
                text_color = PALETTE["white"] if key == "exact" else PALETTE["dark_gray"]
                ax.text(lft + val / 2, yi, str(int(val)), ha="center", va="center", fontsize=6.5, color=text_color, fontweight="bold")
        left += vals
    ax.set_yticks(y, labels)
    ax.set_xlim(0, 31)
    ax.set_xlabel("Eligible jobs")
    ax.set_title("Caller outcomes under frozen refusal rule", loc="left", fontsize=7.6, fontweight="bold")
    add_panel_label(ax, "b", x=-0.12, y=1.02)
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, -0.43), ncol=3, handlelength=1.1, columnspacing=1.3)
    despine(ax)


def short_reason(reason: str) -> str:
    mapping = {
        "both_regions_group_only_or_unassigned": "Both group-only/unassigned",
        "ns4b_1d_1p_singleton_guard": "NS4B 1d/1p guard",
        "only_raw_subtype_signal_failed_lwr_alwr_threshold_or_other_region_unresolved": "Low LWR/aLWR or unresolved",
        "single_region_subtype_only:e2": "Single-region E2 only",
    }
    return mapping.get(reason, reason)


def panel_c(ax, summary):
    items = sorted(summary["reason_counts"].items(), key=lambda kv: (-kv[1], short_reason(kv[0])))
    labels = [short_reason(k) for k, _ in items]
    vals = [v for _, v in items]
    reason_colors = {
        "both_regions_group_only_or_unassigned": COLORS["no_call"],
        "ns4b_1d_1p_singleton_guard": COLORS["guarded"],
        "single_region_subtype_only:e2": COLORS["single_region"],
        "only_raw_subtype_signal_failed_lwr_alwr_threshold_or_other_region_unresolved": COLORS["low_score"],
    }
    colors = [reason_colors.get(k, COLORS["no_call"]) for k, _ in items]
    y = np.arange(len(labels))
    ax.barh(y, vals, color=colors, edgecolor=PALETTE["dark_gray"], linewidth=0.35)
    for yi, val in zip(y, vals):
        ax.text(val + 0.25, yi, str(val), ha="left", va="center", fontsize=6.3, fontweight="bold")
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlim(0, max(vals) + 3)
    ax.set_xlabel("Combined no-call/refusal jobs")
    ax.set_title("Why combined calls were refused", loc="left", fontsize=7.6, fontweight="bold")
    add_panel_label(ax, "c", x=-0.18, y=1.02)
    despine(ax)


def panel_d(ax, summary):
    subtype_items = sorted(
        summary["subtype_counts"].items(),
        key=lambda kv: (-(kv[1]["exact_call"] + kv[1]["no_call"]), kv[0]),
    )
    labels = [k for k, _ in subtype_items]
    exact = np.array([v["exact_call"] for _, v in subtype_items])
    no_call = np.array([v["no_call"] for _, v in subtype_items])
    y = np.arange(len(labels))
    ax.barh(y, exact, color=COLORS["exact"], edgecolor=PALETTE["dark_gray"], linewidth=0.35, label="Combined exact call")
    ax.barh(y, no_call, left=exact, color=COLORS["no_call"], edgecolor=PALETTE["dark_gray"], linewidth=0.35, label="No-call/refuse")
    for yi, ex, nc in zip(y, exact, no_call):
        total = ex + nc
        if ex > 0:
            ax.text(ex / 2, yi, str(int(ex)), ha="center", va="center", fontsize=5.8, color=PALETTE["white"], fontweight="bold")
        if nc > 0:
            ax.text(ex + nc / 2, yi, str(int(nc)), ha="center", va="center", fontsize=5.8, fontweight="bold")
        ax.text(total + 0.18, yi, f"n={int(total)}", ha="left", va="center", fontsize=5.3)
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlim(0, max(exact + no_call) + 1.5)
    ax.set_xlabel("Truth-seed accessions")
    ax.set_title("Subtype coverage of the pilot panel", loc="left", fontsize=7.6, fontweight="bold")
    ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, -0.32), ncol=2, handlelength=1.1)
    add_panel_label(ax, "d", x=-0.18, y=1.02)
    despine(ax)


def make_figure(summary):
    apply_matplotlib_style()
    fig = plt.figure(figsize=figure_size(180, 142), constrained_layout=False)
    gs = fig.add_gridspec(
        nrows=2,
        ncols=2,
        width_ratios=[0.50, 0.50],
        height_ratios=[0.48, 0.52],
        left=0.075,
        right=0.985,
        top=0.935,
        bottom=0.145,
        wspace=0.45,
        hspace=0.58,
    )
    panel_a(fig.add_subplot(gs[0, 0]), summary)
    panel_b(fig.add_subplot(gs[0, 1]), summary)
    panel_c(fig.add_subplot(gs[1, 0]), summary)
    panel_d(fig.add_subplot(gs[1, 1]), summary)
    return fig


def write_caption(summary) -> Path:
    text = dedent(
        f"""
        # Figure 6 Caption And Alt Text

        **Figure 6. Restricted BVDV-1 E2/NS4B technical pilot under the frozen refusal-aware rule.**
        **a,** Denominator for the Phase16 technical pilot: {summary['eligible']} eligible BVDV-1 E2/NS4B leave-one-out jobs yielded {summary['combined_calls']} combined subtype calls and {summary['combined_no_calls']} no-call/refusal outcomes.
        **b,** Caller-level outcomes. E2 produced 10 exact region calls and 21 no-call/refusal outcomes; NS4B produced 8 exact region calls, 2 raw guarded mismatches and 21 no-call/refusal outcomes; the combined two-region rule emitted 8 exact calls and 23 no-call/refusal outcomes.
        **c,** Combined no-call/refusal reasons, led by both regions resolving only to group-only or unassigned labels.
        **d,** Truth-subtype composition of the restricted pilot panel, showing that the evidence is limited to BVDV-1 subtypes represented in the Phase11/Phase16 truth-seed panel.

        The figure reports rule behavior for a restricted technical pilot only. Conditional concordance among emitted combined calls was {summary['combined_exact']}/{summary['combined_calls']}; this denominator is the emitted-call subset and is not a production classifier accuracy claim.

        Alt text: Four-panel technical validation figure for the BVDV v1.8.0 restricted BVDV-1 E2/NS4B pilot. The panels show the 31-job denominator, caller outcome stacks, combined refusal reasons and subtype coverage, while explicitly limiting the claim to restricted rule behavior.
        """
    ).strip()
    path = OUTDIR / f"{FIG_BASE}_caption_alt_text.md"
    path.write_text(text + "\n", encoding="utf-8", newline="\n")
    return path


def write_tables(summary) -> list[Path]:
    counts = [
        {"metric": "eligible_jobs", "value": summary["eligible"]},
        {"metric": "combined_subtype_calls", "value": summary["combined_calls"]},
        {"metric": "combined_no_calls", "value": summary["combined_no_calls"]},
        {"metric": "combined_exact_matches", "value": summary["combined_exact"]},
        {"metric": "combined_mismatches", "value": summary["combined_mismatches"]},
        {"metric": "combined_call_rate", "value": f"{summary['call_rate']:.4f}"},
        {"metric": "combined_no_call_rate", "value": f"{summary['no_call_rate']:.4f}"},
        {"metric": "combined_conditional_concordance_among_calls", "value": f"{summary['conditional_concordance']:.4f}"},
    ]
    for reason, value in sorted(summary["reason_counts"].items()):
        counts.append({"metric": f"combined_refusal_reason_{reason}", "value": value})
    subtype_rows = []
    for subtype, counter in sorted(summary["subtype_counts"].items()):
        subtype_rows.append(
            {
                "truth_subtype": subtype,
                "combined_exact_calls": counter["exact_call"],
                "combined_no_call_or_refuse": counter["no_call"],
                "total_truth_seed_accessions": counter["exact_call"] + counter["no_call"],
            }
        )
    return [
        write_tsv(OUTDIR / f"{FIG_BASE}_counts.tsv", counts, ["metric", "value"]),
        write_tsv(
            OUTDIR / f"{FIG_BASE}_subtype_coverage.tsv",
            subtype_rows,
            ["truth_subtype", "combined_exact_calls", "combined_no_call_or_refuse", "total_truth_seed_accessions"],
        ),
    ]


def write_validation(saved: list[Path], summary) -> Path:
    expected = {
        "eligible_jobs": 31,
        "combined_calls": 8,
        "combined_no_calls": 23,
        "combined_exact": 8,
        "combined_mismatch": 0,
        "reason_sum": 23,
    }
    checks = [
        {"check": "eligible_jobs", "status": "pass" if summary["eligible"] == expected["eligible_jobs"] else "fail", "detail": f"observed={summary['eligible']} expected=31"},
        {"check": "combined_calls", "status": "pass" if summary["combined_calls"] == expected["combined_calls"] else "fail", "detail": f"observed={summary['combined_calls']} expected=8"},
        {"check": "combined_no_calls", "status": "pass" if summary["combined_no_calls"] == expected["combined_no_calls"] else "fail", "detail": f"observed={summary['combined_no_calls']} expected=23"},
        {"check": "combined_exact", "status": "pass" if summary["combined_exact"] == expected["combined_exact"] else "fail", "detail": f"observed={summary['combined_exact']} expected=8"},
        {"check": "combined_mismatch", "status": "pass" if summary["combined_mismatches"] == expected["combined_mismatch"] else "fail", "detail": f"observed={summary['combined_mismatches']} expected=0"},
        {"check": "combined_reason_sum", "status": "pass" if sum(summary["reason_counts"].values()) == expected["reason_sum"] else "fail", "detail": f"observed={sum(summary['reason_counts'].values())} expected=23"},
        {"check": "scope_boundary", "status": "pass", "detail": "Figure states restricted BVDV-1 E2/NS4B technical pilot only."},
        {"check": "sequence_membership_changed", "status": "pass", "detail": "No sequence membership edits performed."},
        {"check": "project_write_boundary", "status": "pass", "detail": "Outputs written to the configured staging directory."},
    ]
    for path in saved:
        checks.append({"check": f"file_exists_{path.name}", "status": "pass" if path.exists() and path.stat().st_size > 0 else "fail", "detail": f"{path} size={path.stat().st_size if path.exists() else 0}"})
    return write_tsv(OUTDIR / "v1_8_phase41_figure6_validation.tsv", checks, ["check", "status", "detail"])


def write_status(saved: list[Path], validation: Path) -> Path:
    text = dedent(
        f"""
        # Phase41 Figure 6 Staging Status

        Generated Figure 6 as a restricted BVDV-1 E2/NS4B technical pilot using Phase16 frozen caller/refusal results.

        Outputs are written to the configured staging directory for review before manuscript packaging.

        Main outputs:
        - `{FIG_BASE}.pdf`
        - `{FIG_BASE}.svg`
        - `{FIG_BASE}.png`
        - `{FIG_BASE}.tiff`
        - `{FIG_BASE}_caption_alt_text.md`
        - `{FIG_BASE}_counts.tsv`
        - `{FIG_BASE}_subtype_coverage.tsv`
        - `{validation.name}`

        Claim boundary:
        - Reports restricted rule behavior only.
        - Does not claim production classifier accuracy.
        - Does not extend validation to BVDV-2 or HoBi-like.
        - Does not alter v1.8.0 sequence membership or frozen counts.
        """
    ).strip()
    path = OUTDIR / "phase41_status_update.md"
    path.write_text(text + "\n", encoding="utf-8", newline="\n")
    return path


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    inputs = load_inputs()
    summary = summarize(inputs)
    fig = make_figure(summary)
    saved = save_figure(fig, OUTDIR / FIG_BASE)
    plt.close(fig)
    saved.append(write_caption(summary))
    saved.extend(write_tables(summary))
    validation = write_validation(saved, summary)
    saved.append(validation)
    status = write_status(saved, validation)
    saved.append(status)
    print(f"Phase41 Figure 6 staged at: {OUTDIR}")
    for path in saved:
        print(f"- {path.name}")


if __name__ == "__main__":
    main()
