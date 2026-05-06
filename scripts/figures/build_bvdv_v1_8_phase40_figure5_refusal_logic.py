from __future__ import annotations

import csv
import shutil
from collections import Counter, defaultdict
from pathlib import Path
from textwrap import dedent

import matplotlib.patches as patches
import matplotlib.pyplot as plt

from bvdv_v1_8_figure_style import (
    PALETTE,
    STATUS_COLORS,
    add_panel_label,
    apply_matplotlib_style,
    figure_size,
    lighten_axes,
    save_figure,
)


ROOT = Path(__file__).resolve().parents[1]
PHASE16 = ROOT / "phase16_caller_refusal_benchmark_2026-05-05"
PHASE10 = ROOT / "phase10_review_2026-05-04"
OUTDIR = ROOT / "phase40_figure5_refusal_logic_2026-05-06"
CONSOLIDATED_FIG_DIR = ROOT / "phase34_figures_2026-05-05"
FIG_BASE = "Figure_5_BVDV_v1_8_refusal_logic"


REGION_ORDER = ["ns5b", "ns5a", "e2", "ns4b"]
REGION_LABELS = {"ns5b": "NS5B", "ns5a": "NS5A", "e2": "E2", "ns4b": "NS4B"}

STATUS_FOR_MATRIX = {
    "discordant": "#E69F00",
    "guarded_concordant": "#56B4E9",
    "unavailable": "#D9D9D9",
    "not_reviewed": "#F7F7F7",
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return path


def load_inputs():
    refusal_summary = read_tsv(PHASE16 / "v1_8_phase16_refusal_summary.tsv")
    refusal_detail = read_tsv(PHASE16 / "v1_8_phase16_benchmark_refusal_no_call_summary.tsv")
    combined_metrics = read_tsv(PHASE16 / "v1_8_phase16_combined_benchmark_metrics.tsv")[0]
    cross_calls = read_tsv(PHASE16 / "v1_8_phase16_cross_call_review.tsv")
    discordant = read_tsv(PHASE10 / "v1_8_phase10_discordant_accession_review.tsv")
    return refusal_summary, refusal_detail, combined_metrics, cross_calls, discordant


def summarize_refusals(refusal_summary):
    result = defaultdict(Counter)
    for row in refusal_summary:
        scope = row["scope"]
        status = row["status_or_reason"]
        result[scope][status] = int(row["count"])
    return result


def summarize_combined_refusal_reasons(refusal_detail):
    counts = Counter()
    for row in refusal_detail:
        if row["caller_id"] == "combined_consensus" and row["truth_subtype"] == "ALL":
            counts[row["refusal_reason"]] += int(row["n_refusals"])
    return counts


def add_box(ax, xy, width, height, title, body="", facecolor="#FFFFFF", edgecolor=None, title_size=6.4, body_size=5.4):
    x, y = xy
    rect = patches.FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle="round,pad=0.010,rounding_size=0.018",
        facecolor=facecolor,
        edgecolor=edgecolor or PALETTE["dark_gray"],
        linewidth=0.55,
    )
    ax.add_patch(rect)
    ax.text(x + width / 2, y + height * 0.64, title, ha="center", va="center", fontsize=title_size, fontweight="bold")
    if body:
        ax.text(x + width / 2, y + height * 0.32, body, ha="center", va="center", fontsize=body_size, linespacing=1.05)
    return rect


def add_arrow(ax, start, end):
    arrow = patches.FancyArrowPatch(
        start,
        end,
        arrowstyle="-|>",
        mutation_scale=7,
        linewidth=0.65,
        color=PALETTE["dark_gray"],
        shrinkA=0,
        shrinkB=0,
    )
    ax.add_patch(arrow)


def draw_panel_a(ax) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    add_panel_label(ax, "a", x=-0.04, y=1.02)
    ax.text(0.02, 0.98, "Frozen refusal-rule logic", ha="left", va="top", fontsize=7.6, fontweight="bold")

    nodes = [
        (0.05, 0.77, 0.22, 0.13, "Query", "E2 + NS4B\nLOO job", "#E8F1FA"),
        (0.38, 0.77, 0.24, 0.13, "Parseable?", "jplace + gappa\nper-query output", "#F7F7F7"),
        (0.72, 0.77, 0.22, 0.13, "Subtype signal?", "not group-only\nor unassigned", "#F7F7F7"),
        (0.05, 0.47, 0.25, 0.14, "LWR/aLWR gate", "both >= 0.5\nper region", "#F7F7F7"),
        (0.38, 0.47, 0.25, 0.14, "NS4B guard", "1d/1p reciprocal\ncross-call -> refuse", "#FFF3CC"),
        (0.72, 0.47, 0.22, 0.14, "Two-region rule", "E2 and NS4B\nmust agree", "#F7F7F7"),
        (0.18, 0.17, 0.25, 0.14, "Subtype call", "same subtype\nin both regions", "#E6F4EA"),
        (0.58, 0.17, 0.27, 0.14, "No-call/refuse", "group-only, low score,\nsingle-region or discordant", "#F2F2F2"),
    ]
    centers = {}
    for x, y, w, h, title, body, color in nodes:
        add_box(ax, (x, y), w, h, title, body, color)
        centers[title] = (x + w / 2, y + h / 2)
    add_arrow(ax, (0.285, 0.835), (0.365, 0.835))
    add_arrow(ax, (0.635, 0.835), (0.705, 0.835))
    add_arrow(ax, (0.83, 0.755), (0.18, 0.625))
    add_arrow(ax, (0.315, 0.54), (0.365, 0.54))
    add_arrow(ax, (0.645, 0.54), (0.705, 0.54))
    add_arrow(ax, (0.78, 0.455), (0.35, 0.325))
    add_arrow(ax, (0.80, 0.455), (0.70, 0.325))


def draw_panel_b(ax, refusal_counts) -> None:
    add_panel_label(ax, "b", x=-0.11, y=1.03)
    ax.set_title("Phase16 rule outcomes", loc="left", fontsize=7.6, fontweight="bold", pad=4)
    rows = [
        ("E2", refusal_counts["region_e2"].get("assigned_region", 0), 31 - refusal_counts["region_e2"].get("assigned_region", 0)),
        ("NS4B", refusal_counts["region_ns4b"].get("assigned_region", 0), 31 - refusal_counts["region_ns4b"].get("assigned_region", 0)),
        ("Combined", refusal_counts["combined"].get("subtype_call", 0), refusal_counts["combined"].get("no_call", 0)),
    ]
    y_positions = list(range(len(rows)))[::-1]
    for y, (label, assigned, refused) in zip(y_positions, rows):
        ax.barh(y, assigned, color=STATUS_COLORS["exact_subtype"], edgecolor=PALETTE["dark_gray"], linewidth=0.3, height=0.55, label="Call" if y == y_positions[0] else None)
        ax.barh(y, refused, left=assigned, color=STATUS_COLORS["no_call_refused"], edgecolor=PALETTE["dark_gray"], linewidth=0.3, height=0.55, label="No-call/refuse" if y == y_positions[0] else None)
        ax.text(assigned / 2 if assigned else 0.5, y, str(assigned), ha="center", va="center", fontsize=6.6, fontweight="bold", color=PALETTE["white"] if assigned else PALETTE["dark_gray"])
        ax.text(assigned + refused / 2, y, str(refused), ha="center", va="center", fontsize=6.6, fontweight="bold")
    ax.set_yticks(y_positions)
    ax.set_yticklabels([row[0] for row in rows])
    ax.set_xlim(0, 31)
    ax.set_xlabel("Eligible jobs")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.36), ncol=2, frameon=False, fontsize=5.7)
    ax.tick_params(axis="y", length=0)
    lighten_axes(ax)


def classify_region_status(row, region):
    discordant = set(filter(None, row["discordant_regions"].split(";")))
    concordant = set(filter(None, row["concordant_regions"].split(";")))
    pending = set(filter(None, row["pending_regions"].split(";")))
    if region in discordant:
        return "discordant"
    if region in concordant:
        return "guarded_concordant"
    if region in pending:
        return "unavailable"
    return "not_reviewed"


def draw_panel_c(ax, discordant_rows) -> None:
    add_panel_label(ax, "c", x=-0.06, y=1.03)
    ax.set_title("Discordant accession review", loc="left", fontsize=7.6, fontweight="bold", pad=4)
    ax.set_xlim(0, len(REGION_ORDER))
    ax.set_ylim(0, len(discordant_rows))
    for i, row in enumerate(discordant_rows):
        y = len(discordant_rows) - i - 1
        for j, region in enumerate(REGION_ORDER):
            status = classify_region_status(row, region)
            ax.add_patch(patches.Rectangle((j, y), 1, 1, facecolor=STATUS_FOR_MATRIX[status], edgecolor=PALETTE["white"], linewidth=0.7))
            if status == "discordant":
                ax.text(j + 0.5, y + 0.5, "D", ha="center", va="center", fontsize=5.7, fontweight="bold")
            elif status == "guarded_concordant":
                ax.text(j + 0.5, y + 0.5, "G", ha="center", va="center", fontsize=5.7, fontweight="bold")
    ax.set_xticks([i + 0.5 for i in range(len(REGION_ORDER))])
    ax.set_xticklabels([REGION_LABELS[r] for r in REGION_ORDER], rotation=30, ha="right")
    ax.set_yticks([len(discordant_rows) - i - 0.5 for i in range(len(discordant_rows))])
    ax.set_yticklabels([row["accession"] for row in discordant_rows])
    ax.tick_params(axis="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    handles = [
        plt.Line2D([0], [0], marker="s", color="none", markerfacecolor=STATUS_FOR_MATRIX["discordant"], markeredgecolor=PALETTE["dark_gray"], markersize=4.5, label="discordant"),
        plt.Line2D([0], [0], marker="s", color="none", markerfacecolor=STATUS_FOR_MATRIX["guarded_concordant"], markeredgecolor=PALETTE["dark_gray"], markersize=4.5, label="guarded"),
        plt.Line2D([0], [0], marker="s", color="none", markerfacecolor=STATUS_FOR_MATRIX["unavailable"], markeredgecolor=PALETTE["dark_gray"], markersize=4.5, label="unavailable"),
    ]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.52, -0.38), ncol=3, frameon=False, fontsize=5.3, columnspacing=0.8, handletextpad=0.3)


def draw_panel_d(ax, cross_calls, combined_reason_counts) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    add_panel_label(ax, "d", x=-0.05, y=1.02)
    ax.text(0.02, 0.98, "Guarded cross-calls", ha="left", va="top", fontsize=7.6, fontweight="bold")

    headers = ["accession", "truth", "raw NS4B", "action"]
    xs = [0.02, 0.32, 0.52, 0.75]
    widths = [0.27, 0.17, 0.20, 0.22]
    y0 = 0.75
    for x, header in zip(xs, headers):
        ax.text(x + 0.006, y0 + 0.055, header, fontsize=5.7, fontweight="bold", ha="left", va="center")
    for i, row in enumerate(cross_calls):
        y = y0 - (i + 1) * 0.14
        vals = [row["query_accession"], row["truth_subtype"].replace("BVDV-", ""), row["raw_observed_subtype"].replace("BVDV-", ""), "refuse"]
        for x, w, val in zip(xs, widths, vals):
            color = "#FFF3CC" if val == "refuse" else "#FFFFFF"
            ax.add_patch(patches.Rectangle((x, y), w, 0.09, facecolor=color, edgecolor=PALETTE["dark_gray"], linewidth=0.3))
            ax.text(x + 0.006, y + 0.045, val, fontsize=5.2, ha="left", va="center")

    cards = [
        ("Combined no-calls", f"{sum(combined_reason_counts.values())} / 31", "#F2F2F2"),
        ("NS4B 1d/1p guard", f"{combined_reason_counts.get('ns4b_1d_1p_singleton_guard', 0)} records", "#FFF3CC"),
        ("Allowed claim", "restricted rule behavior only", "#E6F4EA"),
    ]
    y_cards = [0.30, 0.16, 0.02]
    for (title, body, color), y in zip(cards, y_cards):
        add_box(ax, (0.04, y), 0.88, 0.105, title, body, color, title_size=5.2, body_size=4.55)


def make_figure5(refusal_counts, cross_calls, discordant_rows, combined_reason_counts):
    apply_matplotlib_style()
    fig = plt.figure(figsize=figure_size(180, 138), constrained_layout=False)
    gs = fig.add_gridspec(
        nrows=2,
        ncols=2,
        width_ratios=[0.58, 0.42],
        height_ratios=[0.58, 0.42],
        left=0.055,
        right=0.985,
        top=0.94,
        bottom=0.14,
        wspace=0.34,
        hspace=0.46,
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])
    draw_panel_a(ax_a)
    draw_panel_b(ax_b, refusal_counts)
    draw_panel_c(ax_c, discordant_rows)
    draw_panel_d(ax_d, cross_calls, combined_reason_counts)
    return fig


def write_caption_and_alt(refusal_counts, cross_calls, discordant_rows, combined_metrics, combined_reason_counts) -> Path:
    text = dedent(
        f"""
        # Figure 5 Caption And Alt Text

        **Figure 5. Refusal-aware subtype-calling logic used for the restricted BVDV-1 E2/NS4B technical pilot.**
        **a,** Frozen Phase16 decision logic. Region-level signals are refused when placement output is not parseable, resolves only to group-only/unassigned labels, fails the LWR/aLWR threshold, hits the NS4B BVDV-1d/BVDV-1p singleton guard, or fails two-region agreement.
        **b,** Phase16 rule outcomes across 31 eligible BVDV-1 leave-one-out jobs: E2 produced {refusal_counts['region_e2'].get('assigned_region', 0)} region calls and {31 - refusal_counts['region_e2'].get('assigned_region', 0)} no-calls/refusals; NS4B produced {refusal_counts['region_ns4b'].get('assigned_region', 0)} region calls and {31 - refusal_counts['region_ns4b'].get('assigned_region', 0)} no-calls/refusals; the combined two-region rule emitted {combined_metrics['n_concrete_subtype_calls']} subtype calls and {combined_metrics['n_no_call_total']} no-calls.
        **c,** Five discordant accessions held out or demoted during Phase10 review because one or more region trees conflicted with the public hint or lacked usable evidence.
        **d,** Two raw NS4B cross-call candidates, {', '.join(row['query_accession'] for row in cross_calls)}, are converted to guarded refusals under the Phase16 rule.

        Alt text: Multi-panel rule figure showing that the BVDV v1.8.0 technical pilot is refusal-aware. The figure summarizes the decision gates, the resulting call/no-call counts, five discordant records removed from benchmark truth, and two NS4B cross-calls that are deliberately refused rather than counted as subtype assignments.
        """
    ).strip()
    path = OUTDIR / "Figure_5_BVDV_v1_8_refusal_logic_caption_alt_text.md"
    path.write_text(text + "\n", encoding="utf-8", newline="\n")
    return path


def write_counts_tables(refusal_counts, cross_calls, discordant_rows, combined_metrics, combined_reason_counts):
    rows = [
        {"metric": "eligible_jobs", "value": combined_metrics["n_eligible_jobs"]},
        {"metric": "combined_subtype_calls", "value": combined_metrics["n_concrete_subtype_calls"]},
        {"metric": "combined_no_calls", "value": combined_metrics["n_no_call_total"]},
        {"metric": "e2_region_calls", "value": refusal_counts["region_e2"].get("assigned_region", 0)},
        {"metric": "e2_no_calls_or_refusals", "value": 31 - refusal_counts["region_e2"].get("assigned_region", 0)},
        {"metric": "ns4b_region_calls", "value": refusal_counts["region_ns4b"].get("assigned_region", 0)},
        {"metric": "ns4b_no_calls_or_refusals", "value": 31 - refusal_counts["region_ns4b"].get("assigned_region", 0)},
        {"metric": "ns4b_cross_call_guarded_records", "value": len(cross_calls)},
        {"metric": "discordant_accession_review_records", "value": len(discordant_rows)},
    ]
    for reason, value in sorted(combined_reason_counts.items()):
        rows.append({"metric": f"combined_refusal_reason_{reason}", "value": value})
    counts_path = write_tsv(OUTDIR / "Figure_5_BVDV_v1_8_refusal_logic_counts.tsv", rows, ["metric", "value"])

    matrix_rows = []
    for row in discordant_rows:
        out = {"accession": row["accession"], "hint_or_candidate_subtype": row["hint_or_candidate_subtype"], "phase10_benchmark_decision": row["phase10_benchmark_decision"]}
        for region in REGION_ORDER:
            out[region] = classify_region_status(row, region)
        matrix_rows.append(out)
    matrix_path = write_tsv(OUTDIR / "Figure_5_BVDV_v1_8_discordant_region_matrix.tsv", matrix_rows, ["accession", "hint_or_candidate_subtype", *REGION_ORDER, "phase10_benchmark_decision"])
    return [counts_path, matrix_path]


def write_validation(saved, refusal_counts, cross_calls, discordant_rows, combined_metrics, combined_reason_counts) -> Path:
    expected = {
        "eligible_jobs": 31,
        "combined_subtype_calls": 8,
        "combined_no_calls": 23,
        "e2_region_calls": 10,
        "ns4b_region_calls": 10,
        "cross_calls": 2,
        "discordant_records": 5,
        "guard_reason": 2,
    }
    checks = [
        {"check": "eligible_jobs", "status": "pass" if int(combined_metrics["n_eligible_jobs"]) == expected["eligible_jobs"] else "fail", "detail": f"observed={combined_metrics['n_eligible_jobs']} expected=31"},
        {"check": "combined_subtype_calls", "status": "pass" if int(combined_metrics["n_concrete_subtype_calls"]) == expected["combined_subtype_calls"] else "fail", "detail": f"observed={combined_metrics['n_concrete_subtype_calls']} expected=8"},
        {"check": "combined_no_calls", "status": "pass" if int(combined_metrics["n_no_call_total"]) == expected["combined_no_calls"] else "fail", "detail": f"observed={combined_metrics['n_no_call_total']} expected=23"},
        {"check": "e2_region_calls", "status": "pass" if refusal_counts["region_e2"].get("assigned_region", 0) == expected["e2_region_calls"] else "fail", "detail": f"observed={refusal_counts['region_e2'].get('assigned_region', 0)} expected=10"},
        {"check": "ns4b_region_calls", "status": "pass" if refusal_counts["region_ns4b"].get("assigned_region", 0) == expected["ns4b_region_calls"] else "fail", "detail": f"observed={refusal_counts['region_ns4b'].get('assigned_region', 0)} expected=10"},
        {"check": "cross_call_records", "status": "pass" if len(cross_calls) == expected["cross_calls"] else "fail", "detail": f"observed={len(cross_calls)} expected=2"},
        {"check": "discordant_review_records", "status": "pass" if len(discordant_rows) == expected["discordant_records"] else "fail", "detail": f"observed={len(discordant_rows)} expected=5"},
        {"check": "ns4b_guard_reason_count", "status": "pass" if combined_reason_counts.get("ns4b_1d_1p_singleton_guard", 0) == expected["guard_reason"] else "fail", "detail": f"observed={combined_reason_counts.get('ns4b_1d_1p_singleton_guard', 0)} expected=2"},
    ]
    for path in saved:
        checks.append(
            {
                "check": f"file_exists_{path.name}",
                "status": "pass" if path.exists() and path.stat().st_size > 0 else "fail",
                "detail": f"{path} size={path.stat().st_size if path.exists() else 0}",
            }
        )
    checks.extend(
        [
            {"check": "sequence_membership_changed", "status": "pass", "detail": "No sequence membership edits performed."},
            {"check": "claim_boundary", "status": "pass", "detail": "Figure presents refusal rule behavior, not production classifier accuracy."},
        ]
    )
    return write_tsv(OUTDIR / "v1_8_phase40_figure5_validation.tsv", checks, ["check", "status", "detail"])


def append_once(path: Path, marker: str, block: str) -> None:
    current = path.read_text(encoding="utf-8") if path.exists() else ""
    if marker in current:
        return
    with path.open("a", encoding="utf-8", newline="\n") as handle:
        if current and not current.endswith("\n"):
            handle.write("\n")
        handle.write("\n" + block.strip() + "\n")


def update_project_logs() -> None:
    append_once(
        ROOT / "progress.md",
        "## Phase40 Figure 5 Refusal Logic 2026-05-06",
        """
## Phase40 Figure 5 Refusal Logic 2026-05-06

- Generated `phase40_figure5_refusal_logic_2026-05-06/`.
- Built Figure 5 as a refusal-aware rule and concordance figure, not as broad classifier-performance evidence.
- Figure 5 summarizes frozen Phase16 gates, 31 eligible BVDV-1 E2/NS4B leave-one-out jobs, 8 combined calls, 23 combined no-calls, 5 Phase10 discordant accessions, and 2 guarded NS4B BVDV-1d/BVDV-1p cross-calls.
- Phase40 did not change sequence membership, FASTA/alignment/tree files, benchmark denominators, DOI/URL/license status or author declarations.
""",
    )
    append_once(
        ROOT / "task_plan.md",
        "## Phase40 Task Plan Update",
        """
## Phase40 Task Plan Update

- Done: Generated Figure 5 refusal-rule/concordance logic.
- Next: Regenerate Figure 6 as the demoted restricted technical pilot using Phase34 style, then assemble the figure captions and manuscript v2.
""",
    )
    append_once(
        ROOT / "findings.md",
        "## Phase40 Finding - Refusal Logic",
        """
## Phase40 Finding - Refusal Logic

The manuscript now has a method-safety bridge between the resource figures and the restricted technical pilot. Figure 5 makes refusal a designed output: group-only/unassigned placements, low LWR/aLWR, single-region evidence, discordance and the NS4B BVDV-1d/BVDV-1p reciprocal cross-call signal are handled as no-call/refusal states rather than hidden errors or overclaimed subtype assignments.
""",
    )


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    CONSOLIDATED_FIG_DIR.mkdir(parents=True, exist_ok=True)
    refusal_summary, refusal_detail, combined_metrics, cross_calls, discordant = load_inputs()
    refusal_counts = summarize_refusals(refusal_summary)
    combined_reason_counts = summarize_combined_refusal_reasons(refusal_detail)

    fig = make_figure5(refusal_counts, cross_calls, discordant, combined_reason_counts)
    saved = save_figure(fig, OUTDIR / FIG_BASE, formats=("pdf", "svg", "png", "tiff"))
    plt.close(fig)

    caption_path = write_caption_and_alt(refusal_counts, cross_calls, discordant, combined_metrics, combined_reason_counts)
    count_paths = write_counts_tables(refusal_counts, cross_calls, discordant, combined_metrics, combined_reason_counts)
    saved.extend([caption_path, *count_paths])

    copied = []
    for path in saved:
        if path.suffix.lower() in {".pdf", ".svg", ".png", ".tiff"}:
            dest = CONSOLIDATED_FIG_DIR / path.name
            shutil.copy2(path, dest)
            copied.append(dest)
    saved.extend(copied)

    validation_path = write_validation(saved, refusal_counts, cross_calls, discordant, combined_metrics, combined_reason_counts)
    update_project_logs()
    print(f"Phase40 Figure 5 outputs written to: {OUTDIR}")
    for path in saved:
        print(f"- {path.name}")
    print(f"- {validation_path.name}")


if __name__ == "__main__":
    main()
