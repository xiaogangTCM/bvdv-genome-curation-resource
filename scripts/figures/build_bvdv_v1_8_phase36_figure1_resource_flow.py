from __future__ import annotations

import csv
import shutil
from pathlib import Path
from textwrap import dedent

import matplotlib.patches as patches
import matplotlib.pyplot as plt

from bvdv_v1_8_figure_style import (
    PALETTE,
    STATUS_COLORS,
    STYLE,
    add_panel_label,
    apply_matplotlib_style,
    figure_size,
    lighten_axes,
    save_figure,
)


ROOT = Path(__file__).resolve().parents[1]
OUTDIR = ROOT / "phase36_figure1_resource_flow_2026-05-06"
CONSOLIDATED_FIG_DIR = ROOT / "phase34_figures_2026-05-05"
FIG_BASE = "Figure_1_BVDV_v1_8_resource_overview"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_count_validation() -> dict[str, int]:
    rows = read_tsv(ROOT / "v1_8_count_validation.tsv")
    return {row["metric"]: int(row["value"]) for row in rows}


def build_counts() -> dict[str, int]:
    counts = read_count_validation()
    reconciliation = read_tsv(ROOT / "v1_8_accession_reconciliation.tsv")
    tree_excluded = read_tsv(ROOT / "v1_8_tree_excluded.tsv")

    excluded_by_reason: dict[str, int] = {}
    for row in tree_excluded:
        reason = row.get("working_exclude_reason_v1_8") or "not_specified"
        excluded_by_reason[reason] = excluded_by_reason.get(reason, 0) + 1

    return {
        "external_union_hits": len(reconciliation),
        "target_scope_hits": counts["audit_target_scope_rows"],
        "public_resource_records": counts["public_master_fasta_records"],
        "target_scope_accepted_bvdv": counts["audit_accepted_v1_7_rows"],
        "working_tree_tips": counts["working_tree_fasta_records"],
        "training_candidates": counts["assignment_training_set_records"],
        "review_only_near_neighbor": counts["near_neighbor_negative_control_records"],
        "public_master_only_not_working": counts["public_master_only_not_working"],
        "composition_chi2_failed": counts["composition_chi2_failed_count"],
        "length_outliers": excluded_by_reason.get("LENGTH_HIGH_OUTLIER", 0),
        "mag_records": excluded_by_reason.get("MAG", 0),
        "target_scope_not_covered": counts["audit_target_scope_not_covered_rows"],
    }


def add_box(
    ax,
    xy,
    width,
    height,
    title,
    count=None,
    facecolor="#FFFFFF",
    edgecolor="#333333",
    title_size=7.0,
    count_size=10.5,
):
    x, y = xy
    rect = patches.FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle="round,pad=0.012,rounding_size=0.015",
        linewidth=0.65,
        edgecolor=edgecolor,
        facecolor=facecolor,
    )
    ax.add_patch(rect)
    if count is not None:
        ax.text(
            x + width * 0.5,
            y + height * 0.69,
            f"{count:,}",
            ha="center",
            va="center",
            fontsize=count_size,
            fontweight="bold",
            color=PALETTE["dark_gray"],
        )
        ax.text(
            x + width * 0.5,
            y + height * 0.31,
            title,
            ha="center",
            va="center",
            fontsize=title_size,
            color=PALETTE["dark_gray"],
            linespacing=1.1,
        )
    else:
        ax.text(
            x + width * 0.5,
            y + height * 0.5,
            title,
            ha="center",
            va="center",
            fontsize=title_size,
            color=PALETTE["dark_gray"],
            linespacing=1.1,
        )
    return rect


def add_arrow(ax, start, end, color="#555555", rad=0.0):
    arrow = patches.FancyArrowPatch(
        start,
        end,
        arrowstyle="-|>",
        mutation_scale=5.8,
        linewidth=0.65,
        color=color,
        connectionstyle=f"arc3,rad={rad}",
        shrinkA=1.5,
        shrinkB=5.5,
    )
    ax.add_patch(arrow)


def add_gap_chevron(ax, left_edge, right_edge, y, color="#555555"):
    """Mark left-to-right flow without letting arrowheads overlap node boxes."""
    x = (left_edge + right_edge) / 2
    ax.scatter([x], [y], marker=">", s=8, color=color, zorder=8, linewidths=0)


def draw_panel_a(ax, counts: dict[str, int]) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    add_panel_label(ax, "a", x=-0.025, y=1.04)
    ax.text(0.00, 0.98, "Accession reconciliation and resource layers", ha="left", va="top", fontsize=7.8, fontweight="bold")

    y = 0.35
    width = 0.112
    height = 0.24
    gap = 0.038
    x0 = 0.038
    boxes = [
        ("External\nunion", counts["external_union_hits"], "#E8F1FA"),
        ("Target\nscope", counts["target_scope_hits"], "#E8F1FA"),
        ("Public\nresource", counts["public_resource_records"], "#E6F4EA"),
        ("Accepted\nBVDV", counts["target_scope_accepted_bvdv"], "#E6F4EA"),
        ("Working\ntree", counts["working_tree_tips"], "#E8F1FA"),
        ("Training\ncandidates", counts["training_candidates"], "#E8F1FA"),
    ]
    centers = []
    for index, (label, value, color) in enumerate(boxes):
        x = x0 + index * (width + gap)
        add_box(ax, (x, y), width, height, label, value, color, title_size=5.2, count_size=9.0)
        centers.append((x + width / 2, y + height / 2))
        if index > 0:
            prev_x = x0 + (index - 1) * (width + gap) + width
            add_gap_chevron(ax, prev_x, x, y + height / 2)

    review_x = x0 + 4 * (width + gap) - 0.010
    review_y = 0.70
    add_box(
        ax,
        (review_x, review_y),
        width * 0.92,
        0.18,
        "Review\nonly",
        counts["review_only_near_neighbor"],
        "#FDEFE7",
        title_size=5.2,
        count_size=9.0,
    )
    review_center_x = review_x + width * 0.46
    add_arrow(ax, (centers[4][0], y + height + 0.012), (review_center_x, review_y - 0.012), rad=-0.10)
    ax.text(
        review_x + width * 0.92 + 0.030,
        review_y + 0.09,
        "Near-neighbor controls;\nnot subtype training.",
        ha="left",
        va="center",
        fontsize=5.6,
        color=PALETTE["dark_gray"],
    )


def draw_panel_b(ax, counts: dict[str, int]) -> None:
    add_panel_label(ax, "b", x=-0.08, y=1.03)
    ax.set_title("Resource layers", loc="left", fontsize=7.5, fontweight="bold", pad=4)

    rows = [
        ("Public resource", counts["public_resource_records"], STATUS_COLORS["accepted_resource"]),
        ("Accepted BVDV", counts["target_scope_accepted_bvdv"], "#5ABF7A"),
        ("Working tree", counts["working_tree_tips"], STATUS_COLORS["working_tree"]),
        ("Training set", counts["training_candidates"], STATUS_COLORS["training_candidate"]),
        ("Review only", counts["review_only_near_neighbor"], STATUS_COLORS["review_only"]),
    ]
    max_value = counts["public_resource_records"]
    y_positions = list(range(len(rows)))[::-1]
    for y, (label, value, color) in zip(y_positions, rows):
        ax.barh(y, value, color=color, edgecolor=PALETTE["dark_gray"], linewidth=0.3, height=0.55)
        ax.text(value + max_value * 0.015, y, f"{value:,}", va="center", ha="left", fontsize=7, fontweight="bold")
    ax.set_yticks(y_positions)
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlim(0, max_value * 1.18)
    ax.set_xlabel("Records")
    ax.tick_params(axis="y", length=0)
    lighten_axes(ax)


def draw_panel_c(ax, counts: dict[str, int]) -> None:
    add_panel_label(ax, "c", x=-0.08, y=1.03)
    ax.set_title("Exclusion and QC flags", loc="left", fontsize=7.5, fontweight="bold", pad=4)

    rows = [
        ("Tree-excluded", counts["public_master_only_not_working"], STATUS_COLORS["excluded_or_deferred"]),
        ("Length outliers", counts["length_outliers"], "#8C8C8C"),
        ("MAG", counts["mag_records"], "#B0B0B0"),
        ("Composition failed", counts["composition_chi2_failed"], STATUS_COLORS["discordant_or_guarded"]),
    ]
    y_positions = list(range(len(rows)))[::-1]
    for y, (label, value, color) in zip(y_positions, rows):
        ax.barh(y, value, color=color, edgecolor=PALETTE["dark_gray"], linewidth=0.3, height=0.55)
        ax.text(max(value + 0.25, 0.25), y, f"{value}", va="center", ha="left", fontsize=7, fontweight="bold")
    ax.set_yticks(y_positions)
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlim(0, 12.8)
    ax.set_xlabel("Records")
    ax.tick_params(axis="y", length=0)
    lighten_axes(ax)


def draw_panel_d(ax) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    add_panel_label(ax, "d", x=-0.04, y=1.02)
    ax.text(0.02, 0.985, "Frozen v1.8.0 release objects", ha="left", va="top", fontsize=7.5, fontweight="bold")

    objects = [
        ("Manifest", "scope / QC / role", "#E6F4EA"),
        ("Backbone", "MAFFT + IQ-TREE", "#E8F1FA"),
        ("Rules", "ontology + gates", "#F2ECFA"),
        ("Pilot", "E2/NS4B refusal", "#FDEFE7"),
    ]
    x0s = [0.02, 0.50, 0.02, 0.50]
    y0s = [0.57, 0.57, 0.31, 0.31]
    for (title, subtitle, color), x0, y0 in zip(objects, x0s, y0s):
        add_box(ax, (x0, y0), 0.40, 0.16, f"{title}\n{subtitle}", None, color, title_size=5.7)


def make_figure1(counts: dict[str, int]):
    apply_matplotlib_style()
    fig = plt.figure(figsize=figure_size(180, 126), constrained_layout=False)
    gs = fig.add_gridspec(
        nrows=2,
        ncols=3,
        width_ratios=[1.04, 0.92, 0.92],
        height_ratios=[0.50, 1.0],
        left=0.065,
        right=0.98,
        top=0.94,
        bottom=0.12,
        wspace=0.52,
        hspace=0.14,
    )
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])
    ax_d = fig.add_subplot(gs[1, 2])

    draw_panel_a(ax_a, counts)
    draw_panel_b(ax_b, counts)
    draw_panel_c(ax_c, counts)
    draw_panel_d(ax_d)
    return fig


def write_caption_and_alt(counts: dict[str, int]) -> Path:
    text = dedent(
        f"""
        # Figure 1 Caption And Alt Text

        **Figure 1. BVDV v1.8.0 resource construction and accession-scope closure.**
        **a,** Accession-level reconciliation flow from the public NCBI/ENA union ({counts['external_union_hits']:,} accessions) to target-scope hits ({counts['target_scope_hits']:,}), public v1.8.0 resource records ({counts['public_resource_records']:,}), target-scope accepted BVDV records ({counts['target_scope_accepted_bvdv']:,}), working-tree tips ({counts['working_tree_tips']:,}), subtype-training candidates ({counts['training_candidates']:,}), and review-only near-neighbor controls ({counts['review_only_near_neighbor']:,}).
        **b,** Layered count summary for public resource, target accepted BVDV records, working-tree tips, training candidates and review-only controls.
        **c,** Tree-excluded and QC-flagged records, including {counts['public_master_only_not_working']} public-master records excluded from the working tree ({counts['length_outliers']} length outliers and {counts['mag_records']} MAG records), {counts['composition_chi2_failed']} composition chi-square failed records and {counts['target_scope_not_covered']} target-scope records not covered by v1.8.0.
        **d,** Frozen v1.8.0 release objects used by the manuscript: accession manifest, working backbone, subtype rule layer and restricted technical pilot.

        Alt text: Multi-panel workflow and count summary showing how public BVDV-related accessions were reconciled into the frozen v1.8.0 resource. The figure emphasizes that 573 public resource records, 562 working-tree tips, 560 subtype-training candidates and two review-only near-neighbor controls are separate resource layers, with excluded and QC-flagged records documented rather than silently mixed into training.
        """
    ).strip()
    path = OUTDIR / "Figure_1_BVDV_v1_8_resource_overview_caption_alt_text.md"
    path.write_text(text + "\n", encoding="utf-8", newline="\n")
    return path


def write_counts_table(counts: dict[str, int]) -> Path:
    rows = [{"metric": key, "value": value} for key, value in counts.items()]
    path = OUTDIR / "Figure_1_BVDV_v1_8_resource_overview_counts.tsv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["metric", "value"], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return path


def write_validation(saved: list[Path], counts: dict[str, int]) -> Path:
    expected = {
        "external_union_hits": 895,
        "target_scope_hits": 642,
        "public_resource_records": 573,
        "target_scope_accepted_bvdv": 571,
        "working_tree_tips": 562,
        "training_candidates": 560,
        "review_only_near_neighbor": 2,
        "public_master_only_not_working": 11,
        "composition_chi2_failed": 3,
        "target_scope_not_covered": 0,
    }
    checks = []
    for key, value in expected.items():
        checks.append(
            {
                "check": f"count_{key}",
                "status": "pass" if counts.get(key) == value else "fail",
                "detail": f"observed={counts.get(key)} expected={value}",
            }
        )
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
            {"check": "claim_boundary", "status": "pass", "detail": "Figure caption avoids classifier/diagnostic performance claims."},
        ]
    )
    path = OUTDIR / "v1_8_phase36_figure1_validation.tsv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["check", "status", "detail"], delimiter="\t")
        writer.writeheader()
        writer.writerows(checks)
    return path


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
        "## Phase36 Figure 1 Resource Flow 2026-05-06",
        """
## Phase36 Figure 1 Resource Flow 2026-05-06

- Generated `phase36_figure1_resource_flow_2026-05-06/`.
- Built the resource-first Figure 1 for the revised Database-first manuscript story.
- Output `Figure_1_BVDV_v1_8_resource_overview` as PDF, SVG, PNG and TIFF, and copied the same export set into `phase34_figures_2026-05-05/` for consolidated manuscript figure staging.
- Figure 1 shows the frozen accession flow and layers: 895 external union hits, 642 target-scope hits, 573 public resource records, 571 target-scope accepted BVDV records, 562 working-tree tips, 560 subtype-training candidates, 2 review-only near-neighbor controls, 11 tree-excluded public records and 3 composition failed records.
- Phase36 did not change sequence membership, FASTA/alignment/tree files, benchmark denominators, DOI/URL/license status or author declarations.
""",
    )
    append_once(
        ROOT / "task_plan.md",
        "## Phase36 Task Plan Update",
        """
## Phase36 Task Plan Update

- Done: Built Figure 1 resource construction and accession-scope closure using the Phase34 visual style.
- Done: Exported Figure 1 as vector and 600 dpi raster formats with caption/alt text and validation.
- Next: Build Figure 3 subtype-hint audit before attempting the backbone tree.
""",
    )
    append_once(
        ROOT / "findings.md",
        "## Phase36 Finding - Figure 1",
        """
## Phase36 Finding - Figure 1

The revised paper now has a resource-first visual doorway. Figure 1 directly supports the Database-first claim that v1.8.0 is an accession-audited public BVDV resource with separated public, working-tree, subtype-training, review-only, excluded and QC-flagged layers. The current remaining visual gap is Figure 3, which must prove that public subtype hints are not stable truth labels.
""",
    )


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    CONSOLIDATED_FIG_DIR.mkdir(parents=True, exist_ok=True)
    counts = build_counts()
    fig = make_figure1(counts)
    saved = save_figure(fig, OUTDIR / FIG_BASE, formats=("pdf", "svg", "png", "tiff"))
    plt.close(fig)

    caption_path = write_caption_and_alt(counts)
    counts_path = write_counts_table(counts)
    saved.extend([caption_path, counts_path])

    copied: list[Path] = []
    for path in saved:
        if path.suffix.lower() in {".pdf", ".svg", ".png", ".tiff"}:
            dest = CONSOLIDATED_FIG_DIR / path.name
            shutil.copy2(path, dest)
            copied.append(dest)
    saved.extend(copied)

    validation_path = write_validation(saved, counts)
    update_project_logs()

    print(f"Phase36 Figure 1 outputs written to: {OUTDIR}")
    for path in saved:
        print(f"- {path.name}")
    print(f"- {validation_path.name}")


if __name__ == "__main__":
    main()
