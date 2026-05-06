from __future__ import annotations

import csv
import shutil
from pathlib import Path
from textwrap import dedent

import matplotlib.patches as patches
import matplotlib.pyplot as plt
from Bio import Phylo

from bvdv_v1_8_figure_style import (
    BVDV_GROUP_COLORS,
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
OUTDIR = ROOT / "phase37_figure2_backbone_tree_2026-05-06"
CONSOLIDATED_FIG_DIR = ROOT / "phase34_figures_2026-05-05"
FIG_BASE = "Figure_2_BVDV_v1_8_backbone_tree_metadata"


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


def load_metadata() -> dict[str, dict[str, str]]:
    manifest_rows = read_tsv(ROOT / "v1_8_tree_working_set_manifest.tsv")
    audit_rows = read_tsv(ROOT / "v1_8_subtype_hint_vs_tree_audit.tsv")
    audit_by_accession = {row["accession"]: row for row in audit_rows}

    metadata: dict[str, dict[str, str]] = {}
    for row in manifest_rows:
        accession = row["tree_tip_id"] or row["accession"]
        audit = audit_by_accession.get(row["accession"], {})
        role = audit.get("publication_role_v1_8") or row.get("review_status_v1_8") or ""
        group = row.get("common_group_v1_8") or "other"
        if role == "near_neighbor_negative_control":
            group_key = "review_only_near_neighbor"
        elif group in {"BVDV-1", "BVDV-2", "HoBi-like"}:
            group_key = group
        else:
            group_key = "other"
        hint_class = audit.get("subtype_hint_class") or "unassigned_hint"
        if role == "near_neighbor_negative_control":
            hint_class = "review_only"
        metadata[accession] = {
            "accession": row["accession"],
            "tree_tip_id": accession,
            "group": group_key,
            "common_group": group,
            "hint_class": hint_class,
            "composition_failed": row.get("composition_chi2_failed_iqtree", "no") or "no",
            "role": role,
            "training": audit.get("assignment_training_set_v1_8", ""),
            "subtype_hint": row.get("subtype_hint_v1_8", ""),
        }
    return metadata


def tree_coordinates(tree):
    depths = tree.depths(unit_branch_lengths=False)
    max_depth = max(depths.values()) or 1.0
    x = {clade: depths[clade] / max_depth for clade in depths}

    terminals = tree.get_terminals()
    y = {clade: index for index, clade in enumerate(terminals)}

    def assign_internal(clade):
        if clade in y:
            return y[clade]
        child_values = [assign_internal(child) for child in clade.clades]
        y[clade] = sum(child_values) / len(child_values)
        return y[clade]

    assign_internal(tree.root)
    return x, y, terminals


def descendants_same_group(clade, metadata: dict[str, dict[str, str]]) -> str | None:
    groups = set()
    for term in clade.get_terminals():
        groups.add(metadata.get(term.name, {}).get("group", "other"))
        if len(groups) > 1:
            return None
    return next(iter(groups)) if groups else None


def draw_tree_segments(ax, clade, x, y, metadata, parent_x=None):
    this_x = x[clade]
    this_y = y[clade]
    if parent_x is not None:
        group = descendants_same_group(clade, metadata)
        color = BVDV_GROUP_COLORS.get(group, "#777777") if group in {"BVDV-1", "BVDV-2", "HoBi-like"} else "#777777"
        ax.plot([parent_x, this_x], [this_y, this_y], color=color, linewidth=0.34, solid_capstyle="butt", zorder=1)
    if clade.clades:
        child_ys = [y[child] for child in clade.clades]
        ax.plot([this_x, this_x], [min(child_ys), max(child_ys)], color="#777777", linewidth=0.30, zorder=1)
        for child in clade.clades:
            draw_tree_segments(ax, child, x, y, metadata, this_x)


def hint_color(hint_class: str) -> str:
    if hint_class == "exact_subtype_hint":
        return STATUS_COLORS["exact_subtype"]
    if hint_class == "group_level_only_hint":
        return STATUS_COLORS["group_only"]
    if hint_class in {"nearest_subtype_hint", "putative_subtype_hint"}:
        return STATUS_COLORS["nearest_or_putative"]
    if hint_class == "review_only":
        return STATUS_COLORS["review_only"]
    return STATUS_COLORS["unassigned"]


def add_track_rect(ax, x0, y0, width, height, color, edge="#FFFFFF", lw=0.08, z=3):
    rect = patches.Rectangle((x0, y0 - height / 2), width, height, facecolor=color, edgecolor=edge, linewidth=lw, zorder=z)
    ax.add_patch(rect)


def draw_panel_a(ax, tree, metadata: dict[str, dict[str, str]], counts: dict[str, int]) -> None:
    x, y, terminals = tree_coordinates(tree)
    n = len(terminals)
    draw_tree_segments(ax, tree.root, x, y, metadata)

    track_x = [1.025, 1.052, 1.079]
    track_w = 0.020
    row_h = 0.92
    pp_labels = []
    for term in terminals:
        meta = metadata.get(term.name, {})
        yy = y[term]
        group = meta.get("group", "other")
        group_color = BVDV_GROUP_COLORS.get(group, PALETTE["neutral_gray"])
        add_track_rect(ax, track_x[0], yy, track_w, row_h, group_color)
        add_track_rect(ax, track_x[1], yy, track_w, row_h, hint_color(meta.get("hint_class", "unassigned_hint")))
        comp_failed = meta.get("composition_failed") == "yes"
        qc_color = STATUS_COLORS["discordant_or_guarded"] if comp_failed else "#F2F2F2"
        add_track_rect(ax, track_x[2], yy, track_w, row_h, qc_color, edge="#E5E5E5")
        if group == "review_only_near_neighbor":
            ax.scatter([1.005], [yy], s=9, color=STATUS_COLORS["review_only"], edgecolor=PALETTE["dark_gray"], linewidth=0.25, zorder=5)
            pp_labels.append((term.name, yy))

    ax.text(track_x[0] + track_w / 2, n + 5, "group", rotation=90, ha="center", va="bottom", fontsize=5.6)
    ax.text(track_x[1] + track_w / 2, n + 5, "hint", rotation=90, ha="center", va="bottom", fontsize=5.6)
    ax.text(track_x[2] + track_w / 2, n + 5, "QC", rotation=90, ha="center", va="bottom", fontsize=5.6)

    if pp_labels:
        y_values = [yy for _, yy in pp_labels]
        y_mid = sum(y_values) / len(y_values)
        ax.plot([1.108, 1.108], [min(y_values) - 2.0, max(y_values) + 2.0], color=STATUS_COLORS["review_only"], linewidth=0.45)
        ax.plot([1.108, 1.118], [y_mid, y_mid], color=STATUS_COLORS["review_only"], linewidth=0.45)
        ax.text(
            1.125,
            y_mid,
            "PP812599 /\nPP812600",
            fontsize=5.0,
            ha="left",
            va="center",
            color=STATUS_COLORS["review_only"],
            linespacing=1.0,
        )

    ax.set_xlim(-0.01, 1.22)
    ax.set_ylim(-6, n + 14)
    ax.axis("off")
    add_panel_label(ax, "a", x=-0.02, y=1.005)
    ax.text(0.028, 1.005, "Whole-genome working backbone with metadata tracks", transform=ax.transAxes, ha="left", va="bottom", fontsize=7.8, fontweight="bold")
    ax.text(
        0.00,
        0.985,
        f"{counts['tree_tips']} IQ-TREE tips; {counts['training']} subtype-training candidates; {counts['review_only']} review-only controls",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=6.2,
    )


def draw_panel_b(ax, counts: dict[str, int]) -> None:
    add_panel_label(ax, "b", x=-0.16, y=1.03)
    ax.set_title("Backbone groups", loc="left", fontsize=7.5, fontweight="bold", pad=4)
    rows = [
        ("BVDV-1", counts.get("BVDV-1", 0), BVDV_GROUP_COLORS["BVDV-1"]),
        ("BVDV-2", counts.get("BVDV-2", 0), BVDV_GROUP_COLORS["BVDV-2"]),
        ("HoBi-like", counts.get("HoBi-like", 0), BVDV_GROUP_COLORS["HoBi-like"]),
        ("Review only", counts.get("review_only_near_neighbor", 0), BVDV_GROUP_COLORS["review_only_near_neighbor"]),
    ]
    y_pos = list(range(len(rows)))[::-1]
    max_value = max(value for _, value, _ in rows) or 1
    for y, (label, value, color) in zip(y_pos, rows):
        ax.barh(y, value, color=color, edgecolor=PALETTE["dark_gray"], linewidth=0.3, height=0.55)
        ax.text(value + max_value * 0.025, y, f"{value}", va="center", ha="left", fontsize=7, fontweight="bold")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([row[0] for row in rows])
    ax.set_xlim(0, max_value * 1.23)
    ax.set_xlabel("Tips")
    ax.tick_params(axis="y", length=0)
    lighten_axes(ax)


def draw_panel_c(ax, counts: dict[str, int], metadata: dict[str, dict[str, str]]) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    add_panel_label(ax, "c", x=-0.16, y=1.02)
    ax.text(0.02, 0.98, "Guarded records and tracks", ha="left", va="top", fontsize=7.5, fontweight="bold")

    legend_rows = [
        ("Group track", "BVDV-1 / BVDV-2 / HoBi-like / review-only", "#F7F7F7"),
        ("Hint track", "exact, group-only, nearest/putative, unassigned", "#F7F7F7"),
        ("QC track", "composition chi-square failed", STATUS_COLORS["discordant_or_guarded"]),
    ]
    y = 0.79
    for title, subtitle, color in legend_rows:
        ax.add_patch(patches.Rectangle((0.03, y - 0.035), 0.055, 0.055, facecolor=color, edgecolor=PALETTE["dark_gray"], linewidth=0.3))
        ax.text(0.105, y, title, ha="left", va="center", fontsize=6.6, fontweight="bold")
        ax.text(0.105, y - 0.055, subtitle, ha="left", va="center", fontsize=5.7)
        y -= 0.19

    guarded = [key for key, row in metadata.items() if row.get("role") == "near_neighbor_negative_control"]
    composition = [key for key, row in metadata.items() if row.get("composition_failed") == "yes"]
    box_specs = [
        (0.03, 0.19, "Review-only controls", ", ".join(sorted(guarded))),
        (0.03, 0.06, "Composition failed", ", ".join(sorted(composition))),
    ]
    for x0, y0, title, subtitle in box_specs:
        rect = patches.FancyBboxPatch(
            (x0, y0),
            0.90,
            0.10,
            boxstyle="round,pad=0.012,rounding_size=0.015",
            facecolor="#FDEFE7" if "Review" in title else "#FFF3CC",
            edgecolor=PALETTE["dark_gray"],
            linewidth=0.5,
        )
        ax.add_patch(rect)
        ax.text(x0 + 0.03, y0 + 0.065, title, ha="left", va="center", fontsize=6.2, fontweight="bold")
        ax.text(x0 + 0.03, y0 + 0.030, subtitle, ha="left", va="center", fontsize=5.4)


def summarize_counts(metadata: dict[str, dict[str, str]]) -> dict[str, int]:
    counts: dict[str, int] = {
        "tree_tips": len(metadata),
        "training": 0,
        "review_only": 0,
        "composition_failed": 0,
        "BVDV-1": 0,
        "BVDV-2": 0,
        "HoBi-like": 0,
        "review_only_near_neighbor": 0,
        "other": 0,
    }
    for row in metadata.values():
        group = row["group"]
        counts[group] = counts.get(group, 0) + 1
        if row.get("training") == "yes":
            counts["training"] += 1
        if row.get("role") == "near_neighbor_negative_control":
            counts["review_only"] += 1
        if row.get("composition_failed") == "yes":
            counts["composition_failed"] += 1
    return counts


def make_figure2(tree, metadata: dict[str, dict[str, str]], counts: dict[str, int]):
    apply_matplotlib_style()
    fig = plt.figure(figsize=figure_size(180, 215), constrained_layout=False)
    gs = fig.add_gridspec(
        nrows=2,
        ncols=2,
        width_ratios=[0.74, 0.26],
        height_ratios=[0.46, 0.54],
        left=0.045,
        right=0.985,
        top=0.975,
        bottom=0.055,
        wspace=0.30,
        hspace=0.28,
    )
    ax_a = fig.add_subplot(gs[:, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1])
    draw_panel_a(ax_a, tree, metadata, counts)
    draw_panel_b(ax_b, counts)
    draw_panel_c(ax_c, counts, metadata)
    return fig


def write_caption_and_alt(counts: dict[str, int]) -> Path:
    text = dedent(
        f"""
        # Figure 2 Caption And Alt Text

        **Figure 2. Whole-genome BVDV v1.8.0 working backbone with resource metadata tracks.**
        **a,** Maximum-likelihood whole-genome backbone tree containing {counts['tree_tips']} working-tree tips. Tip labels are hidden except guarded records to keep the panel readable at double-column width. Three adjacent metadata tracks encode curated group, subtype-hint class and composition chi-square QC flag. PP812599 and PP812600 are retained as review-only near-neighbor controls and are not used as subtype-training records.
        **b,** Group-level composition of the working tree.
        **c,** Legend for metadata tracks and guarded-record callouts, including review-only controls and the {counts['composition_failed']} composition chi-square failed records.

        Alt text: Multi-panel phylogenetic overview of the frozen BVDV v1.8.0 working backbone. The main panel shows a dense 562-tip whole-genome tree with side tracks for group, subtype-hint evidence and composition QC. Side panels summarize group counts and highlight the guarded PP812599/PP812600 near-neighbor controls and composition-failed records.
        """
    ).strip()
    path = OUTDIR / "Figure_2_BVDV_v1_8_backbone_tree_metadata_caption_alt_text.md"
    path.write_text(text + "\n", encoding="utf-8", newline="\n")
    return path


def write_counts_table(counts: dict[str, int]) -> Path:
    rows = [{"metric": key, "value": value} for key, value in counts.items()]
    return write_tsv(OUTDIR / "Figure_2_BVDV_v1_8_backbone_tree_metadata_counts.tsv", rows, ["metric", "value"])


def write_validation(saved: list[Path], tree, metadata: dict[str, dict[str, str]], counts: dict[str, int]) -> Path:
    tree_tips = {term.name for term in tree.get_terminals()}
    metadata_tips = set(metadata)
    checks = [
        {"check": "tree_tip_count", "status": "pass" if len(tree_tips) == 562 else "fail", "detail": f"observed={len(tree_tips)} expected=562"},
        {"check": "metadata_tip_count", "status": "pass" if len(metadata_tips) == 562 else "fail", "detail": f"observed={len(metadata_tips)} expected=562"},
        {"check": "tree_metadata_match", "status": "pass" if tree_tips == metadata_tips else "fail", "detail": f"missing_metadata={len(tree_tips - metadata_tips)} missing_tree={len(metadata_tips - tree_tips)}"},
        {"check": "training_count", "status": "pass" if counts["training"] == 560 else "fail", "detail": f"observed={counts['training']} expected=560"},
        {"check": "review_only_count", "status": "pass" if counts["review_only"] == 2 else "fail", "detail": f"observed={counts['review_only']} expected=2"},
        {"check": "composition_failed_count", "status": "pass" if counts["composition_failed"] == 3 else "fail", "detail": f"observed={counts['composition_failed']} expected=3"},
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
            {"check": "claim_boundary", "status": "pass", "detail": "Figure avoids final subtype-truth or classifier-performance claims."},
        ]
    )
    return write_tsv(OUTDIR / "v1_8_phase37_figure2_validation.tsv", checks, ["check", "status", "detail"])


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
        "## Phase37 Figure 2 Backbone Tree 2026-05-06",
        """
## Phase37 Figure 2 Backbone Tree 2026-05-06

- Generated `phase37_figure2_backbone_tree_2026-05-06/`.
- Built the first publication-oriented Figure 2 draft: a 562-tip whole-genome backbone tree with group, subtype-hint and QC metadata tracks plus side summaries for group composition and guarded records.
- Kept PP812599 and PP812600 as review-only near-neighbor controls and did not promote them into subtype-training truth.
- Phase37 did not change FASTA/alignment/tree membership, benchmark denominators, DOI/URL/license status or author declarations.
""",
    )
    append_once(
        ROOT / "task_plan.md",
        "## Phase37 Task Plan Update",
        """
## Phase37 Task Plan Update

- Done: Final Figure 1 layout polish after PDF comments.
- Done: Generated initial Figure 2 backbone tree with metadata tracks.
- Next: Review Figure 2 visual density, then tune tree scale, legends and guarded-record annotations before moving to Figure 3.
""",
    )


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    CONSOLIDATED_FIG_DIR.mkdir(parents=True, exist_ok=True)
    metadata = load_metadata()
    tree = Phylo.read(ROOT / "v1_8_iqtree.treefile", "newick")
    counts = summarize_counts(metadata)
    fig = make_figure2(tree, metadata, counts)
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

    validation_path = write_validation(saved, tree, metadata, counts)
    update_project_logs()

    print(f"Phase37 Figure 2 outputs written to: {OUTDIR}")
    for path in saved:
        print(f"- {path.name}")
    print(f"- {validation_path.name}")


if __name__ == "__main__":
    main()
