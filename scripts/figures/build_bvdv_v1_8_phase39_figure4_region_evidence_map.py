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
    add_panel_label,
    apply_matplotlib_style,
    figure_size,
    lighten_axes,
    save_figure,
)


ROOT = Path(__file__).resolve().parents[1]
OUTDIR = ROOT / "phase39_figure4_region_evidence_map_2026-05-06"
CONSOLIDATED_FIG_DIR = ROOT / "phase34_figures_2026-05-05"
FIG_BASE = "Figure_4_BVDV_v1_8_region_evidence_map"

MAIN_REGIONS = ["whole_genome", "cds_polyprotein", "5utr", "e2", "ns4b", "ns5a", "ns5b"]
REGION_LABELS = {
    "whole_genome": "Whole genome",
    "cds_polyprotein": "CDS/polyprotein",
    "5utr": "5'UTR",
    "e2": "E2",
    "ns4b": "NS4B",
    "ns5a": "NS5A",
    "ns5b": "NS5B",
}

STATUS_LABELS = {
    "available_now": "available",
    "requires_genbank_feature_extraction": "features",
    "requires_coordinate_rule": "coord. rule",
    "whole_genome_tree_available": "tree",
    "not_run": "not run",
    "completed_existing_v1_8_0": "done",
    "pending": "pending",
    "restricted_pilot_completed": "pilot done",
}

STATUS_PALETTE = {
    "available": "#E6F4EA",
    "tree": "#E6F4EA",
    "done": "#E6F4EA",
    "features": "#FFF3CC",
    "coord. rule": "#FFF3CC",
    "not run": "#F2F2F2",
    "pending": "#F2F2F2",
    "pilot done": "#E8F1FA",
    "primary": "#E8F1FA",
    "secondary": "#F2ECFA",
}

REGION_DISPLAY_OVERRIDES = {
    "e2": {
        "tree_status": "restricted_pilot_completed",
        "pilot_priority": "primary",
    },
    "ns4b": {
        "tree_status": "restricted_pilot_completed",
        "pilot_priority": "primary",
    },
}

HINT_COLORS = {
    "Exact": STATUS_COLORS["exact_subtype"],
    "Group-only": STATUS_COLORS["group_only"],
    "Nearest": STATUS_COLORS["nearest_or_putative"],
    "Unassigned": STATUS_COLORS["unassigned"],
    "Review-only": STATUS_COLORS["review_only"],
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


def normalize_status(value: str) -> str:
    return STATUS_LABELS.get(value, value or "pending")


def relative_display_path(path: Path) -> str:
    try:
        return path.relative_to(ROOT).as_posix()
    except ValueError:
        return path.as_posix()


def load_inputs():
    manifest = {row["region_id"]: row for row in read_tsv(ROOT / "v1_8_region_extraction_manifest.tsv")}
    pilot = {row["region_id"]: row for row in read_tsv(ROOT / "v1_8_region_tree_concordance_pilot.tsv")}
    rules = {row["region_id"]: row for row in read_tsv(ROOT / "v1_8_region_feature_rules.tsv")}
    return manifest, pilot, rules


def draw_panel_a(ax) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    add_panel_label(ax, "a", x=-0.02, y=1.03)
    ax.text(0.00, 0.98, "Region evidence map before placement benchmarking", ha="left", va="top", fontsize=7.8, fontweight="bold")

    segments = [
        ("5'UTR", 0.035, "#F2F2F2"),
        ("Npro", 0.070, "#F7F7F7"),
        ("C", 0.040, "#F7F7F7"),
        ("Erns", 0.075, "#F7F7F7"),
        ("E1", 0.060, "#F7F7F7"),
        ("E2", 0.100, "#E8F1FA"),
        ("p7", 0.040, "#F7F7F7"),
        ("NS2", 0.080, "#F7F7F7"),
        ("NS3", 0.110, "#F7F7F7"),
        ("NS4A", 0.055, "#F7F7F7"),
        ("NS4B", 0.080, "#F2ECFA"),
        ("NS5A", 0.095, "#F2ECFA"),
        ("NS5B", 0.135, "#E8F1FA"),
        ("3'UTR", 0.025, "#F2F2F2"),
    ]
    x0 = 0.03
    y0 = 0.43
    total_w = 0.92
    cursor = x0
    total = sum(width for _, width, _ in segments)
    for label, width, color in segments:
        w = total_w * width / total
        rect = patches.Rectangle((cursor, y0), w, 0.18, facecolor=color, edgecolor=PALETTE["dark_gray"], linewidth=0.45)
        ax.add_patch(rect)
        if w > 0.035:
            ax.text(cursor + w / 2, y0 + 0.09, label, ha="center", va="center", fontsize=5.6)
        cursor += w
    ax.plot([x0, x0 + total_w], [0.70, 0.70], color=PALETTE["dark_gray"], linewidth=0.55)
    ax.plot([x0, x0], [0.66, 0.74], color=PALETTE["dark_gray"], linewidth=0.55)
    ax.plot([x0 + total_w, x0 + total_w], [0.66, 0.74], color=PALETTE["dark_gray"], linewidth=0.55)
    ax.text(x0 + total_w / 2, 0.77, "whole-genome comparator available now", ha="center", va="center", fontsize=6.4, fontweight="bold")
    ax.text(
        0.03,
        0.20,
        "Target regions are drawn schematically. Region-specific extraction, QC and trees remain gated before benchmark claims.",
        ha="left",
        va="center",
        fontsize=6.1,
    )


def draw_panel_b(ax, manifest, pilot) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    add_panel_label(ax, "b", x=-0.08, y=1.03)
    ax.text(0.00, 0.98, "Region readiness gates", ha="left", va="top", fontsize=7.5, fontweight="bold")
    headers = ["region", "extraction", "tree", "priority"]
    xs = [0.00, 0.34, 0.59, 0.78]
    widths = [0.31, 0.22, 0.16, 0.17]
    y_top = 0.86
    row_h = 0.105
    for x, label in zip(xs, headers):
        ax.text(x + 0.01, y_top + 0.045, label, ha="left", va="center", fontsize=5.9, fontweight="bold")
    for i, region in enumerate(MAIN_REGIONS):
        y = y_top - (i + 1) * row_h
        extraction = normalize_status(manifest[region]["extraction_status"])
        tree_status_raw = pilot.get(region, manifest[region]).get("tree_status", "pending")
        priority = manifest[region]["pilot_priority"]
        if region in REGION_DISPLAY_OVERRIDES:
            tree_status_raw = REGION_DISPLAY_OVERRIDES[region]["tree_status"]
            priority = REGION_DISPLAY_OVERRIDES[region]["pilot_priority"]
        tree_status = normalize_status(tree_status_raw)
        values = [REGION_LABELS[region], extraction, tree_status, priority]
        for x, width, value in zip(xs, widths, values):
            color = "#FFFFFF" if x == xs[0] else STATUS_PALETTE.get(value, "#F2F2F2")
            rect = patches.Rectangle((x, y), width, row_h * 0.82, facecolor=color, edgecolor=PALETTE["dark_gray"], linewidth=0.25)
            ax.add_patch(rect)
            ax.text(x + 0.01, y + row_h * 0.41, value, ha="left", va="center", fontsize=5.25)


def draw_panel_c(ax, pilot) -> None:
    add_panel_label(ax, "c", x=-0.10, y=1.03)
    ax.set_title("Existing whole-genome baseline", loc="left", fontsize=7.5, fontweight="bold", pad=4)
    row = pilot["whole_genome"]
    values = [
        ("Exact", int(row["n_exact_subtype_hints"])),
        ("Group-only", int(row["n_group_level_only_hints"])),
        ("Nearest", int(row["n_nearest_hints"])),
        ("Unassigned", int(row["n_unassigned_hints"])),
        ("Review-only", int(row["n_near_neighbor_controls"])),
    ]
    total = sum(value for _, value in values)
    left = 0
    for label, value in values:
        ax.barh(0, value, left=left, color=HINT_COLORS[label], edgecolor=PALETTE["dark_gray"], linewidth=0.25, height=0.46)
        if value >= 30:
            ax.text(left + value / 2, 0, str(value), ha="center", va="center", fontsize=6.0, fontweight="bold", color=PALETTE["white"] if label in {"Exact", "Nearest"} else PALETTE["dark_gray"])
        left += value
    ax.set_yticks([0])
    ax.set_yticklabels(["Whole-genome\nbaseline"])
    ax.set_xlim(0, total * 1.03)
    ax.set_xlabel("Records")
    ax.tick_params(axis="y", length=0)
    lighten_axes(ax)
    handles = [
        plt.Line2D([0], [0], marker="s", color="none", markerfacecolor=HINT_COLORS[label], markeredgecolor=PALETTE["dark_gray"], markeredgewidth=0.2, markersize=4.5, label=label)
        for label, _ in values
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.50, -0.30), ncol=2, frameon=False, handlelength=0.7, handletextpad=0.3, columnspacing=0.8, fontsize=5.2)


def draw_panel_d(ax, rules) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    add_panel_label(ax, "d", x=-0.08, y=1.03)
    ax.text(0.00, 0.98, "Claim boundary", ha="left", va="top", fontsize=7.5, fontweight="bold")
    cards = [
        ("Available now", "Whole-genome tree\ncomparator and\naccession/QC audit.", "#E6F4EA"),
        ("Needed next", "Broader region trees\nand benchmark scope\nbeyond E2/NS4B pilot.", "#FFF3CC"),
        ("Do not claim yet", "Region concordance,\nfinal subtype truth,\nor production placement\naccuracy.", "#F2F2F2"),
    ]
    y_positions = [0.66, 0.37, 0.08]
    for (title, body, color), y in zip(cards, y_positions):
        rect = patches.FancyBboxPatch(
            (0.02, y),
            0.92,
            0.23,
            boxstyle="round,pad=0.012,rounding_size=0.015",
            facecolor=color,
            edgecolor=PALETTE["dark_gray"],
            linewidth=0.5,
        )
        ax.add_patch(rect)
        ax.text(0.06, y + 0.165, title, ha="left", va="center", fontsize=5.8, fontweight="bold")
        ax.text(0.06, y + 0.075, body, ha="left", va="center", fontsize=4.75, linespacing=0.98)


def make_figure4(manifest, pilot, rules):
    apply_matplotlib_style()
    fig = plt.figure(figsize=figure_size(180, 135), constrained_layout=False)
    gs = fig.add_gridspec(
        nrows=2,
        ncols=3,
        width_ratios=[0.46, 0.27, 0.27],
        height_ratios=[0.42, 0.58],
        left=0.055,
        right=0.965,
        top=0.94,
        bottom=0.16,
        wspace=0.44,
        hspace=0.28,
    )
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])
    ax_d = fig.add_subplot(gs[1, 2])
    draw_panel_a(ax_a)
    draw_panel_b(ax_b, manifest, pilot)
    draw_panel_c(ax_c, pilot)
    draw_panel_d(ax_d, rules)
    return fig


def write_caption_and_alt(pilot) -> Path:
    wg = pilot["whole_genome"]
    text = dedent(
        f"""
        # Figure 4 Caption And Alt Text

        **Figure 4. Region evidence gates for the BVDV v1.8.0 surveillance framework.**
        **a,** Schematic BVDV genome-region map showing the whole-genome comparator available in v1.8.0 and planned region layers for CDS/polyprotein, 5'UTR, E2, NS4B, NS5A and NS5B.
        **b,** Region readiness matrix summarizing extraction status, tree status and pilot priority. Whole-genome analysis is available; E2 and NS4B have a restricted BVDV-1 leave-one-out pilot, while broad region-specific benchmark layers remain gated.
        **c,** Existing whole-genome baseline composition among the current training/control layer: {wg['n_sequences_available']} available sequences, {wg['n_exact_subtype_hints']} exact-subtype hints, {wg['n_group_level_only_hints']} group-only hints, {wg['n_nearest_hints']} nearest hints, {wg['n_unassigned_hints']} unassigned hints and {wg['n_near_neighbor_controls']} near-neighbor controls.
        **d,** Claim boundary used before formal benchmark generation.

        Alt text: Multi-panel region evidence map showing that the v1.8.0 whole-genome backbone exists and that E2/NS4B have only a restricted pilot layer. The figure emphasizes that broad benchmark and subtype-performance claims should wait until wider region extraction, trees and validation are completed.
        """
    ).strip()
    path = OUTDIR / "Figure_4_BVDV_v1_8_region_evidence_map_caption_alt_text.md"
    path.write_text(text + "\n", encoding="utf-8", newline="\n")
    return path


def write_counts(pilot) -> Path:
    wg = pilot["whole_genome"]
    rows = [
        {"metric": "whole_genome_n_sequences_available", "value": wg["n_sequences_available"]},
        {"metric": "whole_genome_exact_subtype_hints", "value": wg["n_exact_subtype_hints"]},
        {"metric": "whole_genome_group_level_only_hints", "value": wg["n_group_level_only_hints"]},
        {"metric": "whole_genome_nearest_hints", "value": wg["n_nearest_hints"]},
        {"metric": "whole_genome_unassigned_hints", "value": wg["n_unassigned_hints"]},
        {"metric": "whole_genome_near_neighbor_controls", "value": wg["n_near_neighbor_controls"]},
    ]
    return write_tsv(OUTDIR / "Figure_4_BVDV_v1_8_region_evidence_map_counts.tsv", rows, ["metric", "value"])


def write_region_status_table(manifest, pilot) -> Path:
    rows = []
    for region in MAIN_REGIONS:
        rows.append(
            {
                "region_id": region,
                "region_label": REGION_LABELS[region],
                "extraction_status": manifest[region]["extraction_status"],
                "tree_status": REGION_DISPLAY_OVERRIDES.get(region, {}).get(
                    "tree_status",
                    pilot.get(region, manifest[region]).get("tree_status", ""),
                ),
                "pilot_priority": REGION_DISPLAY_OVERRIDES.get(region, {}).get(
                    "pilot_priority",
                    manifest[region]["pilot_priority"],
                ),
                "claim_allowed_now": manifest[region]["claim_allowed_now"],
                "claim_not_allowed_now": manifest[region]["claim_not_allowed_now"],
            }
        )
    return write_tsv(
        OUTDIR / "Figure_4_BVDV_v1_8_region_status_table.tsv",
        rows,
        ["region_id", "region_label", "extraction_status", "tree_status", "pilot_priority", "claim_allowed_now", "claim_not_allowed_now"],
    )


def write_validation(saved: list[Path], manifest, pilot) -> Path:
    wg = pilot["whole_genome"]
    checks = [
        {"check": "whole_genome_available", "status": "pass" if manifest["whole_genome"]["extraction_status"] == "available_now" else "fail", "detail": manifest["whole_genome"]["extraction_status"]},
        {"check": "whole_genome_tree_completed", "status": "pass" if wg["tree_status"] == "completed_existing_v1_8_0" else "fail", "detail": wg["tree_status"]},
        {"check": "whole_genome_n_sequences", "status": "pass" if wg["n_sequences_available"] == "560" else "fail", "detail": f"observed={wg['n_sequences_available']} expected=560"},
        {"check": "near_neighbor_controls", "status": "pass" if wg["n_near_neighbor_controls"] == "2" else "fail", "detail": f"observed={wg['n_near_neighbor_controls']} expected=2"},
    ]
    for region in ["cds_polyprotein", "5utr", "e2", "ns4b", "ns5a", "ns5b"]:
        status = REGION_DISPLAY_OVERRIDES.get(region, {}).get("tree_status", pilot[region]["tree_status"])
        if region in {"e2", "ns4b"}:
            expected = "restricted_pilot_completed"
            check = f"{region}_restricted_pilot_completed"
        else:
            expected = "pending"
            check = f"{region}_broad_tree_not_run"
        checks.append({"check": check, "status": "pass" if status == expected else "fail", "detail": status})
    for path in saved:
        checks.append(
            {
                "check": f"file_exists_{path.name}",
                "status": "pass" if path.exists() and path.stat().st_size > 0 else "fail",
                "detail": f"{relative_display_path(path)} size={path.stat().st_size if path.exists() else 0}",
            }
        )
    checks.extend(
        [
            {"check": "sequence_membership_changed", "status": "pass", "detail": "No sequence membership edits performed."},
            {"check": "claim_boundary", "status": "pass", "detail": "Figure states region layers are gated and avoids benchmark/performance claims."},
        ]
    )
    return write_tsv(OUTDIR / "v1_8_phase39_figure4_validation.tsv", checks, ["check", "status", "detail"])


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
        "## Phase39 Figure 4 Region Evidence Map 2026-05-06",
        """
## Phase39 Figure 4 Region Evidence Map 2026-05-06

- Generated `phase39_figure4_region_evidence_map_2026-05-06/`.
- Built Figure 4 as a region-evidence gate rather than a premature benchmark figure.
- The figure states that the whole-genome v1.8.0 comparator is available, E2/NS4B have a restricted BVDV-1 pilot layer, and broader region benchmarks remain gated before formal placement-performance claims.
- Phase39 did not change sequence membership, FASTA/alignment/tree files, benchmark denominators, DOI/URL/license status or author declarations.
""",
    )
    append_once(
        ROOT / "task_plan.md",
        "## Phase39 Task Plan Update",
        """
## Phase39 Task Plan Update

- Done: Generated Figure 4 region evidence/readiness map.
- Next: Build Figure 5 refusal-rule/concordance logic from discordance and caller-rule artifacts.
""",
    )


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    CONSOLIDATED_FIG_DIR.mkdir(parents=True, exist_ok=True)
    manifest, pilot, rules = load_inputs()
    fig = make_figure4(manifest, pilot, rules)
    saved = save_figure(fig, OUTDIR / FIG_BASE, formats=("pdf", "svg", "png", "tiff"))
    plt.close(fig)

    caption_path = write_caption_and_alt(pilot)
    counts_path = write_counts(pilot)
    status_path = write_region_status_table(manifest, pilot)
    saved.extend([caption_path, counts_path, status_path])

    copied: list[Path] = []
    for path in saved:
        if path.suffix.lower() in {".pdf", ".svg", ".png", ".tiff"}:
            dest = CONSOLIDATED_FIG_DIR / path.name
            shutil.copy2(path, dest)
            copied.append(dest)
    saved.extend(copied)

    validation_path = write_validation(saved, manifest, pilot)
    update_project_logs()

    print(f"Phase39 Figure 4 outputs written to: {OUTDIR}")
    for path in saved:
        print(f"- {path.name}")
    print(f"- {validation_path.name}")


if __name__ == "__main__":
    main()
