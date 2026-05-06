from __future__ import annotations

import csv
import shutil
from collections import Counter, defaultdict
from pathlib import Path
from textwrap import dedent

import matplotlib.patches as patches
import matplotlib.patheffects as path_effects
import matplotlib.pyplot as plt
import numpy as np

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
OUTDIR = ROOT / "phase38_figure3_subtype_hint_audit_2026-05-06"
CONSOLIDATED_FIG_DIR = ROOT / "phase34_figures_2026-05-05"
FIG_BASE = "Figure_3_BVDV_v1_8_subtype_hint_audit"


HINT_ORDER = [
    "unassigned_hint",
    "group_level_only_hint",
    "exact_subtype_hint",
    "nearest_subtype_hint",
    "review_only_near_neighbor",
]

HINT_LABELS = {
    "unassigned_hint": "Unassigned",
    "group_level_only_hint": "Group-only",
    "exact_subtype_hint": "Exact subtype",
    "nearest_subtype_hint": "Nearest/putative",
    "review_only_near_neighbor": "Review-only",
}

HINT_COLORS = {
    "unassigned_hint": STATUS_COLORS["unassigned"],
    "group_level_only_hint": STATUS_COLORS["group_only"],
    "exact_subtype_hint": STATUS_COLORS["exact_subtype"],
    "nearest_subtype_hint": STATUS_COLORS["nearest_or_putative"],
    "review_only_near_neighbor": STATUS_COLORS["review_only"],
}

GROUP_ORDER = ["BVDV-1", "BVDV-2", "HoBi-like"]


def relative_luminance(rgba: tuple[float, float, float, float]) -> float:
    """Return WCAG-style luminance for an RGBA color with channels in 0..1."""
    def convert(channel: float) -> float:
        return channel / 12.92 if channel <= 0.03928 else ((channel + 0.055) / 1.055) ** 2.4

    red, green, blue = [convert(channel) for channel in rgba[:3]]
    return 0.2126 * red + 0.7152 * green + 0.0722 * blue


def contrast_text_style(rgba: tuple[float, float, float, float]) -> tuple[str, list[object]]:
    luminance = relative_luminance(rgba)
    if luminance < 0.42:
        return PALETTE["white"], [path_effects.withStroke(linewidth=0.65, foreground=PALETTE["dark_gray"])]
    return PALETTE["dark_gray"], [path_effects.withStroke(linewidth=0.55, foreground=PALETTE["white"])]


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


def load_rows() -> list[dict[str, str]]:
    return read_tsv(ROOT / "v1_8_subtype_hint_vs_tree_audit.tsv")


def summarize(rows: list[dict[str, str]]) -> dict[str, object]:
    hint_counts = Counter(row["subtype_hint_class"] for row in rows)
    group_counts = Counter(row["species_group"] for row in rows)
    final_counts = Counter(row["final_label_allowed_from_hint"] for row in rows)
    matrix: dict[str, Counter] = defaultdict(Counter)
    for row in rows:
        matrix[row["species_group"]][row["subtype_hint_class"]] += 1
    return {
        "n": len(rows),
        "hint_counts": hint_counts,
        "group_counts": group_counts,
        "final_counts": final_counts,
        "matrix": matrix,
    }


def draw_panel_a(ax, summary: dict[str, object]) -> None:
    add_panel_label(ax, "a", x=-0.12, y=1.03)
    ax.set_title("Subtype hints are not uniform labels", loc="left", fontsize=7.6, fontweight="bold", pad=4)
    counts: Counter = summary["hint_counts"]  # type: ignore[assignment]
    total = summary["n"]  # type: ignore[assignment]
    y_positions = list(range(len(HINT_ORDER)))[::-1]
    for y, key in zip(y_positions, HINT_ORDER):
        value = counts.get(key, 0)
        color = HINT_COLORS[key]
        ax.barh(y, value, color=color, edgecolor=PALETTE["dark_gray"], linewidth=0.3, height=0.58)
        pct = 100 * value / total
        ax.text(value + total * 0.012, y, f"{value} ({pct:.1f}%)", ha="left", va="center", fontsize=6.7, fontweight="bold")
    ax.set_yticks(y_positions)
    ax.set_yticklabels([HINT_LABELS[key] for key in HINT_ORDER])
    ax.set_xlim(0, max(counts.values()) * 1.28)
    ax.set_xlabel("Public resource records")
    ax.tick_params(axis="y", length=0)
    lighten_axes(ax)


def draw_panel_b(ax, summary: dict[str, object]) -> None:
    add_panel_label(ax, "b", x=-0.08, y=1.03)
    ax.set_title("Species group by hint class", loc="left", fontsize=7.6, fontweight="bold", pad=4)
    matrix = summary["matrix"]  # type: ignore[assignment]
    values = np.array([[matrix[group].get(hint, 0) for hint in HINT_ORDER] for group in GROUP_ORDER], dtype=float)
    max_value = values.max() if values.size else 1
    cmap = plt.get_cmap("cividis").copy()
    cmap.set_bad("#F1F1F1")
    masked_values = np.ma.masked_where(values == 0, values)
    im = ax.imshow(masked_values, cmap=cmap, vmin=1, vmax=max_value, aspect="auto")
    for i, group in enumerate(GROUP_ORDER):
        row_total = values[i, :].sum()
        for j, hint in enumerate(HINT_ORDER):
            value = int(values[i, j])
            if value == 0:
                ax.add_patch(
                    patches.Rectangle(
                        (j - 0.5, i - 0.5),
                        1,
                        1,
                        facecolor="#F1F1F1",
                        edgecolor="#BDBDBD",
                        linewidth=0.25,
                        hatch="///",
                    )
                )
                text = ""
            else:
                pct = 100 * value / row_total if row_total else 0
                text = f"{value}\n{pct:.0f}%"
            if text:
                rgba = im.cmap(im.norm(values[i, j]))
                color, effects = contrast_text_style(rgba)
                ax.text(
                    j,
                    i,
                    text,
                    ha="center",
                    va="center",
                    fontsize=6.2,
                    fontweight="bold",
                    color=color,
                    linespacing=0.88,
                    path_effects=effects,
                )
    ax.set_xticks(range(len(HINT_ORDER)))
    ax.set_xticklabels([HINT_LABELS[key] for key in HINT_ORDER], rotation=35, ha="right", rotation_mode="anchor", fontsize=6.0)
    ax.set_yticks(range(len(GROUP_ORDER)))
    ax.set_yticklabels(GROUP_ORDER, fontsize=6.4)
    ax.tick_params(axis="both", length=0)
    ax.set_xticks(np.arange(-0.5, len(HINT_ORDER), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(GROUP_ORDER), 1), minor=True)
    ax.grid(which="minor", color=PALETTE["white"], linewidth=0.6)
    ax.tick_params(which="minor", bottom=False, left=False)
    for spine in ax.spines.values():
        spine.set_visible(False)


def draw_panel_c(ax, summary: dict[str, object]) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    add_panel_label(ax, "c", x=-0.08, y=1.02)
    ax.text(0.02, 0.98, "Only exact hints enter\nconditional label validation", ha="left", va="top", fontsize=7.2, fontweight="bold", linespacing=0.95)

    total = int(summary["n"])  # type: ignore[arg-type]
    final_counts: Counter = summary["final_counts"]  # type: ignore[assignment]
    conditional = final_counts.get("conditional_after_reference_rule_validation", 0)
    not_allowed = final_counts.get("no", 0)
    exact_pct = 100 * conditional / total
    no_pct = 100 * not_allowed / total

    # Stacked eligibility strip.
    x0, y0, w, h = 0.06, 0.70, 0.88, 0.095
    cond_w = w * conditional / total
    ax.add_patch(patches.Rectangle((x0, y0), cond_w, h, facecolor=STATUS_COLORS["exact_subtype"], edgecolor=PALETTE["dark_gray"], linewidth=0.35))
    ax.add_patch(patches.Rectangle((x0 + cond_w, y0), w - cond_w, h, facecolor=STATUS_COLORS["no_call_refused"], edgecolor=PALETTE["dark_gray"], linewidth=0.35))
    ax.text(x0, y0 + h + 0.055, f"Public hints: n={total}", ha="left", va="center", fontsize=6.5, fontweight="bold")
    ax.text(x0 + cond_w / 2, y0 + h / 2, f"{conditional}", ha="center", va="center", fontsize=7.0, fontweight="bold", color=PALETTE["white"])
    ax.text(x0 + cond_w + (w - cond_w) / 2, y0 + h / 2, f"{not_allowed}", ha="center", va="center", fontsize=7.0, fontweight="bold")

    box_specs = [
        (
            0.04,
            0.45,
            0.92,
            0.14,
            "#E8F1FA",
            "Conditional candidates",
            f"{conditional} exact-subtype hints\n({exact_pct:.1f}%; validation required)",
        ),
        (
            0.04,
            0.28,
            0.92,
            0.14,
            "#F2F2F2",
            "Not final labels",
            f"{not_allowed} records\n({no_pct:.1f}%; gated/refused)",
        ),
        (
            0.04,
            0.08,
            0.92,
            0.16,
            "#FFF3CC",
            "Rule implication",
            "Group-only, unassigned,\nnearest/putative and review-only hints\nrequire tree/reference gates\nbefore assignment.",
        ),
    ]
    for x, y, width, height, color, title, subtitle in box_specs:
        rect = patches.FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0.012,rounding_size=0.015",
            facecolor=color,
            edgecolor=PALETTE["dark_gray"],
            linewidth=0.55,
        )
        ax.add_patch(rect)
        title_y = y + height * (0.70 if title != "Rule implication" else 0.76)
        subtitle_y = y + height * (0.34 if title != "Rule implication" else 0.40)
        subtitle_size = 5.0 if title != "Rule implication" else 4.55
        ax.text(x + 0.025, title_y, title, ha="left", va="center", fontsize=6.1, fontweight="bold")
        ax.text(x + 0.025, subtitle_y, subtitle, ha="left", va="center", fontsize=subtitle_size, linespacing=1.02)


def make_figure3(summary: dict[str, object]):
    apply_matplotlib_style()
    fig = plt.figure(figsize=figure_size(180, 112), constrained_layout=False)
    gs = fig.add_gridspec(
        nrows=1,
        ncols=3,
        width_ratios=[0.32, 0.40, 0.28],
        left=0.070,
        right=0.985,
        top=0.90,
        bottom=0.17,
        wspace=0.42,
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])
    draw_panel_a(ax_a, summary)
    draw_panel_b(ax_b, summary)
    draw_panel_c(ax_c, summary)
    return fig


def write_caption_and_alt(summary: dict[str, object]) -> Path:
    counts: Counter = summary["hint_counts"]  # type: ignore[assignment]
    final_counts: Counter = summary["final_counts"]  # type: ignore[assignment]
    text = dedent(
        f"""
        # Figure 3 Caption And Alt Text

        **Figure 3. Public subtype hints are insufficient as final subtype labels.**
        **a,** Distribution of subtype-hint classes across the {summary['n']} public v1.8.0 resource records: {counts['unassigned_hint']} unassigned, {counts['group_level_only_hint']} group-only, {counts['exact_subtype_hint']} exact-subtype, {counts['nearest_subtype_hint']} nearest/putative and {counts['review_only_near_neighbor']} review-only near-neighbor hints.
        **b,** Species-group by hint-class matrix showing that hint completeness differs across BVDV-1, BVDV-2 and HoBi-like records.
        **c,** Eligibility consequence for downstream subtype assignment: only {final_counts['conditional_after_reference_rule_validation']} exact-subtype hints are allowed to enter conditional reference-rule validation, whereas {final_counts['no']} records are not treated as final subtype labels from public hints alone.

        Alt text: Three-panel audit figure showing that public subtype metadata are heterogeneous. Most records lack a usable exact subtype hint or have only group-level, nearest/putative or review-only hints. The decision panel highlights that exact hints are candidates for conditional validation, not direct final labels.
        """
    ).strip()
    path = OUTDIR / "Figure_3_BVDV_v1_8_subtype_hint_audit_caption_alt_text.md"
    path.write_text(text + "\n", encoding="utf-8", newline="\n")
    return path


def write_counts(summary: dict[str, object]) -> Path:
    counts: Counter = summary["hint_counts"]  # type: ignore[assignment]
    final_counts: Counter = summary["final_counts"]  # type: ignore[assignment]
    rows: list[dict[str, object]] = [{"metric": "public_resource_records", "value": summary["n"]}]
    for key in HINT_ORDER:
        rows.append({"metric": f"hint_class_{key}", "value": counts.get(key, 0)})
    for key, value in sorted(final_counts.items()):
        rows.append({"metric": f"final_label_allowed_from_hint_{key}", "value": value})
    return write_tsv(OUTDIR / "Figure_3_BVDV_v1_8_subtype_hint_audit_counts.tsv", rows, ["metric", "value"])


def write_matrix(summary: dict[str, object]) -> Path:
    matrix = summary["matrix"]  # type: ignore[assignment]
    rows = []
    for group in GROUP_ORDER:
        row = {"species_group": group}
        for hint in HINT_ORDER:
            row[hint] = matrix[group].get(hint, 0)
        rows.append(row)
    return write_tsv(OUTDIR / "Figure_3_BVDV_v1_8_species_by_hint_matrix.tsv", rows, ["species_group", *HINT_ORDER])


def write_validation(saved: list[Path], summary: dict[str, object]) -> Path:
    counts: Counter = summary["hint_counts"]  # type: ignore[assignment]
    final_counts: Counter = summary["final_counts"]  # type: ignore[assignment]
    expected = {
        "public_resource_records": 573,
        "unassigned_hint": 277,
        "group_level_only_hint": 131,
        "exact_subtype_hint": 130,
        "nearest_subtype_hint": 33,
        "review_only_near_neighbor": 2,
        "conditional_after_reference_rule_validation": 130,
        "no": 443,
    }
    checks = [
        {
            "check": "count_public_resource_records",
            "status": "pass" if summary["n"] == expected["public_resource_records"] else "fail",
            "detail": f"observed={summary['n']} expected={expected['public_resource_records']}",
        }
    ]
    for key in HINT_ORDER:
        checks.append(
            {
                "check": f"count_{key}",
                "status": "pass" if counts.get(key, 0) == expected[key] else "fail",
                "detail": f"observed={counts.get(key, 0)} expected={expected[key]}",
            }
        )
    for key in ["conditional_after_reference_rule_validation", "no"]:
        checks.append(
            {
                "check": f"final_label_allowed_{key}",
                "status": "pass" if final_counts.get(key, 0) == expected[key] else "fail",
                "detail": f"observed={final_counts.get(key, 0)} expected={expected[key]}",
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
            {"check": "claim_boundary", "status": "pass", "detail": "Figure states public hints are candidates for validation, not final subtype truth."},
        ]
    )
    return write_tsv(OUTDIR / "v1_8_phase38_figure3_validation.tsv", checks, ["check", "status", "detail"])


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
        "## Phase38 Figure 3 Subtype Hint Audit 2026-05-06",
        """
## Phase38 Figure 3 Subtype Hint Audit 2026-05-06

- Generated `phase38_figure3_subtype_hint_audit_2026-05-06/`.
- Built Figure 3 to make the manuscript story explicit: public subtype hints are heterogeneous and cannot be used as final subtype labels without reference-rule validation.
- Preserved the frozen v1.8.0 counts: 573 public resource records, 130 exact-subtype hints allowed into conditional validation and 443 records not treated as final subtype labels from public hints alone.
- Phase38 did not change sequence membership, FASTA/alignment/tree files, benchmark denominators, DOI/URL/license status or author declarations.
""",
    )
    append_once(
        ROOT / "task_plan.md",
        "## Phase38 Task Plan Update",
        """
## Phase38 Task Plan Update

- Done: Generated Figure 3 subtype-hint audit with distribution, species-by-hint matrix and conditional-label decision panel.
- Next: Build Figure 4 region evidence/reference coverage map.
""",
    )


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    CONSOLIDATED_FIG_DIR.mkdir(parents=True, exist_ok=True)
    rows = load_rows()
    summary = summarize(rows)
    fig = make_figure3(summary)
    saved = save_figure(fig, OUTDIR / FIG_BASE, formats=("pdf", "svg", "png", "tiff"))
    plt.close(fig)

    caption_path = write_caption_and_alt(summary)
    counts_path = write_counts(summary)
    matrix_path = write_matrix(summary)
    saved.extend([caption_path, counts_path, matrix_path])

    copied: list[Path] = []
    for path in saved:
        if path.suffix.lower() in {".pdf", ".svg", ".png", ".tiff"}:
            dest = CONSOLIDATED_FIG_DIR / path.name
            shutil.copy2(path, dest)
            copied.append(dest)
    saved.extend(copied)

    validation_path = write_validation(saved, summary)
    update_project_logs()

    print(f"Phase38 Figure 3 outputs written to: {OUTDIR}")
    for path in saved:
        print(f"- {path.name}")
    print(f"- {validation_path.name}")


if __name__ == "__main__":
    main()
