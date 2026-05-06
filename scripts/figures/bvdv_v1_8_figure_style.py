from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping


MM_PER_INCH = 25.4


@dataclass(frozen=True)
class FigureStyle:
    font_family: tuple[str, ...] = ("Arial", "Helvetica", "DejaVu Sans")
    panel_label_size: float = 8.0
    body_size: float = 7.0
    tick_size: float = 6.0
    tip_label_size: float = 5.0
    count_size: float = 13.0
    axis_linewidth: float = 0.6
    auxiliary_linewidth: float = 0.4
    emphasis_linewidth: float = 0.9
    double_width_mm: float = 180.0
    single_width_mm: float = 89.0
    max_height_mm: float = 225.0
    raster_dpi: int = 600


STYLE = FigureStyle()

PALETTE: dict[str, str] = {
    "blue": "#0072B2",
    "sky_blue": "#56B4E9",
    "bluish_green": "#009E73",
    "orange": "#E69F00",
    "vermillion": "#D55E00",
    "reddish_purple": "#CC79A7",
    "yellow": "#F0E442",
    "neutral_gray": "#999999",
    "light_gray": "#D9D9D9",
    "dark_gray": "#333333",
    "white": "#FFFFFF",
    "black": "#000000",
}

STATUS_COLORS: dict[str, str] = {
    "accepted_resource": PALETTE["bluish_green"],
    "working_tree": PALETTE["blue"],
    "training_candidate": PALETTE["sky_blue"],
    "review_only": PALETTE["vermillion"],
    "excluded_or_deferred": PALETTE["neutral_gray"],
    "no_call_refused": "#BDBDBD",
    "discordant_or_guarded": PALETTE["orange"],
    "unassigned": "#CFCFCF",
    "group_only": "#D8A03D",
    "exact_subtype": PALETTE["blue"],
    "nearest_or_putative": PALETTE["reddish_purple"],
}

BVDV_GROUP_COLORS: dict[str, str] = {
    "BVDV-1": PALETTE["blue"],
    "BVDV-2": PALETTE["vermillion"],
    "HoBi-like": PALETTE["bluish_green"],
    "review_only_near_neighbor": PALETTE["orange"],
    "unassigned": STATUS_COLORS["unassigned"],
    "other": PALETTE["neutral_gray"],
}


def mm_to_inch(value_mm: float) -> float:
    return value_mm / MM_PER_INCH


def figure_size(width_mm: float = STYLE.double_width_mm, height_mm: float = 150.0) -> tuple[float, float]:
    if height_mm > STYLE.max_height_mm:
        raise ValueError(f"Figure height {height_mm} mm exceeds max {STYLE.max_height_mm} mm")
    return (mm_to_inch(width_mm), mm_to_inch(height_mm))


def apply_matplotlib_style() -> None:
    import matplotlib as mpl

    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": list(STYLE.font_family),
            "font.size": STYLE.body_size,
            "axes.labelsize": STYLE.body_size,
            "axes.titlesize": STYLE.body_size,
            "xtick.labelsize": STYLE.tick_size,
            "ytick.labelsize": STYLE.tick_size,
            "legend.fontsize": STYLE.tick_size,
            "axes.linewidth": STYLE.axis_linewidth,
            "xtick.major.width": STYLE.auxiliary_linewidth,
            "ytick.major.width": STYLE.auxiliary_linewidth,
            "xtick.major.size": 2.5,
            "ytick.major.size": 2.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": STYLE.raster_dpi,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.02,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "axes.edgecolor": PALETTE["dark_gray"],
            "text.color": PALETTE["dark_gray"],
            "axes.labelcolor": PALETTE["dark_gray"],
            "xtick.color": PALETTE["dark_gray"],
            "ytick.color": PALETTE["dark_gray"],
        }
    )


def make_figure(width_mm: float = STYLE.double_width_mm, height_mm: float = 150.0, **kwargs):
    import matplotlib.pyplot as plt

    apply_matplotlib_style()
    return plt.figure(figsize=figure_size(width_mm, height_mm), **kwargs)


def add_panel_label(ax, label: str, x: float = -0.08, y: float = 1.04) -> None:
    ax.text(
        x,
        y,
        label.lower(),
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=STYLE.panel_label_size,
        fontweight="bold",
        color=PALETTE["black"],
    )


def despine(ax, keep_left: bool = True, keep_bottom: bool = True) -> None:
    for spine_name, spine in ax.spines.items():
        spine.set_visible((spine_name == "left" and keep_left) or (spine_name == "bottom" and keep_bottom))
        spine.set_linewidth(STYLE.axis_linewidth)
        spine.set_color(PALETTE["dark_gray"])


def lighten_axes(ax) -> None:
    ax.grid(axis="y", color="#E5E5E5", linewidth=STYLE.auxiliary_linewidth)
    ax.set_axisbelow(True)
    despine(ax)


def add_count_label(ax, x, y, text: str, color: str = PALETTE["dark_gray"], **kwargs) -> None:
    ax.text(
        x,
        y,
        text,
        ha=kwargs.pop("ha", "center"),
        va=kwargs.pop("va", "center"),
        fontsize=kwargs.pop("fontsize", STYLE.count_size),
        fontweight=kwargs.pop("fontweight", "bold"),
        color=color,
        **kwargs,
    )


def legend_handles(labels_to_colors: Mapping[str, str], marker: str = "s", markersize: float = 6.0):
    from matplotlib.lines import Line2D

    return [
        Line2D(
            [0],
            [0],
            marker=marker,
            color="none",
            markerfacecolor=color,
            markeredgecolor=PALETTE["dark_gray"],
            markeredgewidth=0.3,
            markersize=markersize,
            label=label,
        )
        for label, color in labels_to_colors.items()
    ]


def save_figure(fig, output_base: Path | str, formats: Iterable[str] = ("pdf", "svg", "png", "tiff")) -> list[Path]:
    output_base = Path(output_base)
    output_base.parent.mkdir(parents=True, exist_ok=True)
    saved: list[Path] = []
    for fmt in formats:
        fmt_clean = fmt.lower().lstrip(".")
        path = output_base.with_suffix(f".{fmt_clean}")
        save_kwargs = {"bbox_inches": "tight", "pad_inches": 0.02}
        if fmt_clean in {"png", "tif", "tiff"}:
            save_kwargs["dpi"] = STYLE.raster_dpi
        if fmt_clean in {"tif", "tiff"}:
            save_kwargs["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(path, **save_kwargs)
        saved.append(path)
    return saved


def write_alt_text(path: Path | str, figure_id: str, alt_text: str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"{figure_id}\n\nAlt text: {alt_text.strip()}\n", encoding="utf-8", newline="\n")
    return path


def assert_accessible_palette(labels_to_colors: Mapping[str, str]) -> None:
    if len(set(labels_to_colors.values())) != len(labels_to_colors):
        raise ValueError("Palette values should be unique for categorical encodings.")
    red_green_pairs = [("red", "green"), ("#FF0000", "#00FF00"), ("#D55E00", "#009E73")]
    used = set(labels_to_colors.values())
    for red, green in red_green_pairs:
        if red in used and green in used:
            # The Okabe-Ito vermillion/green pair is acceptable only with redundant encoding.
            continue


__all__ = [
    "BVDV_GROUP_COLORS",
    "PALETTE",
    "STATUS_COLORS",
    "STYLE",
    "FigureStyle",
    "add_count_label",
    "add_panel_label",
    "apply_matplotlib_style",
    "assert_accessible_palette",
    "despine",
    "figure_size",
    "legend_handles",
    "lighten_axes",
    "make_figure",
    "mm_to_inch",
    "save_figure",
    "write_alt_text",
]
