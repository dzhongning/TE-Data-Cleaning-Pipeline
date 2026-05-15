#!/usr/bin/env python3
"""
CREATE Model Training Results Visualization
7 models trained on combined Dfam+RepBase dataset (822,887 sequences)
"""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from pathlib import Path

# ── Raw data from pred_reports/*_repo.txt ──────────────────────────────────
# Structure: {model: {class: {metric: value}}}
RESULTS = {
    "TE": {
        "ClassI":  {"precision": 0.9758, "recall": 0.9749, "f1": 0.9753, "support": 59099},
        "ClassII": {"precision": 0.9361, "recall": 0.9383, "f1": 0.9372, "support": 23190},
        "_micro_f1": 0.9646,
    },
    "ClassI": {
        "LTR":     {"precision": 0.9647, "recall": 0.9481, "f1": 0.9563, "support": 26319},
        "Non-LTR": {"precision": 0.9589, "recall": 0.9721, "f1": 0.9655, "support": 32780},
        "_micro_f1": 0.9614,
    },
    "ClassII": {
        "Sub1":    {"precision": 0.9919, "recall": 0.9979, "f1": 0.9949, "support": 22218},
        "Sub2":    {"precision": 0.9450, "recall": 0.8129, "f1": 0.8740, "support":   973},
        "_micro_f1": 0.9902,
    },
    "LTR": {
        "Copia":   {"precision": 0.9131, "recall": 0.8875, "f1": 0.9001, "support":  5200},
        "Gypsy":   {"precision": 0.9725, "recall": 0.9792, "f1": 0.9758, "support": 21119},
        "_micro_f1": 0.9611,
    },
    "Non-LTR": {
        "LINE":    {"precision": 0.9995, "recall": 1.0000, "f1": 0.9997, "support": 32753},
        "PLE":     {"precision": 1.0000, "recall": 0.3704, "f1": 0.5405, "support":    27},
        "_micro_f1": 0.9995,
    },
    "LINE": {
        "CR1":     {"precision": 0.9077, "recall": 0.9482, "f1": 0.9275, "support": 11573},
        "I":       {"precision": 0.8325, "recall": 0.8202, "f1": 0.8263, "support":  4660},
        "Jockey":  {"precision": 0.8786, "recall": 0.8642, "f1": 0.8713, "support":  1583},
        "L1":      {"precision": 0.9625, "recall": 0.9128, "f1": 0.9370, "support":  5846},
        "R2":      {"precision": 0.8978, "recall": 0.8884, "f1": 0.8930, "support":  2481},
        "RTE":     {"precision": 0.9289, "recall": 0.9141, "f1": 0.9214, "support":  4972},
        "Rex1":    {"precision": 0.9342, "recall": 0.9262, "f1": 0.9301, "support":  1639},
        "_micro_f1": 0.9088,
    },
    "TIR": {
        "MULE":    {"precision": 0.8272, "recall": 0.7020, "f1": 0.7594, "support":   859},
        "PIF":     {"precision": 0.8860, "recall": 0.7644, "f1": 0.8207, "support":  1698},
        "TcMar":   {"precision": 0.9335, "recall": 0.9722, "f1": 0.9524, "support": 15324},
        "hAT":     {"precision": 0.8996, "recall": 0.8429, "f1": 0.8703, "support":  4336},
        "_micro_f1": 0.9206,
    },
}

MODEL_ORDER = ["TE", "ClassI", "ClassII", "LTR", "Non-LTR", "LINE", "TIR"]

# Hierarchical model colours
MODEL_COLORS = {
    "TE":      "#2166AC",
    "ClassI":  "#4DAC26",
    "ClassII": "#D01C8B",
    "LTR":     "#74C476",
    "Non-LTR": "#A1D99B",
    "LINE":    "#FDAE61",
    "TIR":     "#F4A582",
}

OUT_DIR = Path(__file__).parent.parent / "figures"
OUT_DIR.mkdir(exist_ok=True)

# ──────────────────────────────────────────────────────────────────────────────
# Figure 1 – Overall micro-F1 per model
# ──────────────────────────────────────────────────────────────────────────────
def fig1_overall_f1():
    f1s   = [RESULTS[m]["_micro_f1"] for m in MODEL_ORDER]
    colors = [MODEL_COLORS[m] for m in MODEL_ORDER]

    fig, ax = plt.subplots(figsize=(9, 5))
    bars = ax.bar(MODEL_ORDER, f1s, color=colors, width=0.55, edgecolor="white", linewidth=0.8)

    for bar, v in zip(bars, f1s):
        ax.text(bar.get_x() + bar.get_width() / 2, v + 0.003, f"{v:.4f}",
                ha="center", va="bottom", fontsize=9.5, fontweight="bold")

    ax.set_ylim(0.85, 1.02)
    ax.set_ylabel("Micro-average F1-score", fontsize=12)
    ax.set_title("CREATE Model Training Results — Micro-F1 by Classifier\n"
                 "Dfam 3.9 + RepBase 30.12 combined dataset (822,887 sequences)",
                 fontsize=11, pad=10)
    ax.axhline(0.95, color="gray", lw=0.8, ls="--", alpha=0.6)
    ax.text(6.55, 0.951, "0.95", color="gray", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis='x', labelsize=11)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig1_overall_f1.png", dpi=150)
    plt.close(fig)
    print("Saved fig1_overall_f1.png")

# ──────────────────────────────────────────────────────────────────────────────
# Figure 2 – Per-class precision / recall / F1 (grouped bars, one panel / model)
# ──────────────────────────────────────────────────────────────────────────────
def fig2_per_class():
    fig, axes = plt.subplots(2, 4, figsize=(18, 9))
    axes = axes.flatten()

    metric_colors = {"precision": "#4393C3", "recall": "#D6604D", "f1": "#4DAC26"}
    x_off = {"precision": -0.22, "recall": 0.0, "f1": 0.22}

    for idx, model in enumerate(MODEL_ORDER):
        ax = axes[idx]
        classes = [k for k in RESULTS[model] if not k.startswith("_")]
        x = np.arange(len(classes))

        for metric, color in metric_colors.items():
            vals = [RESULTS[model][c][metric] for c in classes]
            bars = ax.bar(x + x_off[metric], vals, width=0.20,
                          color=color, alpha=0.85, edgecolor="white", linewidth=0.5)

        ax.set_xticks(x)
        ax.set_xticklabels(classes, rotation=30, ha="right", fontsize=8.5)
        ax.set_ylim(0.5, 1.05)
        ax.set_title(f"{model}  (micro-F1={RESULTS[model]['_micro_f1']:.4f})",
                     fontsize=10, color=MODEL_COLORS[model], fontweight="bold")
        ax.axhline(1.0, color="lightgray", lw=0.5)
        ax.spines[["top", "right"]].set_visible(False)
        if idx % 4 == 0:
            ax.set_ylabel("Score", fontsize=9)

    # Legend in last (empty) panel
    legend_ax = axes[7]
    legend_ax.axis("off")
    patches = [mpatches.Patch(color=c, label=m.capitalize())
               for m, c in metric_colors.items()]
    legend_ax.legend(handles=patches, loc="center", fontsize=13,
                     title="Metric", title_fontsize=12, frameon=False)

    fig.suptitle("Per-class Precision / Recall / F1 for Each CREATE Classifier",
                 fontsize=13, y=1.01)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig2_per_class_metrics.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig2_per_class_metrics.png")

# ──────────────────────────────────────────────────────────────────────────────
# Figure 3 – F1 heatmap (models × classes, NaN for absent combinations)
# ──────────────────────────────────────────────────────────────────────────────
def fig3_heatmap():
    all_classes = []
    for m in MODEL_ORDER:
        for c in RESULTS[m]:
            if not c.startswith("_") and c not in all_classes:
                all_classes.append(c)

    matrix = np.full((len(MODEL_ORDER), len(all_classes)), np.nan)
    for i, model in enumerate(MODEL_ORDER):
        for j, cls in enumerate(all_classes):
            if cls in RESULTS[model]:
                matrix[i, j] = RESULTS[model][cls]["f1"]

    fig, ax = plt.subplots(figsize=(14, 5))
    masked = np.ma.masked_invalid(matrix)
    cmap = matplotlib.cm.RdYlGn.copy()
    cmap.set_bad("#E8E8E8")

    im = ax.imshow(masked, cmap=cmap, vmin=0.5, vmax=1.0, aspect="auto")

    # Annotate cells
    for i in range(len(MODEL_ORDER)):
        for j in range(len(all_classes)):
            if not np.isnan(matrix[i, j]):
                v = matrix[i, j]
                txt_color = "white" if v < 0.70 else "black"
                ax.text(j, i, f"{v:.3f}", ha="center", va="center",
                        fontsize=8, color=txt_color, fontweight="bold")

    ax.set_xticks(range(len(all_classes)))
    ax.set_xticklabels(all_classes, rotation=45, ha="right", fontsize=9)
    ax.set_yticks(range(len(MODEL_ORDER)))
    ax.set_yticklabels(MODEL_ORDER, fontsize=10)
    ax.set_title("F1-score Heatmap — CREATE Classifiers × TE Classes\n"
                 "(gray = class not applicable to this model)", fontsize=11, pad=12)

    plt.colorbar(im, ax=ax, shrink=0.8, label="F1-score")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig3_f1_heatmap.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig3_f1_heatmap.png")

# ──────────────────────────────────────────────────────────────────────────────
# Figure 4 – Support (test-set size) bar chart
# ──────────────────────────────────────────────────────────────────────────────
def fig4_support():
    model_supports = {m: sum(RESULTS[m][c]["support"]
                             for c in RESULTS[m] if not c.startswith("_"))
                      for m in MODEL_ORDER}

    fig, ax = plt.subplots(figsize=(9, 5))
    colors = [MODEL_COLORS[m] for m in MODEL_ORDER]
    bars = ax.bar(MODEL_ORDER,
                  [model_supports[m] for m in MODEL_ORDER],
                  color=colors, width=0.55, edgecolor="white")

    for bar, m in zip(bars, MODEL_ORDER):
        v = model_supports[m]
        ax.text(bar.get_x() + bar.get_width() / 2, v + 300,
                f"{v:,}", ha="center", va="bottom", fontsize=9)

    ax.set_ylabel("Test-set samples (support)", fontsize=12)
    ax.set_title("Test-set Size per Classifier", fontsize=11, pad=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig4_support.png", dpi=150)
    plt.close(fig)
    print("Saved fig4_support.png")

# ──────────────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    fig1_overall_f1()
    fig2_per_class()
    fig3_heatmap()
    fig4_support()
    print(f"\nAll figures saved to: {OUT_DIR}")
