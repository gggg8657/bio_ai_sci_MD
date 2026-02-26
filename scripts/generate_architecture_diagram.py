#!/usr/bin/env python3
"""Generate a publication-quality system architecture diagram for the paper.

Produces both SVG and PNG (300 DPI) of the agentic peptide design pipeline.
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

# ── Colour palette (professional, colour-blind-friendly) ──────────────────
C_PLANNER   = "#4A90D9"   # blue
C_BUILDER   = "#7CB342"   # green
C_DOCK      = "#FF8F00"   # amber
C_QC        = "#AB47BC"   # purple
C_CRITIC    = "#EF5350"   # red
C_REPORTER  = "#26A69A"   # teal
C_DATA      = "#78909C"   # blue-grey
C_MONITOR   = "#37474F"   # dark grey
C_BG        = "#FAFAFA"   # near-white
C_LOOP_BG   = "#F5F5F5"   # loop background
C_TEXT      = "#212121"
C_ARROW     = "#616161"
C_ITER_ARROW = "#1565C0"  # iteration arrow colour


def rounded_box(ax, x, y, w, h, label, sublabel, color, fontsize=11):
    """Draw a rounded-corner box with label and sublabel."""
    box = FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle="round,pad=0.12",
        facecolor=color, edgecolor="white",
        linewidth=2, alpha=0.92, zorder=3,
    )
    ax.add_patch(box)
    ax.text(x, y + 0.18, label, ha="center", va="center",
            fontsize=fontsize, fontweight="bold", color="white", zorder=4)
    if sublabel:
        ax.text(x, y - 0.18, sublabel, ha="center", va="center",
                fontsize=8, color="white", alpha=0.9, zorder=4,
                fontstyle="italic")
    return box


def curved_arrow(ax, x1, y1, x2, y2, label="", color=C_ARROW,
                 connectionstyle="arc3,rad=0.15", lw=2.0):
    """Draw a curved arrow between two points."""
    arrow = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>",
        connectionstyle=connectionstyle,
        mutation_scale=18,
        lw=lw, color=color, zorder=2,
    )
    ax.add_patch(arrow)
    if label:
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        ax.text(mx, my + 0.15, label, ha="center", va="center",
                fontsize=7.5, color=color, zorder=5,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))


def data_box(ax, x, y, w, h, label, sublabel=""):
    """Draw a data-store box (cylinder-like)."""
    box = FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle="round,pad=0.08",
        facecolor=C_DATA, edgecolor="white",
        linewidth=1.5, alpha=0.8, zorder=3,
    )
    ax.add_patch(box)
    ax.text(x, y + 0.12, label, ha="center", va="center",
            fontsize=8.5, fontweight="bold", color="white", zorder=4)
    if sublabel:
        ax.text(x, y - 0.1, sublabel, ha="center", va="center",
                fontsize=7, color="white", alpha=0.85, zorder=4)


def main():
    fig, ax = plt.subplots(1, 1, figsize=(14, 9))
    ax.set_xlim(-1.5, 12.5)
    ax.set_ylim(-1.5, 8.5)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.patch.set_facecolor(C_BG)

    # ── Title ──
    ax.text(5.5, 8.0, "Agentic Peptide Design Pipeline",
            ha="center", va="center", fontsize=20, fontweight="bold",
            color=C_TEXT, zorder=5)
    ax.text(5.5, 7.55, "PyRosetta FlexPepDock  |  LLM-Guided Iterative Optimization",
            ha="center", va="center", fontsize=11, color="#757575", zorder=5)

    # ── Agentic loop background ──
    loop_bg = FancyBboxPatch(
        (0.3, 1.4), 10.4, 5.4,
        boxstyle="round,pad=0.3",
        facecolor=C_LOOP_BG, edgecolor="#E0E0E0",
        linewidth=1.5, linestyle="--", zorder=1,
    )
    ax.add_patch(loop_bg)
    ax.text(5.5, 6.55, "Iterative Optimization Loop  (N iterations)",
            ha="center", va="center", fontsize=10, color="#9E9E9E",
            fontstyle="italic", zorder=2)

    # ── Main agent boxes (arranged in loop) ──
    # Positions: clockwise from top-left
    #   Planner (top-left) → Builder (top-right) → FlexPepDock (right)
    #   → QC/Ranker (bottom-right) → Critic (bottom-left) → back to Planner

    bw, bh = 2.2, 0.9  # box width, height

    # 1. Planner
    px, py = 2.0, 5.5
    rounded_box(ax, px, py, bw, bh, "Planner Agent", "LLM-guided planning", C_PLANNER)

    # 2. Builder
    bx, by = 5.5, 5.5
    rounded_box(ax, bx, by, bw, bh, "Builder", "Mutation generation", C_BUILDER)

    # 3. FlexPepDock
    dx, dy = 9.0, 5.5
    rounded_box(ax, dx, dy, bw, bh, "FlexPepDock", "Parallel docking (8x)", C_DOCK)

    # 4. QC Ranker
    qx, qy = 9.0, 3.2
    rounded_box(ax, qx, qy, bw, bh, "QC / Ranker", "ddG ranking + filtering", C_QC)

    # 5. Critic
    cx, cy = 5.5, 3.2
    rounded_box(ax, cx, cy, bw, bh, "Critic Agent", "LLM evaluation", C_CRITIC)

    # 6. Reporter
    rx, ry = 2.0, 3.2
    rounded_box(ax, rx, ry, bw, bh, "Reporter", "Artifacts + archival", C_REPORTER)

    # ── Arrows between agents ──
    # Planner → Builder
    curved_arrow(ax, px + bw/2 + 0.05, py, bx - bw/2 - 0.05, by,
                 "Experiment plan\n+ mutation guidance",
                 connectionstyle="arc3,rad=0.0", color=C_ITER_ARROW)

    # Builder → FlexPepDock
    curved_arrow(ax, bx + bw/2 + 0.05, by, dx - bw/2 - 0.05, dy,
                 "Mutant PDBs\n(N candidates)",
                 connectionstyle="arc3,rad=0.0", color=C_ITER_ARROW)

    # FlexPepDock → QC Ranker (down)
    curved_arrow(ax, dx, dy - bh/2 - 0.05, qx, qy + bh/2 + 0.05,
                 "ddG scores\n+ clash",
                 connectionstyle="arc3,rad=0.0", color=C_ITER_ARROW)

    # QC Ranker → Critic (left)
    curved_arrow(ax, qx - bw/2 - 0.05, qy, cx + bw/2 + 0.05, cy,
                 "Top-K ranked\ncandidates",
                 connectionstyle="arc3,rad=0.0", color=C_ITER_ARROW)

    # Critic → Reporter (left)
    curved_arrow(ax, cx - bw/2 - 0.05, cy, rx + bw/2 + 0.05, ry,
                 "Evaluation\n+ feedback",
                 connectionstyle="arc3,rad=0.0", color=C_ITER_ARROW)

    # Reporter → Planner (up, completing the loop)
    curved_arrow(ax, rx, ry + bh/2 + 0.05, px, py - bh/2 - 0.05,
                 "Iteration\nsummary",
                 connectionstyle="arc3,rad=0.0", color=C_ITER_ARROW)

    # ── Data stores (right side) ──
    data_box(ax, 11.5, 4.35, 1.6, 0.65, "PDB Files", "Template + refined")

    # Arrow from FlexPepDock to PDB
    curved_arrow(ax, dx + bw/2 + 0.05, dy - 0.3, 11.5 - 0.8, 4.35 + 0.2,
                 "", connectionstyle="arc3,rad=0.2", color=C_DATA, lw=1.2)
    # Arrow from PDB to QC
    curved_arrow(ax, 11.5 - 0.8, 4.35 - 0.2, qx + bw/2 + 0.05, qy + 0.3,
                 "", connectionstyle="arc3,rad=0.2", color=C_DATA, lw=1.2)

    # ── External inputs (left side) ──
    data_box(ax, -0.5, 5.5, 1.6, 0.65, "LLM API", "Claude / GPT-4")
    curved_arrow(ax, -0.5 + 0.8, 5.5, px - bw/2 - 0.05, py,
                 "", connectionstyle="arc3,rad=0.0", color=C_DATA, lw=1.2)

    data_box(ax, -0.5, 3.2, 1.6, 0.65, "LLM API", "Claude / GPT-4")
    curved_arrow(ax, -0.5 + 0.8, 3.2, cx - bw/2 - 0.05, cy,
                 "", connectionstyle="arc3,rad=0.0", color=C_DATA, lw=1.2)

    # ── Input data (top) ──
    data_box(ax, 2.0, 7.0, 1.8, 0.55, "Input", "AF3 complex + seq")
    curved_arrow(ax, 2.0, 7.0 - 0.28 - 0.05, px, py + bh/2 + 0.05,
                 "", connectionstyle="arc3,rad=0.0", color=C_DATA, lw=1.2)

    data_box(ax, 5.5, 7.0, 1.8, 0.55, "Config", "Positions + params")
    curved_arrow(ax, 5.5, 7.0 - 0.28 - 0.05, bx, by + bh/2 + 0.05,
                 "", connectionstyle="arc3,rad=0.0", color=C_DATA, lw=1.2)

    # ── Monitoring layer (bottom) ──
    monitor_bg = FancyBboxPatch(
        (1.0, -0.8), 9.0, 1.6,
        boxstyle="round,pad=0.2",
        facecolor=C_MONITOR, edgecolor="#263238",
        linewidth=1.5, zorder=1, alpha=0.9,
    )
    ax.add_patch(monitor_bg)
    ax.text(5.5, 0.35, "Real-time Monitoring Dashboard",
            ha="center", va="center", fontsize=12, fontweight="bold",
            color="white", zorder=4)

    # Sub-components of monitoring
    mon_items = [
        ("React UI", "Timeline + 3D viz", 2.5),
        ("REST API", "FastAPI backend", 5.5),
        ("Archives", "Run snapshots", 8.5),
    ]
    for label, sub, mx in mon_items:
        mb = FancyBboxPatch(
            (mx - 0.9, -0.55), 1.8, 0.55,
            boxstyle="round,pad=0.08",
            facecolor="#546E7A", edgecolor="#78909C",
            linewidth=1, zorder=3, alpha=0.9,
        )
        ax.add_patch(mb)
        ax.text(mx, -0.18, label, ha="center", va="center",
                fontsize=9, fontweight="bold", color="white", zorder=4)
        ax.text(mx, -0.42, sub, ha="center", va="center",
                fontsize=7, color="#B0BEC5", zorder=4)

    # Dashed arrows from loop to monitoring
    for sx in [2.0, 5.5, 9.0]:
        arrow = FancyArrowPatch(
            (sx, 3.2 - bh/2 - 0.05), (min(max(sx, 2.5), 8.5), 0.65),
            arrowstyle="-|>",
            connectionstyle="arc3,rad=0.0",
            mutation_scale=12,
            lw=1.0, color="#90A4AE", linestyle=":", zorder=2,
        )
        ax.add_patch(arrow)

    # ── Iteration counter decoration ──
    ax.annotate(
        "", xy=(1.2, 4.35), xytext=(1.2, 4.35),
        fontsize=9, color="#BDBDBD",
    )

    # ── Legend ──
    legend_items = [
        (C_PLANNER, "Planning (LLM)"),
        (C_BUILDER, "Mutation"),
        (C_DOCK, "Docking (PyRosetta)"),
        (C_QC, "Quality Control"),
        (C_CRITIC, "Evaluation (LLM)"),
        (C_REPORTER, "Reporting"),
    ]
    for i, (color, label) in enumerate(legend_items):
        lx = 9.2 + (i % 2) * 1.8
        ly = 7.0 - (i // 2) * 0.35
        ax.plot(lx - 0.08, ly, "s", color=color, markersize=8, zorder=5)
        ax.text(lx + 0.12, ly, label, ha="left", va="center",
                fontsize=8, color=C_TEXT, zorder=5)

    # ── Save ──
    out_dir = "/home/helloworld/Documents/workspace/repos/PRST_N_FM/AgenticAI4SCIENCE_pyrosetta_track/repos/ai4sci-kaeri/docs"
    import os
    os.makedirs(out_dir, exist_ok=True)

    svg_path = f"{out_dir}/system_architecture.svg"
    png_path = f"{out_dir}/system_architecture.png"

    fig.savefig(svg_path, format="svg", bbox_inches="tight",
                facecolor=C_BG, dpi=300)
    fig.savefig(png_path, format="png", bbox_inches="tight",
                facecolor=C_BG, dpi=300)
    plt.close(fig)

    print(f"SVG: {svg_path}")
    print(f"PNG: {png_path}")


if __name__ == "__main__":
    main()
