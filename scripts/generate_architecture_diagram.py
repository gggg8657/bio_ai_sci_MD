#!/usr/bin/env python3
"""Generate Fig. 1 — publication-quality system architecture diagram.

Style: light fills + thick colored borders to distinguish agents vs processes.
Arrow labels placed outside the flow path to avoid clutter.
"""
from __future__ import annotations

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

# ── Style constants ──────────────────────────────────────────────────────
AGENT_FILL   = "#EEF2F7"
AGENT_BORDER = "#2C3E6B"

PROC_FILL    = "#FFF3E0"
PROC_BORDER  = "#C75B12"

IO_FILL      = "#ECEFF1"
IO_BORDER    = "#546E7A"

C_BG         = "#FFFFFF"
C_LOOP_BG    = "#FAFBFD"
C_LOOP_BD    = "#B0BEC5"

C_TITLE      = "#1A1A1A"
C_BODY       = "#333333"

C_ARROW      = "#37474F"
C_FEEDBACK   = "#1565C0"
C_IO_ARROW   = "#90A4AE"
C_LABEL      = "#455A64"

BORDER_W     = 2.5
ARROW_LW     = 1.6
FB_LW        = 2.0


def _box(ax, x, y, w, h, fill, border, lw=BORDER_W, zorder=3):
    b = FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle="round,pad=0.1",
        facecolor=fill, edgecolor=border, linewidth=lw, zorder=zorder,
    )
    ax.add_patch(b)


def agent(ax, x, y, w, h, title, lines):
    _box(ax, x, y, w, h, AGENT_FILL, AGENT_BORDER)
    top = y + h / 2 - 0.28
    ax.text(x, top, title, ha="center", va="center",
            fontsize=11.5, fontweight="bold", color=C_TITLE, zorder=4)
    for i, t in enumerate(lines):
        ax.text(x, top - 0.26 - i * 0.21, t, ha="center", va="center",
                fontsize=7.5, color=C_BODY, zorder=4)


def process(ax, x, y, w, h, title, line):
    _box(ax, x, y, w, h, PROC_FILL, PROC_BORDER)
    ax.text(x, y + 0.14, title, ha="center", va="center",
            fontsize=11, fontweight="bold", color=C_TITLE, zorder=4)
    ax.text(x, y - 0.14, line, ha="center", va="center",
            fontsize=7.5, color=C_BODY, zorder=4)


def iobox(ax, x, y, w, h, title, line):
    _box(ax, x, y, w, h, IO_FILL, IO_BORDER, lw=1.5)
    ax.text(x, y + 0.11, title, ha="center", va="center",
            fontsize=10, fontweight="bold", color=C_TITLE, zorder=4)
    ax.text(x, y - 0.11, line, ha="center", va="center",
            fontsize=7, color=C_BODY, zorder=4)


def arr(ax, x1, y1, x2, y2, color=C_ARROW, lw=ARROW_LW,
        style="arc3,rad=0.0", ls="-", ms=14):
    a = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>", connectionstyle=style,
        mutation_scale=ms, lw=lw, color=color, linestyle=ls, zorder=2,
    )
    ax.add_patch(a)


def main():
    fig, ax = plt.subplots(1, 1, figsize=(17, 9.5))
    ax.set_xlim(-0.5, 17.0)
    ax.set_ylim(-0.2, 9.5)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.patch.set_facecolor(C_BG)

    # ── Legend (top-left, clear of everything) ──
    lx, ly0 = 0.2, 9.0
    _box(ax, lx + 0.18, ly0, 0.30, 0.22, AGENT_FILL, AGENT_BORDER, lw=1.8, zorder=5)
    ax.text(lx + 0.48, ly0, "Agent", ha="left", va="center",
            fontsize=8, color=C_TITLE, zorder=5)
    _box(ax, lx + 2.08, ly0, 0.30, 0.22, PROC_FILL, PROC_BORDER, lw=1.8, zorder=5)
    ax.text(lx + 2.38, ly0, "Process step", ha="left", va="center",
            fontsize=8, color=C_TITLE, zorder=5)
    fb = FancyArrowPatch(
        (lx + 4.28, ly0), (lx + 4.58, ly0),
        arrowstyle="-|>", mutation_scale=9,
        lw=1.5, color=C_FEEDBACK, linestyle="--", zorder=5,
    )
    ax.add_patch(fb)
    ax.text(lx + 4.72, ly0, "Feedback loop", ha="left", va="center",
            fontsize=8, color=C_TITLE, zorder=5)

    # ── Input (centered, below legend) ──
    iobox(ax, 8.25, 8.2, 4.2, 0.55, "Input",
          "AlphaFold3 complex (PDB) + SST14 reference sequence")

    # ── Loop background ──
    _box(ax, 8.25, 4.55, 16.0, 5.0, C_LOOP_BG, C_LOOP_BD, lw=1.0, zorder=0)
    ax.text(8.25, 6.8, "Iterative Mutate \u2013 Dock \u2013 QC \u2013 Critique \u2013 Report  Loop",
            ha="center", va="center", fontsize=8.5, color="#90A4AE",
            fontstyle="italic", zorder=1)

    # Input → Planner
    arr(ax, 6.8, 8.2 - 0.28 - 0.06, 2.8, 5.65 + 0.53 + 0.06,
        color=C_IO_ARROW, lw=1.2, style="arc3,rad=0.22")

    # ══════════════════════════════════════════════════════════════
    # TOP ROW — generation pipeline
    # ══════════════════════════════════════════════════════════════
    aw, ah = 2.6, 1.05
    pw, ph = 2.9, 0.85

    px, py = 2.8, 5.3
    agent(ax, px, py, aw, ah, "Planner",
          ["Mutation strategy", "Prior-iteration feedback"])

    gx, gy = 7.5, 5.3
    process(ax, gx, gy, pw, ph, "Candidate Generation",
            "SST14-based mutation proposals")

    sx, sy = 13.0, 5.3
    process(ax, sx, sy, pw, ph, "Simulation",
            "FlexPepDock  |  10 trials \u00d7 8 workers")

    # Top-row arrows + labels ABOVE the arrow line
    arr(ax, px + aw/2 + 0.1, py, gx - pw/2 - 0.1, gy)
    ax.text((px + aw/2 + gx - pw/2) / 2, py + 0.62,
            "Experiment plan", ha="center", va="center",
            fontsize=7, color=C_LABEL, fontstyle="italic", zorder=5)

    arr(ax, gx + pw/2 + 0.1, gy, sx - pw/2 - 0.1, sy)
    ax.text((gx + pw/2 + sx - pw/2) / 2, sy + 0.52,
            "Mutant PDBs", ha="center", va="center",
            fontsize=7, color=C_LABEL, fontstyle="italic", zorder=5)

    # ══════════════════════════════════════════════════════════════
    # RIGHT COLUMN — Simulation → QCRanker
    # ══════════════════════════════════════════════════════════════
    by_ = 2.8

    qx, qy = 13.0, by_
    agent(ax, qx, qy, aw, ah, "QCRanker",
          ["\u0394G / clash thresholds", "Rule-based ranking"])

    arr(ax, sx, sy - ph/2 - 0.08, qx, qy + ah/2 + 0.08)
    ax.text(sx + 0.55, (sy - ph/2 + qy + ah/2) / 2,
            "\u0394G + clash scores", ha="left", va="center",
            fontsize=7, color=C_LABEL, fontstyle="italic", zorder=5)

    # ══════════════════════════════════════════════════════════════
    # BOTTOM ROW — evaluation pipeline (right → left)
    # ══════════════════════════════════════════════════════════════
    dmx, dmy = 10.0, by_
    agent(ax, dmx, dmy, aw + 0.4, ah, "DiversityManager",
          ["Duplicate suppression", "Mutation-bias control"])

    cx, cy = 6.2, by_
    agent(ax, cx, cy, aw, ah, "Critic",
          ["Failure-pattern analysis", "Improvement points"])

    rx, ry = 2.6, by_
    agent(ax, rx, ry, aw, ah, "Reporter",
          ["Structured logs (JSON/MD)", "Top candidates + rationale"])

    # Bottom-row arrows + labels BELOW the arrow line
    arr(ax, qx - aw/2 - 0.1, qy, dmx + (aw+0.4)/2 + 0.1, dmy)
    ax.text((qx - aw/2 + dmx + (aw+0.4)/2) / 2, qy - 0.82,
            "Ranked candidates", ha="center", va="center",
            fontsize=7, color=C_LABEL, fontstyle="italic", zorder=5)

    arr(ax, dmx - (aw+0.4)/2 - 0.1, dmy, cx + aw/2 + 0.1, cy)
    ax.text((dmx - (aw+0.4)/2 + cx + aw/2) / 2, cy - 0.82,
            "Diversified set", ha="center", va="center",
            fontsize=7, color=C_LABEL, fontstyle="italic", zorder=5)

    arr(ax, cx - aw/2 - 0.1, cy, rx + aw/2 + 0.1, ry)
    ax.text((cx - aw/2 + rx + aw/2) / 2, ry - 0.82,
            "Evaluation report", ha="center", va="center",
            fontsize=7, color=C_LABEL, fontstyle="italic", zorder=5)

    # ══════════════════════════════════════════════════════════════
    # FEEDBACK — Reporter → Planner (dashed blue, left column)
    # ══════════════════════════════════════════════════════════════
    arr(ax, rx + 0.1, ry + ah/2 + 0.08,
        px - 0.1, py - ah/2 - 0.08,
        color=C_FEEDBACK, lw=FB_LW, ls="--")
    ax.text(rx - 0.85, (ry + ah/2 + py - ah/2) / 2,
            "Feedback +\niteration context",
            ha="center", va="center",
            fontsize=6.8, color=C_FEEDBACK, fontstyle="italic", zorder=5)

    # ══════════════════════════════════════════════════════════════
    # OUTPUT
    # ══════════════════════════════════════════════════════════════
    iobox(ax, 8.25, 1.15, 4.8, 0.55, "Output",
          "Optimized peptide candidates  |  \u0394G-ranked  |  structured logs")

    arr(ax, rx + 0.8, ry - ah/2 - 0.08,
        8.25 - 1.5, 1.15 + 0.28 + 0.06,
        color=C_IO_ARROW, lw=1.2, style="arc3,rad=-0.12")

    # ── Save ──
    out_dir = ("/home/helloworld/Documents/workspace/repos/PRST_N_FM/"
               "AgenticAI4SCIENCE_pyrosetta_track/repos/ai4sci-kaeri/docs")
    os.makedirs(out_dir, exist_ok=True)

    for fmt in ("svg", "png"):
        path = os.path.join(out_dir, f"system_architecture.{fmt}")
        fig.savefig(path, format=fmt, bbox_inches="tight",
                    facecolor=C_BG, dpi=300)
        print(f"{fmt.upper()}: {path}")

    plt.close(fig)


if __name__ == "__main__":
    main()
