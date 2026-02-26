#!/usr/bin/env python3
"""Generate Fig. 1 for the paper:
"Design and Operational Verification of an Agentic AI System
 for SSTR2-Binding Peptide Candidate Screening"

Five agents: Planner, QCRanker, DiversityManager, Critic, Reporter
Two process steps: Candidate Generation, Simulation (FlexPepDock)
Feedback loop: Reporter → Planner

Produces SVG (vector) and PNG (300 DPI).
"""
from __future__ import annotations

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

# ── Colour palette ───────────────────────────────────────────────────────
# Agents (solid, saturated)
C_PLANNER  = "#2563EB"  # blue
C_QCRANK   = "#7C3AED"  # purple
C_DIVMGR   = "#0891B2"  # cyan
C_CRITIC   = "#DC2626"  # red
C_REPORTER = "#059669"  # emerald

# Process steps (lighter, outlined feel)
C_CANDGEN  = "#60A5FA"  # light blue
C_SIMUL    = "#F59E0B"  # amber

# Structural
C_BG       = "#FFFFFF"
C_LOOP_BG  = "#F8FAFC"
C_LOOP_BD  = "#CBD5E1"
C_INPUT    = "#475569"
C_OUTPUT   = "#334155"
C_TEXT     = "#1E293B"
C_SUBTEXT  = "#64748B"
C_FLOW     = "#334155"
C_FEEDBACK = "#2563EB"


def agent_box(ax, x, y, w, h, title, bullets, color, fs=11):
    """Solid agent box."""
    box = FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle="round,pad=0.1",
        facecolor=color, edgecolor="white", linewidth=2, alpha=0.93, zorder=3,
    )
    ax.add_patch(box)
    top = y + h / 2 - 0.30
    ax.text(x, top, title, ha="center", va="center",
            fontsize=fs, fontweight="bold", color="white", zorder=4)
    for i, b in enumerate(bullets):
        ax.text(x, top - 0.26 - i * 0.20, b, ha="center", va="center",
                fontsize=7, color="white", alpha=0.88, zorder=4)


def process_box(ax, x, y, w, h, title, subtitle, color):
    """Process-step box (lighter, with border)."""
    box = FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle="round,pad=0.1",
        facecolor=color, edgecolor="white", linewidth=2, alpha=0.82, zorder=3,
    )
    ax.add_patch(box)
    ax.text(x, y + 0.14, title, ha="center", va="center",
            fontsize=10, fontweight="bold", color="white", zorder=4)
    ax.text(x, y - 0.14, subtitle, ha="center", va="center",
            fontsize=7.5, color="white", alpha=0.88, zorder=4)


def io_box(ax, x, y, w, h, title, subtitle, color):
    """Input / output box."""
    box = FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h,
        boxstyle="round,pad=0.1",
        facecolor=color, edgecolor="white", linewidth=1.5, alpha=0.88, zorder=3,
    )
    ax.add_patch(box)
    ax.text(x, y + 0.12, title, ha="center", va="center",
            fontsize=9.5, fontweight="bold", color="white", zorder=4)
    ax.text(x, y - 0.12, subtitle, ha="center", va="center",
            fontsize=7, color="white", alpha=0.82, zorder=4)


def arrow(ax, x1, y1, x2, y2, label="", color=C_FLOW,
          style="arc3,rad=0.0", lw=1.8, lo=(0, 0.16), ms=15, ls="-"):
    """Flow arrow with optional label."""
    a = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>", connectionstyle=style,
        mutation_scale=ms, lw=lw, color=color, zorder=2, linestyle=ls,
    )
    ax.add_patch(a)
    if label:
        mx = (x1 + x2) / 2 + lo[0]
        my = (y1 + y2) / 2 + lo[1]
        ax.text(mx, my, label, ha="center", va="center",
                fontsize=7, color=C_SUBTEXT, zorder=5,
                bbox=dict(boxstyle="round,pad=0.1", fc="white",
                          ec="#E2E8F0", lw=0.5, alpha=0.92))


def step_num(ax, x, y, n):
    """Circled step number."""
    c = plt.Circle((x, y), 0.17, fc="white", ec=C_LOOP_BD, lw=1.2, zorder=5)
    ax.add_patch(c)
    ax.text(x, y, str(n), ha="center", va="center",
            fontsize=8, fontweight="bold", color=C_TEXT, zorder=6)


def main():
    fig, ax = plt.subplots(1, 1, figsize=(15, 9.5))
    ax.set_xlim(-1.0, 15.0)
    ax.set_ylim(-0.5, 9.0)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.patch.set_facecolor(C_BG)

    # ── Title ──
    ax.text(7.0, 8.55, "Fig. 1.  Iterative Search Workflow of the Proposed System",
            ha="center", va="center", fontsize=13, fontweight="bold",
            color=C_TEXT, zorder=5)

    # ── Input ──
    io_box(ax, 7.0, 7.65, 4.0, 0.6, "Input",
           "AlphaFold3 complex (PDB)  +  SST14 reference sequence", C_INPUT)

    # ── Loop background ──
    loop_bg = FancyBboxPatch(
        (0.0, 1.4), 14.0, 5.6,
        boxstyle="round,pad=0.25",
        facecolor=C_LOOP_BG, edgecolor=C_LOOP_BD,
        linewidth=1.2, linestyle="--", zorder=1,
    )
    ax.add_patch(loop_bg)
    ax.text(7.0, 6.7, "Mutate \u2013 Dock \u2013 QC \u2013 Critique \u2013 Report  Loop",
            ha="center", va="center", fontsize=9, color="#94A3B8",
            fontstyle="italic", zorder=2)

    # Arrow: input → Planner
    arrow(ax, 7.0, 7.65 - 0.3 - 0.05, 2.2, 5.95 + 0.55 + 0.05,
          color=C_INPUT, lw=1.3, style="arc3,rad=0.3")

    # ══════════════════════════════════════════════════════════════════════
    # TOP ROW — Generation phase: Planner → CandGen → Simulation
    # ══════════════════════════════════════════════════════════════════════
    aw, ah = 2.6, 1.05   # agent box size
    pw, ph = 2.3, 0.72   # process box size
    gap = 0.1

    # ① Planner (agent)
    px, py = 2.2, 5.6
    agent_box(ax, px, py, aw, ah, "Planner",
              ["Mutation strategy design", "Prior-iteration feedback"], C_PLANNER)
    step_num(ax, px, py + ah / 2 + 0.23, 1)

    # ② Candidate Generation (process step)
    gx, gy = 7.0, 5.6
    process_box(ax, gx, gy, pw + 0.5, ph + 0.15,
                "Candidate Generation",
                "SST14-based mutation proposals", C_CANDGEN)
    step_num(ax, gx, gy + (ph + 0.15) / 2 + 0.23, 2)

    # ③ Simulation (process step)
    sx, sy = 11.8, 5.6
    process_box(ax, sx, sy, pw + 0.5, ph + 0.15,
                "Simulation",
                "FlexPepDock  |  10 trials \u00d7 8 workers", C_SIMUL)
    step_num(ax, sx, sy + (ph + 0.15) / 2 + 0.23, 3)

    # ══════════════════════════════════════════════════════════════════════
    # BOTTOM ROW — Evaluation phase: QCRanker → DiversityMgr → Critic → Reporter
    # ══════════════════════════════════════════════════════════════════════
    by_ = 3.0  # bottom row y

    # ④ QCRanker (agent)
    qx, qy = 11.8, by_
    agent_box(ax, qx, qy, aw, ah, "QCRanker",
              ["\u0394G / clash thresholds", "Rule-based ranking"], C_QCRANK)
    step_num(ax, qx, qy - ah / 2 - 0.23, 4)

    # ⑤ DiversityManager (agent)
    dmx, dmy = 8.5, by_
    agent_box(ax, dmx, dmy, aw + 0.2, ah, "DiversityManager",
              ["Duplicate suppression", "Mutation-bias mitigation"], C_DIVMGR)
    step_num(ax, dmx, dmy - ah / 2 - 0.23, 5)

    # ⑥ Critic (agent)
    cx, cy = 5.2, by_
    agent_box(ax, cx, cy, aw, ah, "Critic",
              ["Failure-pattern analysis", "Improvement suggestions"], C_CRITIC)
    step_num(ax, cx, cy - ah / 2 - 0.23, 6)

    # ⑦ Reporter (agent)
    rx, ry = 2.0, by_
    agent_box(ax, rx, ry, aw, ah, "Reporter",
              ["Structured logs (JSON/MD)", "Top candidates + rationale"], C_REPORTER)
    step_num(ax, rx, ry - ah / 2 - 0.23, 7)

    # ══════════════════════════════════════════════════════════════════════
    # ARROWS
    # ══════════════════════════════════════════════════════════════════════

    # Top row: Planner → CandGen → Simulation
    arrow(ax, px + aw / 2 + gap, py + 0.05,
          gx - (pw + 0.5) / 2 - gap, gy + 0.05,
          "ExperimentPlan", lo=(0, 0.2))

    arrow(ax, gx + (pw + 0.5) / 2 + gap, gy + 0.05,
          sx - (pw + 0.5) / 2 - gap, sy + 0.05,
          "Mutant PDBs", lo=(0, 0.2))

    # Right column: Simulation → QCRanker (down)
    arrow(ax, sx, sy - (ph + 0.15) / 2 - gap,
          qx, qy + ah / 2 + gap,
          "\u0394G + clash scores", lo=(0.3, 0))

    # Bottom row: QCRanker → DiversityMgr → Critic → Reporter
    arrow(ax, qx - aw / 2 - gap, qy,
          dmx + (aw + 0.2) / 2 + gap, dmy,
          "Ranked list", lo=(0, 0.22))

    arrow(ax, dmx - (aw + 0.2) / 2 - gap, dmy,
          cx + aw / 2 + gap, cy,
          "Diversified set", lo=(0, 0.22))

    arrow(ax, cx - aw / 2 - gap, cy,
          rx + aw / 2 + gap, ry,
          "Critique report", lo=(0, 0.22))

    # Left column: Reporter → Planner (feedback, up)
    arrow(ax, rx + 0.2, ry + ah / 2 + gap,
          px - 0.2, py - ah / 2 - gap,
          "Feedback + context", color=C_FEEDBACK,
          style="arc3,rad=0.0", lw=2.2, lo=(-0.4, 0), ls="--")

    # ── Output ──
    io_box(ax, 7.0, 1.0, 4.4, 0.6, "Output",
           "Optimized peptide candidates  |  \u0394G-ranked  |  structured logs", C_OUTPUT)

    # Arrow: Reporter → output
    arrow(ax, rx + 0.8, ry - ah / 2 - gap,
          7.0 - 1.5, 1.0 + 0.3 + 0.05,
          color=C_OUTPUT, lw=1.3, style="arc3,rad=-0.15")

    # ── Legend ──
    leg_x, leg_y = 12.8, 7.65
    ax.text(leg_x, leg_y + 0.25, "Legend", ha="left", va="center",
            fontsize=8.5, fontweight="bold", color=C_TEXT, zorder=5)

    legend = [
        (C_PLANNER,  "Agent"),
        (C_CANDGEN,  "Process step"),
    ]
    for i, (c, lab) in enumerate(legend):
        ly = leg_y - i * 0.35
        box = FancyBboxPatch(
            (leg_x - 0.02, ly - 0.1), 0.28, 0.2,
            boxstyle="round,pad=0.03",
            facecolor=c, edgecolor="white", linewidth=1, alpha=0.9, zorder=5,
        )
        ax.add_patch(box)
        ax.text(leg_x + 0.4, ly, lab, ha="left", va="center",
                fontsize=8, color=C_TEXT, zorder=5)

    # Feedback arrow legend
    ly = leg_y - 2 * 0.35
    fb = FancyArrowPatch(
        (leg_x - 0.02, ly), (leg_x + 0.26, ly),
        arrowstyle="-|>", mutation_scale=10,
        lw=1.5, color=C_FEEDBACK, linestyle="--", zorder=5,
    )
    ax.add_patch(fb)
    ax.text(leg_x + 0.4, ly, "Feedback loop", ha="left", va="center",
            fontsize=8, color=C_TEXT, zorder=5)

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
