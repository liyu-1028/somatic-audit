#!/usr/bin/env python3
"""Render all 4 publication figures (PDF + 300-DPI PNG) directly from verified evaluation JSONs
in evaluation/ismb2027_rev1/ and evaluation/ismb2027/.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Patch, Rectangle
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ORIG_DIR = ROOT / "evaluation/ismb2027"
REV1_DIR = ROOT / "evaluation/ismb2027_rev1"
FIG_DIR = ROOT / "figures"

# Unified colorblind-safe semantic palette across all 4 figures:
#   BLUE   = physical support / primary guarded method / Mutect2
#   GREEN  = rescued / atomised / recovery / high-sensitivity gain
#   ORANGE = AF cutoff / warning / LoFreq / 15bp exact baseline
#   VERMIL = collision / failure / depth inversion / FP inflation (VarDict / QUAL collapse)
#   GRAY   = exact-only / legacy / repeat-masked baseline
C_BLUE = "#1B5E8A"
C_ORANGE = "#D97706"
C_VERMIL = "#C0392B"
C_GREEN = "#1B8A6B"
C_PURPLE = "#7E57C2"
C_SKY = "#5DADE2"
C_DARK = "#1F2937"
C_GRAY = "#7F8C8D"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.0,
        "axes.titlesize": 8.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 7.8,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 6.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.06,
    }
)


def _save(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{stem}.pdf", dpi=300)
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300)
    plt.close(fig)


def _draw_box(ax, x, y, w, h, text, fc="#F4F6F8", ec="#2B2D42", lw=0.85, fs=5.7, bold=False, tc="#1B1F23", radius=0.025, pad=0.008):
    box = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad={pad},rounding_size={radius}",
        facecolor=fc,
        edgecolor=ec,
        linewidth=lw,
    )
    ax.add_patch(box)
    ax.text(
        x + w / 2.0,
        y + h / 2.0,
        text,
        ha="center",
        va="center",
        fontsize=fs,
        fontweight="bold" if bold else "normal",
        color=tc,
        linespacing=1.18,
    )


def _draw_arrow(ax, x0, y0, x1, y1, color="#2B2D42", lw=0.95, ls="-", rad=0.0):
    arr = FancyArrowPatch(
        (x0, y0),
        (x1, y1),
        arrowstyle="-|>,head_length=3.2,head_width=2.0",
        color=color,
        linewidth=lw,
        linestyle=ls,
        shrinkA=0.0,
        shrinkB=0.0,
        connectionstyle=f"arc3,rad={rad}",
        zorder=5,
    )
    ax.add_patch(arr)


def render_fig1(e1r: dict[str, Any]) -> None:
    """Figure 1: Concrete Real-Locus Trace (a), Base-Level 3-Block Pigeonhole Guard on ZFHX3 (b),
    and Empirical Attribution & Probe Ablation (c, d)."""
    fig = plt.figure(figsize=(8.6, 5.75))
    gs_outer = gridspec.GridSpec(2, 1, height_ratios=[1.12, 0.92], hspace=0.28)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[1.02, 1.04], wspace=0.08)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], width_ratios=[1.08, 1.05], wspace=0.44)

    # =========================================================================
    # Panel (a): Concrete Real-Locus Trace through the Four Observational Layers
    # =========================================================================
    ax_a = fig.add_subplot(gs_top[0])
    ax_a.set_xlim(0, 1.0)
    ax_a.set_ylim(0, 1.0)
    ax_a.axis("off")
    ax_a.set_title("(a) Real loci separate four VCF-miss mechanisms", loc="left", fontsize=8.0, pad=5)

    # Compact pipeline strip at top: 5 equal-width pills with strictly symmetric gaps & centered arrows
    pill_specs = [
        ("L3a FASTQ\nC++17 guard", "#E8F4FA", C_BLUE),
        ("L3b BAM\nHC QNAME", "#E8F6F1", C_GREEN),
        ("L4 Raw/Filt\n5-state VCF", "#FEF5E7", C_ORANGE),
        ("L5 Scoring\nExact/Atom.", "#F4ECF7", C_PURPLE),
        ("Attribution\nΦ(z) [Eq. 6]", "#EEF2F7", C_DARK),
    ]
    p_pad = 0.004
    p_y, p_h = 0.83, 0.135
    p_w = 0.156
    p_gap = 0.047  # clear visual gap between adjacent pills (0.047 - 2*0.004 = 0.039); spans [0.010, 0.986]
    p_xs = [0.014 + i * (p_w + p_gap) for i in range(5)]
    for px, (ptxt, pfc, pec) in zip(p_xs, pill_specs):
        _draw_box(ax_a, px, p_y, p_w, p_h, ptxt, fc=pfc, ec=pec, lw=0.85, fs=4.9, bold=True, radius=0.020, pad=p_pad)
    y_mid = p_y + p_h / 2.0
    for i in range(4):
        x_start = p_xs[i] + p_w + p_pad + 0.006
        x_end = p_xs[i + 1] - p_pad - 0.006
        _draw_arrow(ax_a, x_start, y_mid, x_end, y_mid, color=C_DARK, lw=0.95)
    ax_a.text(
        0.50,
        0.755,
        "Real-Data Mode uses L3a–L5 only; Simulation-QC adds optional L2 injection log",
        ha="center",
        va="center",
        fontsize=5.0,
        style="italic",
        color=C_GRAY,
    )

    # Column headers for worked real-locus table
    ax_a.plot([0.01, 0.99], [0.71, 0.71], color=C_DARK, linewidth=0.7)
    hdrs = [
        (0.02, "Real locus (VCF miss)", "left"),
        (0.395, "L3a FQ", "center"),
        (0.555, "L3b BAM", "center"),
        (0.725, "L4 Raw VCF", "center"),
        (0.98, "Mechanism", "right"),
    ]
    for hx, htxt, ha in hdrs:
        ax_a.text(hx, 0.67, htxt, ha=ha, va="center", fontsize=5.1, fontweight="bold", color=C_DARK)
    ax_a.plot([0.01, 0.99], [0.635, 0.635], color="#CBD5E1", linewidth=0.55)

    # Four concrete real loci from E2, E3, and E4
    traces = [
        (
            "TET2 (10%, 30×)\nchr4:105275795 T>G",
            "1 frag",
            "1 HC",
            "∅",
            "Low support",
            "#F8FAFC",
            C_GRAY,
        ),
        (
            "NOTCH4 (ALT)\nchr6:32198467 GG>AA",
            "14 frags",
            "0 HC (ρ₀=1)",
            "∅",
            "ALT MAPQ=0",
            "#FEF5E7",
            C_VERMIL,
        ),
        (
            "TET2 (10%, 180×)\nchr4:105275795 T>G",
            "7 frags",
            "7 HC",
            "AF 3.5% Q118",
            "AF cutoff",
            "#FFF8E7",
            C_ORANGE,
        ),
        (
            "SEQC2 chr22\n20270313 CC>TT",
            "N/A\n(BAM-only)",
            "17 TT, 76 CC\n(0 split-ALT)",
            "MNV PASS",
            "MNV trap (cis)",
            "#E8F6F1",
            C_GREEN,
        ),
    ]
    y_row = 0.488
    for loc_s, c_fq, c_bm, c_vcf, mech, row_bg, badge_col in traces:
        rect = Rectangle((0.01, y_row), 0.98, 0.125, facecolor=row_bg, edgecolor="#D0D7DE", linewidth=0.5)
        ax_a.add_patch(rect)
        ax_a.text(0.02, y_row + 0.062, loc_s, ha="left", va="center", fontsize=4.85, fontweight="bold", color=C_DARK, linespacing=1.18)
        ax_a.text(0.395, y_row + 0.062, c_fq, ha="center", va="center", fontsize=4.95, color=C_DARK)
        ax_a.text(0.555, y_row + 0.062, c_bm, ha="center", va="center", fontsize=4.95, color=C_DARK)
        ax_a.text(0.725, y_row + 0.062, c_vcf, ha="center", va="center", fontsize=4.85, color=C_DARK)
        _draw_box(ax_a, 0.822, y_row + 0.022, 0.16, 0.081, mech, fc=badge_col, ec=badge_col, lw=0.4, fs=4.75, bold=True, tc="white", radius=0.016)
        y_row -= 0.145

    ax_a.text(
        0.01,
        0.005,
        "Same TET2 locus shifts Low support (30×) → AF cutoff (180×); cis phase decoupled.",
        ha="left",
        va="bottom",
        fontsize=4.65,
        style="italic",
        color=C_GRAY,
    )

    # =========================================================================
    # Panel (b): Base-Level 3-Block Pigeonhole Guard on Real GRCh38 ZFHX3 Locus
    # =========================================================================
    ax_b = fig.add_subplot(gs_top[1])
    ax_b.set_xlim(0, 1.0)
    ax_b.set_ylim(0, 1.0)
    ax_b.axis("off")
    ax_b.set_title("(b) 3-block guard catches ZFHX3 repeat hit (0 FN, k≤2)", loc="left", fontsize=8.0, pad=5)

    # Exact GRCh38 25-bp P_alt for ZFHX3 chr16:72796532 TGGGGGTGGA>T
    p_alt_seq = "CGCTGCCGGAAGTGGGGGTGGAGGG"  # B1[0:8]=CGCTGCCG, B2[8:17]=GAAGTGGGG (core T at idx 12), B3[17:25]=GTGGAGGG
    read_seq =  "CGGTGCCGCAAGTGGGGGTGGAGGG"  # 2 flank mismatches: idx 2 (C->G) in B1, idx 8 (G->C) in B2 -> B3 verbatim!
    mm_idx = {2, 8}

    x0_seq = 0.148
    dx = 0.0336
    # Block headers above P_alt
    blocks = [
        (0, 8, "B1 (8 bp)", "#D6EAF8", C_BLUE),
        (8, 17, "B2 (core T + 8 bp)", "#FADBD8", C_VERMIL),
        (17, 25, "B3 (8 bp)", "#D1F2EB", C_GREEN),
    ]
    for s_i, e_i, b_lbl, b_fc, b_ec in blocks:
        bx = x0_seq + s_i * dx
        bw = (e_i - s_i) * dx - 0.004
        _draw_box(ax_b, bx, 0.875, bw, 0.075, b_lbl, fc=b_fc, ec=b_ec, lw=0.7, fs=4.9, bold=True, tc=b_ec, radius=0.012)

    def _draw_dna_row(y_bot, h_cell, label, seq, mode="p_alt"):
        ax_b.text(0.136, y_bot + h_cell / 2.0, label, ha="right", va="center", fontsize=4.9, fontweight="bold", color=C_DARK, linespacing=1.1)
        for i, ch in enumerate(seq):
            cx = x0_seq + i * dx
            if mode == "p_alt":
                if i == 12:
                    fc, ec, tc = C_VERMIL, C_VERMIL, "white"
                elif i < 8:
                    fc, ec, tc = "#EBF5FB", C_BLUE, C_DARK
                elif i < 17:
                    fc, ec, tc = "#FDEDEC", C_VERMIL, C_DARK
                else:
                    fc, ec, tc = "#E8F8F5", C_GREEN, C_DARK
            elif mode == "read":
                if i in mm_idx:
                    fc, ec, tc = C_VERMIL, C_VERMIL, "white"
                elif i >= 17:
                    fc, ec, tc = "#D1F2EB", C_GREEN, C_DARK
                else:
                    fc, ec, tc = "#F8FAFC", "#CBD5E1", C_DARK
            else:  # exact WT collision
                fc, ec, tc = "#FADBD8" if i == 12 else "#FEF2F2", C_VERMIL, C_VERMIL if i == 12 else C_DARK
            r = Rectangle((cx, y_bot), dx - 0.003, h_cell, facecolor=fc, edgecolor=ec, linewidth=0.55)
            ax_b.add_patch(r)
            ax_b.text(cx + (dx - 0.003) / 2.0, y_bot + h_cell / 2.0, ch, ha="center", va="center",
                      fontsize=5.3, family="monospace", fontweight="bold", color=tc)

    # Row 1: Target P_alt
    _draw_dna_row(0.755, 0.095, "ZFHX3\nP_alt (25bp)", p_alt_seq, mode="p_alt")
    # Row 2: Read with k=2 flank mismatches -> B3 exact match
    _draw_dna_row(0.575, 0.095, "Read\n(k = 2 mm)", read_seq, mode="read")
    # Highlight B3 verbatim match frame on read
    b3_x = x0_seq + 17 * dx - 0.003
    b3_w = 8 * dx + 0.003
    ax_b.add_patch(Rectangle((b3_x, 0.568), b3_w, 0.109, fill=False, edgecolor=C_GREEN, linewidth=1.25))
    ax_b.text(0.565, 0.515, "2 flank mismatches (red) ⇒ B3 matches verbatim (Prop. 1: 0 FN)", ha="center", va="center", fontsize=5.0, style="italic", color=C_GREEN, fontweight="bold")

    # Row 3: Exact GRCh38 local wild-type collision at chr16:72796520
    _draw_dna_row(0.325, 0.095, "WT GRCh38\nchr16:72796520", p_alt_seq, mode="wt")
    ax_b.add_patch(Rectangle((x0_seq - 0.003, 0.318), 25 * dx + 0.003, 0.109, fill=False, edgecolor=C_VERMIL, linewidth=1.15, linestyle="--"))
    ax_b.text(0.565, 0.258, "Exact tandem-repeat hit in R(e) (d_alt = 0) ⇒ S_FQ = None (blocks 383 false reads)", ha="center", va="center", fontsize=4.95, fontweight="bold", color=C_VERMIL)

    # Bottom compact 3-way guard outcome strip
    _draw_box(ax_b, 0.01, 0.025, 0.305, 0.165, "d_alt = 0 in R(e)\nReject probe → None\n(e.g. ZFHX3, VHL)", fc="#FDEDEC", ec=C_VERMIL, fs=4.9, bold=True)
    _draw_box(ax_b, 0.345, 0.025, 0.31, 0.165, "d_alt ∈ {1,2}, < d_ref\nDemote to exact-only\n(e.g. MED12 poly-Q)", fc="#FEF5E7", ec=C_ORANGE, fs=4.9, bold=True)
    _draw_box(ax_b, 0.685, 0.025, 0.305, 0.165, "No WT collision\nCompetitive fuzzy (k≤2)\nQNAME fragment dedup", fc="#E8F8F5", ec=C_GREEN, fs=4.9, bold=True)

    # =========================================================================
    # Panel (c): Archived Replay Attribution (Fixed Sets, incl. Flat CleanTP)
    # =========================================================================
    ax1 = fig.add_subplot(gs_bot[0])
    sub = e1r["attribution_126_fixed_sets"]["subset_accuracies"]
    tiers = [
        ("T1_VCF_Only", "T1\nVCF"),
        ("T2_VCF_BAM", "T2\n+BAM"),
        ("T3_VCF_FASTQ", "T3\n+FQ"),
        ("Flat_MultiLabel_CleanTP", "Flat\nCleanTP"),
        ("T4_RealData_NoL2", "T4\nNo-L2"),
        ("T4_Full_5Layer_SimQC", "T4\n+L2"),
    ]
    x = np.arange(len(tiers))
    w = 0.25
    y_all = [sub["all_126_scheduled"][k]["accuracy_pct"] for k, _ in tiers]
    y_112 = [sub["non_injection_112_realdata_relevant"][k]["accuracy_pct"] for k, _ in tiers]
    y_98 = [sub["snv_single_caller_chain_98"][k]["accuracy_pct"] for k, _ in tiers]

    b1 = ax1.bar(x - w, y_all, w, label="All scheduled (n=126)", color=C_BLUE, edgecolor="white", linewidth=0.5)
    b2 = ax1.bar(x, y_112, w, label="Excl. 14 inj. fails (n=112)", color=C_GREEN, edgecolor="white", linewidth=0.5)
    b3 = ax1.bar(x + w, y_98, w, label="Single-caller SNV (n=98)", color=C_ORANGE, edgecolor="white", linewidth=0.5)

    for bi, bars in enumerate((b1, b2, b3)):
        for ji, bar in enumerate(bars):
            h = bar.get_height()
            dy = 1.6 if not (ji == 5 and bi == 1) else 7.4
            ax1.text(
                bar.get_x() + bar.get_width() / 2.0,
                h + dy,
                f"{h:.0f}",
                ha="center",
                va="bottom",
                fontsize=5.4,
                color=C_DARK,
            )

    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for _, lbl in tiers], fontsize=6.5)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylim(0, 126)
    ax1.set_ylabel("Attribution accuracy (%)", fontsize=7.5)
    ax1.set_title("(c) Added layers lift accuracy 44% → 87% (98% +L2)", loc="left", fontsize=7.9, pad=6)
    ax1.grid(axis="y", linestyle="--", alpha=0.35, linewidth=0.6)
    ax1.legend(frameon=False, loc="upper left", fontsize=6.2, ncol=1)

    # =========================================================================
    # Panel (d): Held-Out 76 BAM-Supported Indels Probe Ablation (All 6 Modes)
    # =========================================================================
    ax2 = fig.add_subplot(gs_bot[1])
    cnts = e1r["heldout76_counts_all_6_strategies"]
    methods = [
        ("exact_12", "Exact-only (12 bp)", C_SKY),
        ("fuzzy_12", "Unguarded fz (12 bp)", C_VERMIL),
        ("repeat_mask_12", "Repeat-mask (12 bp)", C_GRAY),
        ("guarded_12", "Guarded (12 bp, prim.)", C_BLUE),
        ("exact_15", "Exact-only (15 bp)", C_ORANGE),
        ("guarded_15", "Guarded (15 bp, sens.)", C_GREEN),
    ]
    y_pos = np.arange(len(methods))
    eval_pct = [100.0 * cnts[k]["n_evaluable"] / 76.0 for k, _, _ in methods]
    ret_e2e = [100.0 * cnts[k]["pos_retained_e2e"] / 76.0 for k, _, _ in methods]
    fp_n = [cnts[k]["neg_fp_loci"] for k, _, _ in methods]
    ev_n = [cnts[k]["n_evaluable"] for k, _, _ in methods]
    pos_n = [cnts[k]["pos_retained_e2e"] for k, _, _ in methods]
    cols = [c for _, _, c in methods]

    h_bar = 0.36
    ax2.barh(y_pos + h_bar / 2, eval_pct, h_bar, color=cols, alpha=0.30, edgecolor=cols, linewidth=0.75)
    ax2.barh(y_pos - h_bar / 2, ret_e2e, h_bar, color=cols, alpha=0.92, edgecolor="white", linewidth=0.5)

    for i in range(len(methods)):
        t = ax2.text(
            102.5,
            y_pos[i],
            f"{pos_n[i]}/76 ({ret_e2e[i]:.1f}%) | FP {fp_n[i]}/{ev_n[i]}",
            va="center",
            ha="left",
            fontsize=5.9,
            color=C_DARK,
            fontweight="bold" if i in (3, 4, 5) else "normal",
        )
        t.set_clip_on(False)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([lbl for _, lbl, _ in methods], fontsize=6.5)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 100)
    ax2.set_xticks([0, 25, 50, 75, 100])
    ax2.set_xlabel("Share of 76 held-out indels (%)", fontsize=7.5)
    ax2.set_title("(d) Guarded 12 bp doubles repeat-mask retention", loc="left", fontsize=7.9, pad=16)
    ax2.grid(axis="x", linestyle="--", alpha=0.35, linewidth=0.6)
    legend_handles = [
        Patch(facecolor="#9CA3AF", alpha=0.35, edgecolor="#6B7280", linewidth=0.8, label="Evaluable (%)"),
        Patch(facecolor="#4B5563", alpha=0.92, edgecolor="white", linewidth=0.5, label="Pos. retention (%)"),
    ]
    ax2.legend(handles=legend_handles, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=2, fontsize=6.2, handlelength=1.2, columnspacing=0.8)

    _save(fig, "fig1_architecture_probes")


def render_fig2(e2_orig: dict[str, Any], e2r: dict[str, Any]) -> None:
    """Figure 2: StressGrid 540-run Physical Support vs Conditional Recall, 5-State AFxQUAL, & FreeBayes Depth Inversion."""
    fig = plt.figure(figsize=(7.2, 5.65))
    gs = gridspec.GridSpec(2, 2, height_ratios=[0.96, 1.0], width_ratios=[1.0, 1.0], hspace=0.64, wspace=0.30)

    purities = [0.10, 0.25, 0.60]
    depths = [30, 80, 180]
    c_int = e2r["cells_exact_integers"]
    c_boot = e2_orig["cells"]

    def _mat(getter):
        m = np.zeros((3, 3))
        for i, p in enumerate(purities):
            for j, d in enumerate(depths):
                tag = f"p{int(round(p*100)):02d}_d{d:03d}"
                m[i, j] = getter(c_int[tag])
        return m

    gs_top = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=gs[0, :], width_ratios=[1.0, 1.0, 1.0, 0.075], wspace=0.22)
    m_fq = _mat(lambda c: c["fq_support_pct_all"])
    m_lf = _mat(lambda c: c["lf_op_a_cond_fq_pct"])
    m_fb = _mat(lambda c: c["fb_qual_a_cond_fq_pct"])

    # Unified sequential YlGnBu colormap across (a), (b), (c) sharing one common colorbar
    panels = [
        (m_fq, "(a) FASTQ support hits 97.3%\n(10% / 180×; n=740/cell)"),
        (m_lf, "(b) LoFreq OP_A stalls at 50.0%\n(recall | sup., QUAL≥20, AF≥4%)"),
        (m_fb, "(c) FreeBayes QUAL_A collapses\n(recall | sup., QUAL≥0.0101)"),
    ]
    im_last = None
    for idx, (mat, title) in enumerate(panels):
        ax = fig.add_subplot(gs_top[idx])
        im_last = ax.imshow(mat, vmin=0, vmax=100, cmap="YlGnBu", aspect="auto")
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(["30×", "80×", "180×"])
        ax.set_yticks([0, 1, 2])
        if idx == 0:
            ax.set_yticklabels(["10%", "25%", "60%"])
            ax.set_ylabel("Tumour purity")
        else:
            ax.set_yticklabels([])
        ax.set_xlabel("Sequencing depth")
        ax.set_title(title, loc="left", fontsize=6.9, pad=5)
        for i in range(3):
            for j in range(3):
                val = mat[i, j]
                txt_col = "white" if val > 58 else C_DARK
                ax.text(j, i, f"{val:.1f}%", ha="center", va="center", color=txt_col, fontsize=7.1, fontweight="bold")
    cax = fig.add_subplot(gs_top[3])
    cbar = fig.colorbar(im_last, cax=cax)
    cbar.set_label("Rate (%)", fontsize=7.0)
    cbar.ax.tick_params(labelsize=6.4)

    # Panel D: Exact 5-state pre-threshold LoFreq AF x QUAL decomposition at p=0.10
    ax_d = fig.add_subplot(gs[1, 0])
    p10_tags = ["p10_d030", "p10_d080", "p10_d180"]
    x_d = np.arange(3)
    s_pass = np.array([c_int[t]["lofreq_5state_op_a"]["pass_both_af_and_qual"] for t in p10_tags]) / 7.4
    s_af = np.array([c_int[t]["lofreq_5state_op_a"]["fail_af_only"] for t in p10_tags]) / 7.4
    s_miss = np.array([c_int[t]["lofreq_5state_op_a"]["candidate_not_emitted"] for t in p10_tags]) / 7.4

    ax_d.bar(x_d, s_pass, 0.52, label="Pass both (OP_A)", color=C_BLUE)
    ax_d.bar(x_d, s_af, 0.52, bottom=s_pass, label="Fail AF only (QUAL≥20, AF<4%)", color=C_ORANGE)
    ax_d.bar(x_d, s_miss, 0.52, bottom=s_pass + s_af, label="No matching pre-thr. record", color="#D5D8DC")

    ax_d.text(2, s_pass[2] / 2, f"360\n({s_pass[2]:.1f}%)", ha="center", va="center", color="white", fontsize=6.5, fontweight="bold")
    ax_d.text(2, s_pass[2] + s_af[2] / 2, f"230\n({s_af[2]:.1f}%)", ha="center", va="center", color=C_DARK, fontsize=6.5, fontweight="bold")
    ax_d.text(2, s_pass[2] + s_af[2] + s_miss[2] / 2, "150", ha="center", va="center", color=C_DARK, fontsize=6.3)

    opb_vals = [c_int[t]["lf_op_b_pct"] for t in p10_tags]
    ax_d.plot(x_d, opb_vals, marker="D", color=C_VERMIL, linewidth=1.35, markersize=4.6, label="OP_B (AF≥2%, QUAL≥15)")
    ax_d.annotate("OP_B: 79.1%\n(+30.4 pp)", xy=(2, opb_vals[2]), xytext=(0.82, 74),
                  arrowprops=dict(arrowstyle="->", color=C_VERMIL, lw=0.95), fontsize=6.4, color=C_VERMIL, fontweight="bold")

    ax_d.set_xticks(x_d)
    ax_d.set_xticklabels(["10% / 30×", "10% / 80×", "10% / 180×"])
    ax_d.set_yticks([0, 20, 40, 60, 80, 100])
    ax_d.set_ylim(0, 106)
    ax_d.set_ylabel("Share of 740 truth events (%)")
    ax_d.set_title("(d) 60.5% of misses fail AF≥4% alone (0 QUAL)", loc="left", fontsize=7.5, pad=22)
    ax_d.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.005), ncol=2, fontsize=5.7, handlelength=1.2, columnspacing=0.7)
    ax_d.grid(axis="y", linestyle="--", alpha=0.35, linewidth=0.6)

    # Panel E: FreeBayes Depth-Inversion Trajectory at p=25% with 60-template Bootstrap 95% CIs
    ax_e = fig.add_subplot(gs[1, 1])
    p25_tags = ["p25_d030", "p25_d080", "p25_d180"]
    series = [
        ("fq_support_rate_all", "FASTQ support", C_BLUE, "--", "o"),
        ("fb_ao5_af4_exact_overall", "FreeBayes AO≥5 & AF≥4%", C_GREEN, "-", "s"),
        ("fb_qual_a_exact_overall", "FreeBayes QUAL≥0.0101", C_VERMIL, "-", "^"),
        ("fb_qual_20_exact_overall", "FreeBayes QUAL≥20", C_GRAY, ":", "v"),
    ]
    for key, lbl, col, ls, mk in series:
        pts = [100.0 * c_boot[t]["cluster_bootstrap_60tpl_ci95"][key][0] for t in p25_tags]
        los = [100.0 * (c_boot[t]["cluster_bootstrap_60tpl_ci95"][key][0] - c_boot[t]["cluster_bootstrap_60tpl_ci95"][key][1]) for t in p25_tags]
        his = [100.0 * (c_boot[t]["cluster_bootstrap_60tpl_ci95"][key][2] - c_boot[t]["cluster_bootstrap_60tpl_ci95"][key][0]) for t in p25_tags]
        ax_e.errorbar(depths, pts, yerr=[los, his], color=col, linestyle=ls, marker=mk, markersize=4.6, capsize=2.6, linewidth=1.35, label=lbl)

    ax_e.annotate("Inversion: −9.5 pp\n(95% CI −11.9 to −7.2)", xy=(180, 13.5), xytext=(78, 30),
                  arrowprops=dict(arrowstyle="->", color=C_VERMIL, lw=1.0), fontsize=6.1, color=C_VERMIL, fontweight="bold")
    ax_e.text(
        186,
        54,
        "Eq. (8) crossover:\nv ≈ 12.5% < v* (15–17%)\n⇒ E[LLR] < 0 as D↑",
        ha="right",
        va="center",
        fontsize=5.6,
        color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#FEF2F2", edgecolor=C_VERMIL, linewidth=0.65),
    )
    ax_e.set_xticks(depths)
    ax_e.set_xticklabels(["30×", "80×", "180×"])
    ax_e.set_xlim(15, 195)
    ax_e.set_yticks([0, 20, 40, 60, 80, 100])
    ax_e.set_ylim(0, 106)
    ax_e.set_xlabel("Sequencing depth (at 25% purity)")
    ax_e.set_ylabel("Recall / Support (% ± 95% CI)")
    ax_e.set_title("(e) Diploid QUAL drops −9.5 pp with depth (Eq. 8)", loc="left", fontsize=7.4, pad=22)
    ax_e.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.005), ncol=2, fontsize=5.7, handlelength=1.4, columnspacing=0.7)
    ax_e.grid(axis="y", linestyle="--", alpha=0.35, linewidth=0.6)

    _save(fig, "fig2_stressgrid_mechanisms")


def render_fig3(e3r: dict[str, Any], e4r: dict[str, Any]) -> None:
    """Figure 3: Wet-Lab SEQC2 Same-Mode Atomised Recall + Atomised FP/Mb & Symmetric MNV Trap."""
    fig = plt.figure(figsize=(7.2, 3.45))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.26, 1.0], wspace=0.45)

    by_pc = {(r["pair_id"], r["caller"]): r for r in e3r["dual_scoring_63_rows"]}

    ax1 = fig.add_subplot(gs[0])
    sel_tum = [
        ("Extended_SPP_80X_10pct_vs_rep3", "Ext 80×\n10%"),
        ("Extended_SPP_80X_20pct_vs_rep3", "Ext 80×\n20%"),
        ("Extended_SPP_80X_100pct_vs_rep3", "Ext 80×\n100%"),
        ("Primary_SPP_200X_10pct_vs_rep3", "Pr 200×\n10%"),
        ("Primary_SPP_200X_100pct_vs_rep3", "Pr 200×\n100%"),
        ("WES_IM5_FD_T1_vs_N1", "WES\nIM5"),
    ]
    x = np.arange(len(sel_tum))
    w = 0.26
    callers = [
        ("gatk_mutect2", "GATK Mutect2", C_BLUE),
        ("lofreq_somatic", "LoFreq somatic", C_ORANGE),
        ("vardict_paired_strong", "VarDictJava", C_VERMIL),
    ]
    for ci, (ck, clbl, ccol) in enumerate(callers):
        offs = (ci - 1) * w
        # Strictly same-scoring-object (atomised recall paired with atomised FP/Mb!)
        rec_at = [by_pc[(pid, ck)]["atomised_recall_pct"] for pid, _ in sel_tum]
        fp_mb_at = [by_pc[(pid, ck)]["atomised_fp_per_mb"] for pid, _ in sel_tum]
        bars = ax1.bar(x + offs, rec_at, w, label=clbl, color=ccol, edgecolor="white", linewidth=0.5)
        for bi, bar in enumerate(bars):
            h = bar.get_height()
            fpm = fp_mb_at[bi]
            ftxt = f"{fpm:.1f}" if fpm < 10 else f"{fpm:.0f}"
            ax1.text(
                bar.get_x() + bar.get_width() / 2.0,
                h + 1.8,
                ftxt,
                ha="center",
                va="bottom",
                fontsize=5.3,
                color=ccol,
                fontweight="bold",
                rotation=90,
            )

    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for _, lbl in sel_tum], fontsize=6.5)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylim(0, 128)
    ax1.text(0.02, 0.96, "Bar labels: atomised FP/Mb", transform=ax1.transAxes, ha="left", va="top", fontsize=6.0, style="italic", color=C_GRAY)
    ax1.set_ylabel("Atomised high-confidence recall (%)")
    ax1.set_title("(a) Atomisation clears Mutect2 FPs; VarDict inflates", loc="left", fontsize=7.3, pad=18)
    ax1.grid(axis="y", linestyle="--", alpha=0.35, linewidth=0.6)
    ax1.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=3, fontsize=6.0, handlelength=1.2, columnspacing=0.8)

    # Panel B: Symmetric Bidirectional MNV Representation Trap (0-100% axis + external right labels)
    ax2 = fig.add_subplot(gs[1])
    mnv94 = e4r["v3_main_94mnv_lofreq_exact_ledger_summary"]
    lf_94_complete = 100.0 * mnv94["lofreq_op_a_constituent_status"]["complete_recovery"] / 94.0
    cats = [
        "V3_Main MNVs\nLoFreq (n=94)",
        "V3_Main MNVs\nFreeBayes (n=94)",
        "SEQC2 Pr 200×\nMutect2 (n=16)",
        "SEQC2 Ext 80×\nMutect2 (n=91)",
        "SEQC2 Ext 80×\nVarDict (n=91)",
    ]
    exact_v = [
        0.0,
        100.0 * 82 / 94.0,
        by_pc[("Primary_SPP_200X_100pct_vs_rep3", "gatk_mutect2")]["exact_recall_pct"],
        by_pc[("Extended_SPP_80X_100pct_vs_rep3", "gatk_mutect2")]["exact_recall_pct"],
        by_pc[("Extended_SPP_80X_100pct_vs_rep3", "vardict_paired_strong")]["exact_recall_pct"],
    ]
    atom_v = [
        lf_94_complete,
        100.0 * 82 / 94.0,
        by_pc[("Primary_SPP_200X_100pct_vs_rep3", "gatk_mutect2")]["atomised_recall_pct"],
        by_pc[("Extended_SPP_80X_100pct_vs_rep3", "gatk_mutect2")]["atomised_recall_pct"],
        by_pc[("Extended_SPP_80X_100pct_vs_rep3", "vardict_paired_strong")]["atomised_recall_pct"],
    ]
    y2 = np.arange(len(cats))
    h2 = 0.34
    ax2.barh(y2 - h2 / 2, exact_v, h2, label="Exact record", color=C_GRAY, alpha=0.85)
    ax2.barh(y2 + h2 / 2, atom_v, h2, label="Full constituent / atom.", color=C_GREEN, alpha=0.92)
    for i in range(len(cats)):
        delta = atom_v[i] - exact_v[i]
        lbl_t = f"+{delta:.1f} pp" if delta > 0.1 else "0.0 pp"
        t = ax2.text(102.5, y2[i], lbl_t, va="center", ha="left", fontsize=6.1,
                     color=C_VERMIL if delta > 0.1 else C_DARK, fontweight="bold" if delta > 0.1 else "normal")
        t.set_clip_on(False)

    ax2.axhline(1.5, color=C_DARK, linestyle=":", linewidth=0.85, alpha=0.65)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(cats, fontsize=6.4)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 100)
    ax2.set_xticks([0, 25, 50, 75, 100])
    ax2.set_xlabel("Recall (%)")
    ax2.set_title("(b) Exact matching causes a symmetric MNV trap", loc="left", fontsize=7.3, pad=18)
    ax2.grid(axis="x", linestyle="--", alpha=0.35, linewidth=0.6)
    ax2.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=2, fontsize=6.0, handlelength=1.2, columnspacing=0.8)

    _save(fig, "fig3_seqc2_wetlab_mnv")


def render_fig4(e4r: dict[str, Any]) -> None:
    """Figure 4: CNVkit All-Class PPV vs Recall & Equal-Budget Dual-Scale Cohort Yield."""
    fig = plt.figure(figsize=(7.2, 3.40))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.10, 1.0], wspace=0.40)

    # Panel A: CNVkit Selected-Factor Intervention using ALL-CLASS 4x4 PPV!
    ax1 = fig.add_subplot(gs[0])
    cnv = e4r["cnvkit_full_class_4x4_table"]
    arms = [
        ("b0", "b0\nDiploid\nPoN"),
        ("b1a", "b1a\nNaive -y\n(no PAR1)"),
        ("b1b", "b1b\nSex+PAR1\nPoN"),
        ("b2a", "b2a\n+Tuned\nthreshold"),
    ]
    x = np.arange(len(arms))
    w = 0.26
    hom_ppv = [cnv[k]["homdel_ppv_all_classes_pct"] for k, _ in arms]
    amp_ppv = [cnv[k]["amp_ppv_all_classes_pct"] for k, _ in arms]
    hom_rec = [cnv[k]["homdel_recall_measurable_pct"] for k, _ in arms]

    b1 = ax1.bar(x - w, hom_ppv, w, label="All-class HOMDEL PPV", color=C_BLUE)
    b2 = ax1.bar(x, amp_ppv, w, label="AMP PPV", color=C_GREEN)
    b3 = ax1.bar(x + w, hom_rec, w, label="HOMDEL rec.", color=C_ORANGE)

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax1.text(bar.get_x() + bar.get_width() / 2.0, h + 1.5, f"{h:.1f}", ha="center", va="bottom", fontsize=5.5, color=C_DARK)

    ax1.annotate(
        "6,323 chrX\nHOMDEL FPs",
        xy=(0 - w - 0.04, 13.5),
        xytext=(-0.54, 108),
        arrowprops=dict(arrowstyle="->", color=C_VERMIL, lw=0.95, connectionstyle="arc3,rad=0.12"),
        fontsize=5.7,
        color=C_VERMIL,
        fontweight="bold",
    )
    ax1.annotate(
        "496/496 CRLF2\nPAR1 AMP FPs",
        xy=(1, 67.5),
        xytext=(0.66, 108),
        arrowprops=dict(arrowstyle="->", color=C_VERMIL, lw=0.95),
        fontsize=5.7,
        color=C_VERMIL,
        fontweight="bold",
    )

    ax1.annotate(
        "−17.3 pp\nrecall",
        xy=(3 + w, 72.0),
        xytext=(2.82, 108),
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=0.9),
        fontsize=5.6,
        color=C_ORANGE,
        fontweight="bold",
    )
    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for _, lbl in arms], fontsize=6.6)
    ax1.set_xlim(-0.62, 3.55)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylim(0, 128)
    ax1.set_ylabel("Metric (%) on V3_Main (n=500)")
    ax1.set_title("(a) Sex+PAR1 PoN lifts HOMDEL PPV 5.6% → 88.5%", loc="left", fontsize=7.4, pad=18)
    ax1.grid(axis="y", linestyle="--", alpha=0.35, linewidth=0.6)
    ax1.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.03, 1.005), ncol=3, fontsize=5.6, handlelength=1.1, columnspacing=0.6)

    # Panel B: Equal-Budget 4-Arm Yield showing BOTH 10-sample block & full 100-sample arm scales!
    ax2 = fig.add_subplot(gs[1])
    mc10 = e4r["mc10_dual_scale_yield"]
    mc10_arms = [
        ("ArmA_RealReplay", "RealReplay", C_DARK),
        ("ArmB_NaiveRandom", "NaiveRandom", C_GRAY),
        ("ArmC_ParametricV3", "ParametricV3", C_BLUE),
        ("ArmD_TargetedHardCase", "Targeted\nHardCase", C_GREEN),
    ]
    y2 = np.arange(len(mc10_arms))
    means = [mc10[k]["block10_yield_per_gb_mean_sd"][0] for k, _, _ in mc10_arms]
    sds = [mc10[k]["block10_yield_per_gb_mean_sd"][1] for k, _, _ in mc10_arms]
    full_n = [mc10[k]["full_arm100_unique_named_scenarios"] for k, _, _ in mc10_arms]
    cls_n = [mc10[k]["failure_classes_triggered"] for k, _, _ in mc10_arms]
    cols = [c for _, _, c in mc10_arms]

    ax2.barh(y2, means, xerr=sds, height=0.50, color=cols, alpha=0.9, capsize=3, error_kw={"lw": 1.0, "ecolor": C_DARK})
    for i, m in enumerate(means):
        ax2.text(
            m + sds[i] + 0.35,
            y2[i],
            f"{m:.2f}±{sds[i]:.2f}/Gb\narm: {full_n[i]} ({cls_n[i]}/7 cls)",
            va="center",
            ha="left",
            fontsize=5.9,
            color=C_DARK,
            fontweight="bold" if i in (0, 3) else "normal",
        )

    ax2.set_yticks(y2)
    ax2.set_yticklabels([lbl for _, lbl, _ in mc10_arms], fontsize=6.8)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 19.8)
    ax2.set_xlabel("10-sample block scenarios / Gb (arm unique right)")
    ax2.set_title("(b) Yield reverses across 10-sample vs. full-arm scales", loc="left", fontsize=7.4, pad=18)
    ax2.grid(axis="x", linestyle="--", alpha=0.35, linewidth=0.6)

    _save(fig, "fig4_multimodality_cohort")


def main() -> int:
    e1r = json.loads((REV1_DIR / "e1_rev1_summary.json").read_text(encoding="utf-8"))
    e2_orig = json.loads((ORIG_DIR / "exp2_stressgrid_full540.json").read_text(encoding="utf-8"))
    e2r = json.loads((REV1_DIR / "e2_rev1_summary.json").read_text(encoding="utf-8"))
    e3r = json.loads((REV1_DIR / "e3_rev1_summary.json").read_text(encoding="utf-8"))
    e4r = json.loads((REV1_DIR / "e4_rev1_summary.json").read_text(encoding="utf-8"))

    render_fig1(e1r)
    render_fig2(e2_orig, e2r)
    render_fig3(e3r, e4r)
    render_fig4(e4r)
    print("[FIGURES COMPLETE] Rendered all 4 PDF+PNG figures into figures/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
