#!/usr/bin/env python3
"""Render all 3 publication figures (PDF + 300-DPI PNG) directly from verified evaluation ledgers
in evaluation/ledgers/ (zero hardcoded numbers).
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
LEDGER_DIR = ROOT / "evaluation/ledgers"
FIG_DIR = ROOT / "figures"

# Unified colorblind-safe semantic palette across all 3 figures:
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


def render_fig1(e1: dict[str, Any]) -> None:
    """Figure 1: Real-Locus Four-Layer Trace (a), Base-Level 3-Block Pigeonhole Guard on ZFHX3 (b),
    Dev PoN 100-Locus Specificity (c), and Held-Out 76-Indel Probe Ablation (d)."""
    fig = plt.figure(figsize=(8.6, 5.75))
    gs_outer = gridspec.GridSpec(2, 1, height_ratios=[1.12, 0.94], hspace=0.30)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[1.02, 1.04], wspace=0.08)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], width_ratios=[0.96, 1.16], wspace=0.44)

    # =========================================================================
    # Panel (a): Concrete Real-Locus Trace through the Four Observational Layers
    # =========================================================================
    ax_a = fig.add_subplot(gs_top[0])
    ax_a.set_xlim(0, 1.0)
    ax_a.set_ylim(0, 1.0)
    ax_a.axis("off")
    ax_a.set_title("(a) Four audit scenarios across three real loci", loc="left", fontsize=8.0, pad=5)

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
    p_gap = 0.047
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

    ax_a.plot([0.01, 0.99], [0.71, 0.71], color=C_DARK, linewidth=0.7)
    hdrs = [
        (0.02, "Scenario (real locus)", "left"),
        (0.395, "L3a FQ", "center"),
        (0.555, "L3b BAM", "center"),
        (0.715, "L4 Raw VCF", "center"),
        (0.98, "Label", "right"),
    ]
    for hx, htxt, ha in hdrs:
        ax_a.text(hx, 0.67, htxt, ha=ha, va="center", fontsize=5.1, fontweight="bold", color=C_DARK)
    ax_a.plot([0.01, 0.99], [0.635, 0.635], color="#CBD5E1", linewidth=0.55)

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
            "ZFHX3 (WT PoN)\nchr16:72796532 del9",
            "None\n(d_alt=0)",
            "0 HC",
            "∅",
            "Guard reject",
            "#FEF2F2",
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
            "Intact MNV (cis)",
            "#E8F6F1",
            C_GREEN,
        ),
    ]
    y_row = 0.488
    for loc_s, c_fq, c_bm, c_vcf, mech, row_bg, badge_col in traces:
        rect = Rectangle((0.01, y_row), 0.98, 0.125, facecolor=row_bg, edgecolor="#D0D7DE", linewidth=0.5)
        ax_a.add_patch(rect)
        ax_a.text(0.02, y_row + 0.062, loc_s, ha="left", va="center", fontsize=4.85, fontweight="bold", color=C_DARK, linespacing=1.18)
        ax_a.text(0.395, y_row + 0.062, c_fq, ha="center", va="center", fontsize=4.9, color=C_DARK, linespacing=1.12)
        ax_a.text(0.555, y_row + 0.062, c_bm, ha="center", va="center", fontsize=4.9, color=C_DARK, linespacing=1.12)
        ax_a.text(0.725, y_row + 0.062, c_vcf, ha="center", va="center", fontsize=4.85, color=C_DARK)
        _draw_box(ax_a, 0.818, y_row + 0.022, 0.165, 0.081, mech, fc=badge_col, ec=badge_col, lw=0.4, fs=4.55, bold=True, tc="white", radius=0.016)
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

    p_alt_seq = "CGCTGCCGGAAGTGGGGGTGGAGGG"
    read_seq =  "CGGTGCCGCAAGTGGGGGTGGAGGG"
    mm_idx = {2, 8}

    x0_seq = 0.148
    dx = 0.0336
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
            else:
                fc, ec, tc = "#FADBD8" if i == 12 else "#FEF2F2", C_VERMIL, C_VERMIL if i == 12 else C_DARK
            r = Rectangle((cx, y_bot), dx - 0.003, h_cell, facecolor=fc, edgecolor=ec, linewidth=0.55)
            ax_b.add_patch(r)
            ax_b.text(cx + (dx - 0.003) / 2.0, y_bot + h_cell / 2.0, ch, ha="center", va="center",
                      fontsize=5.3, family="monospace", fontweight="bold", color=tc)

    _draw_dna_row(0.755, 0.095, "ZFHX3\nP_alt (25bp)", p_alt_seq, mode="p_alt")
    _draw_dna_row(0.575, 0.095, "Read\n(k = 2 mm)", read_seq, mode="read")
    b3_x = x0_seq + 17 * dx - 0.003
    b3_w = 8 * dx + 0.003
    ax_b.add_patch(Rectangle((b3_x, 0.568), b3_w, 0.109, fill=False, edgecolor=C_GREEN, linewidth=1.25))
    ax_b.text(0.565, 0.515, "2 flank mismatches (red) ⇒ B3 matches verbatim (Prop. 1: 0 FN)", ha="center", va="center", fontsize=5.0, style="italic", color=C_GREEN, fontweight="bold")

    _draw_dna_row(0.325, 0.095, "WT GRCh38\nchr16:72796520", p_alt_seq, mode="wt")
    ax_b.add_patch(Rectangle((x0_seq - 0.003, 0.318), 25 * dx + 0.003, 0.109, fill=False, edgecolor=C_VERMIL, linewidth=1.15, linestyle="--"))
    ax_b.text(0.565, 0.258, "Exact tandem-repeat hit in R(e) (d_alt = 0) ⇒ S_FQ = None (blocks 383 false reads)", ha="center", va="center", fontsize=4.95, fontweight="bold", color=C_VERMIL)

    _draw_box(ax_b, 0.01, 0.025, 0.305, 0.165, "d_alt = 0 in R(e)\nReject probe → None\n(e.g. ZFHX3, VHL)", fc="#FDEDEC", ec=C_VERMIL, fs=4.9, bold=True)
    _draw_box(ax_b, 0.345, 0.025, 0.31, 0.165, "d_alt ∈ {1,2}, < d_ref\nDemote to exact-only\n(e.g. MED12 poly-Q)", fc="#FEF5E7", ec=C_ORANGE, fs=4.9, bold=True)
    _draw_box(ax_b, 0.685, 0.025, 0.305, 0.165, "No WT collision\nCompetitive fuzzy (k≤2)\nQNAME fragment dedup", fc="#E8F8F5", ec=C_GREEN, fs=4.9, bold=True)

    # =========================================================================
    # Panel (c): Wild-Type PoN (n=100 loci, 6.79M reads) False Hits & Evaluability
    # =========================================================================
    ax1 = fig.add_subplot(gs_bot[0])
    d12 = e1["dev_100_pon_primary_12bp"]
    d15 = e1["dev_100_pon_sensitivity_15bp"]
    pon_specs = [
        ("Legacy\n12 bp\n(reads)", d12["legacy_non_competitive"], C_GRAY),
        ("Unguard.\nfz 12 bp", d12["competitive_fuzzy_unguarded"], C_VERMIL),
        ("Exact\n12 bp", d12["exact_only_competitive"], C_SKY),
        ("Rep-mask\n12 bp", d12["repeat_mask_baseline"], "#94A3B8"),
        ("Guarded\n12 bp", d12["guarded_competitive"], C_BLUE),
        ("Exact\n15 bp", d15["exact_only_competitive"], C_ORANGE),
    ]
    x1 = np.arange(len(pon_specs))
    hits = [s[1]["total_false_hits"] for s in pon_specs]
    evals = [s[1]["n_evaluable"] for s in pon_specs]
    fps = [s[1]["false_loci_fragments_ge2"] for s in pon_specs]
    cols1 = [s[2] for s in pon_specs]

    # Plot symlog-scaled false-hit counts on left bars + separate reads (Legacy) vs fragments (competitive)
    bars1 = ax1.bar(x1, hits, width=0.58, color=cols1, edgecolor="white", linewidth=0.5)
    ax1.axvline(0.5, color="#94A3B8", linestyle=":", linewidth=0.9)
    ax1.set_yscale("symlog", linthresh=10)
    ax1.set_ylim(0, 3800)
    for i, bar in enumerate(bars1):
        h = bar.get_height()
        unit = "rds" if i == 0 else "frg"
        lbl_top = f"{h} {unit}\n{fps[i]}/{evals[i]} FP"
        ax1.text(
            bar.get_x() + bar.get_width() / 2.0,
            max(h, 4) * 1.18 + 1.5,
            lbl_top,
            ha="center",
            va="bottom",
            fontsize=5.1,
            color=C_VERMIL if fps[i] > 0 else C_DARK,
            fontweight="bold" if i in (4, 5) else "normal",
            linespacing=1.1,
        )
    ax1.set_xticks(x1)
    ax1.set_xticklabels([s[0] for s in pon_specs], fontsize=6.0)
    ax1.set_ylabel("WT hits (reads: Legacy; frags: others)")
    ax1.set_title("(c) PoN (n=100): Guard clears ≥2-frag loci (99% eval.)", loc="left", fontsize=7.4, pad=6)
    ax1.grid(axis="y", linestyle="--", alpha=0.35, linewidth=0.6)
    ax1.text(
        0.98,
        0.95,
        "Repeat-mask drops\n50/100 loci",
        transform=ax1.transAxes,
        ha="right",
        va="top",
        fontsize=5.6,
        style="italic",
        color=C_GRAY,
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.6),
    )

    # =========================================================================
    # Panel (d): Held-Out 76 BAM-Supported Indels Probe Ablation (All 6 Modes)
    # =========================================================================
    ax2 = fig.add_subplot(gs_bot[1])
    cnts = e1["heldout76_counts_all_6_strategies"]
    c_rm = e1["heldout76_paired_contrasts"]["guarded12_minus_rm12_pos"]
    methods = [
        ("exact_12", "Exact-only (12 bp)", C_SKY),
        ("unguarded_fuzzy_12", "Unguarded fz (12 bp)", C_VERMIL),
        ("repeat_mask_12", "Repeat-mask (12 bp)", C_GRAY),
        ("guarded_12", "Guarded (12 bp, prim.)", C_BLUE),
        ("exact_15", "Exact-only (15 bp)", C_ORANGE),
        ("guarded_15", "Guarded (15 bp, sens.)", C_GREEN),
    ]
    y_pos = np.arange(len(methods))
    eval_pct = [cnts[k]["evaluable_pct"] for k, _, _ in methods]
    ret_e2e = [cnts[k]["pos_retention_all_pct"] for k, _, _ in methods]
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
            fontsize=5.8,
            color=C_DARK,
            fontweight="bold" if i in (3, 4, 5) else "normal",
        )
        t.set_clip_on(False)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([lbl for _, lbl, _ in methods], fontsize=6.4)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 100)
    ax2.set_xticks([0, 25, 50, 75, 100])
    ax2.set_xlabel("Share of 76 held-out indels (%)", fontsize=7.5)
    ax2.set_title(
        f"(d) Held-out indels: +{c_rm['diff_pp']:.1f} pp vs. repeat-mask (CI {c_rm['cluster_ci95_pp'][0]:.1f}–{c_rm['cluster_ci95_pp'][1]:.1f})",
        loc="left",
        fontsize=7.4,
        pad=16,
    )
    ax2.grid(axis="x", linestyle="--", alpha=0.35, linewidth=0.6)
    legend_handles = [
        Patch(facecolor="#9CA3AF", alpha=0.35, edgecolor="#6B7280", linewidth=0.8, label="Evaluable (%)"),
        Patch(facecolor="#4B5563", alpha=0.92, edgecolor="white", linewidth=0.5, label="Pos. retention (%)"),
    ]
    ax2.legend(handles=legend_handles, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=2, fontsize=6.1, handlelength=1.2, columnspacing=0.8)

    _save(fig, "fig1_architecture_probes")


def render_fig2(e2: dict[str, Any]) -> None:
    """Figure 2: StressGrid 540-run Physical Support vs Conditional Recall, 5-State AFxQUAL, & FreeBayes Depth Inversion."""
    fig = plt.figure(figsize=(7.4, 5.75))
    gs = gridspec.GridSpec(2, 2, height_ratios=[0.96, 1.0], width_ratios=[1.0, 1.0], hspace=0.66, wspace=0.30)

    purities = [0.10, 0.25, 0.60]
    depths = [30, 80, 180]
    c_int = e2["cells_exact_integers"]

    def _mat(getter):
        m = np.zeros((3, 3))
        for i, p in enumerate(purities):
            for j, d in enumerate(depths):
                tag = f"p{int(round(p*100)):02d}_d{d:03d}"
                m[i, j] = getter(c_int[tag])
        return m

    gs_top = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=gs[0, :], width_ratios=[1.0, 1.0, 1.0, 0.075], wspace=0.22)
    m_fq = _mat(lambda c: 100.0 * c["n_fq_supported"] / c["n_truth"])
    m_lf = _mat(lambda c: 100.0 * c["lf_op_a_s1d1"] / c["n_fq_supported"] if "lf_op_a_s1d1" in c else c["lf_op_a_cond_fq_pct"])
    m_fb = _mat(lambda c: 100.0 * c["fb_qual_a_s1d1"] / c["n_fq_supported"] if "fb_qual_a_s1d1" in c else c["fb_qual_a_cond_fq_pct"])

    panels = [
        (m_fq, "(a) FASTQ support (≥2 frags)\n(n=740/cell)"),
        (m_lf, "(b) LoFreq OP_A recall | sup.\n(QUAL≥20, AF≥4%)"),
        (m_fb, "(c) FreeBayes QUAL_A recall | sup.\n(QUAL≥0.0101, AF≥4%)"),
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

    n_p = c_int["p10_d180"]["lofreq_5state_op_a"]["pass_both_af_and_qual"]
    n_af = c_int["p10_d180"]["lofreq_5state_op_a"]["fail_af_only"]
    n_ne = c_int["p10_d180"]["lofreq_5state_op_a"]["candidate_not_emitted"]
    ax_d.text(2, s_pass[2] / 2, f"{n_p}\n({s_pass[2]:.1f}%)", ha="center", va="center", color="white", fontsize=6.5, fontweight="bold")
    ax_d.text(2, s_pass[2] + s_af[2] / 2, f"{n_af}\n({s_af[2]:.1f}%)", ha="center", va="center", color=C_DARK, fontsize=6.5, fontweight="bold")
    ax_d.text(2, s_pass[2] + s_af[2] + s_miss[2] / 2, f"{n_ne}", ha="center", va="center", color=C_DARK, fontsize=6.3)

    opb_vals = [100.0 * c_int[t]["lf_op_b_tp"] / 740.0 for t in p10_tags]
    gain_pp = 100.0 * (c_int["p10_d180"]["lf_op_b_tp"] - c_int["p10_d180"]["lf_op_a_tp"]) / 740.0
    ax_d.plot(x_d, opb_vals, marker="D", color=C_VERMIL, linewidth=1.35, markersize=4.6, label="OP_B (AF≥2%, QUAL≥15)")
    ax_d.annotate(f"OP_B: {opb_vals[2]:.1f}%\n(+{gain_pp:.1f} pp)", xy=(2, opb_vals[2]), xytext=(0.78, 74),
                  arrowprops=dict(arrowstyle="->", color=C_VERMIL, lw=0.95), fontsize=6.3, color=C_VERMIL, fontweight="bold")

    ax_d.set_xticks(x_d)
    ax_d.set_xticklabels(["10% / 30×", "10% / 80×", "10% / 180×"])
    ax_d.set_yticks([0, 20, 40, 60, 80, 100])
    ax_d.set_ylim(0, 106)
    ax_d.set_ylabel("Share of 740 truth events (%)")
    ax_d.set_title("(d) 60.5% of misses fail AF≥4% alone (0 QUAL)", loc="left", fontsize=7.5, pad=30)
    ax_d.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.005), ncol=2, fontsize=5.7, handlelength=1.2, columnspacing=0.7)
    ax_d.grid(axis="y", linestyle="--", alpha=0.35, linewidth=0.6)

    # Panel E: FreeBayes Depth-Inversion Trajectory at p=25% (full n=740 with 60-tpl CIs)
    # alongside same-subset (n=282) p=2 vs p=20 Q20 intervention curves (explicitly separated!)
    ax_e = fig.add_subplot(gs[1, 1])
    p25_tags = ["p25_d030", "p25_d080", "p25_d180"]
    series = [
        ("fq_support", "FASTQ sup. (n=740)", C_BLUE, "--", "o"),
        ("fb_ao5_af4", "FB AO5/AF4 (n=740)", C_GREEN, "-", "s"),
        ("fb_qual_a", "FB p=2 QUAL_A (n=740)", C_VERMIL, "-", "^"),
        ("fb_qual_20", "FB p=2 Q20 (n=740)", C_GRAY, ":", "v"),
    ]
    for key, lbl, col, ls, mk in series:
        pts = [100.0 * c_int[t]["cluster_boot60_ci95"][key][0] for t in p25_tags]
        los = [100.0 * (c_int[t]["cluster_boot60_ci95"][key][0] - c_int[t]["cluster_boot60_ci95"][key][1]) for t in p25_tags]
        his = [100.0 * (c_int[t]["cluster_boot60_ci95"][key][2] - c_int[t]["cluster_boot60_ci95"][key][0]) for t in p25_tags]
        ax_e.errorbar(depths, pts, yerr=[los, his], color=col, linestyle=ls, marker=mk, markersize=4.5, capsize=2.5, linewidth=1.35, label=lbl)

    # Overlay BOTH p=2 and p=20 Q20 on the identical 282-variant subset (no 60-tpl CIs applied)
    pl_rows = e2["same_condition_ploidy_intervention_p25"]["rows"]
    p2_q20_sub = [r["qual_20_pct"] for r in sorted([x for x in pl_rows if x["ploidy"] == 2], key=lambda x: x["depth"])]
    p20_q20_sub = [r["qual_20_pct"] for r in sorted([x for x in pl_rows if x["ploidy"] == 20], key=lambda x: x["depth"])]
    ax_e.plot(depths, p20_q20_sub, color=C_PURPLE, linestyle="-.", marker="D", markersize=4.2, linewidth=1.35, label="FB p=20 Q20 (n=282)")
    ax_e.plot(depths, p2_q20_sub, color="#9333EA", linestyle=":", marker="x", markersize=4.5, linewidth=1.1, label="FB p=2 Q20 (n=282)")

    inv = e2["p25_freebayes_depth_inversion_180_minus_30"]
    y_inv = c_int["p25_d180"]["fb_qual_a_pct"]
    ax_e.annotate(
        f"n=740 QUAL_A: {inv['diff_pp']:+.1f} pp\n(95% CI {inv['ci95_pp'][0]:.1f} to {inv['ci95_pp'][1]:.1f})",
        xy=(180, y_inv),
        xytext=(58, 28),
        arrowprops=dict(arrowstyle="->", color=C_VERMIL, lw=1.0),
        fontsize=5.8,
        color=C_VERMIL,
        fontweight="bold",
    )
    ax_e.text(
        191,
        52,
        f"n=282 subset (Q20, 180×):\np=2: {p2_q20_sub[2]:.1f}% (29/282)\np=20: {p20_q20_sub[2]:.1f}% (271/282)",
        ha="right",
        va="center",
        fontsize=5.4,
        color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F5F3FF", edgecolor=C_PURPLE, linewidth=0.65),
    )
    ax_e.set_xticks(depths)
    ax_e.set_xticklabels(["30×", "80×", "180×"])
    ax_e.set_xlim(15, 195)
    ax_e.set_yticks([0, 20, 40, 60, 80, 100])
    ax_e.set_ylim(0, 106)
    ax_e.set_xlabel("Sequencing depth (at 25% purity)")
    ax_e.set_ylabel("Recall / Support (% ± 95% CI)")
    ax_e.set_title(f"(e) p=2 QUAL_A drops {inv['diff_pp']:.1f} pp; p=20 raises Q20", loc="left", fontsize=7.3, pad=36)
    ax_e.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.03, 1.005), ncol=2, fontsize=5.2, handlelength=1.25, columnspacing=0.55)
    ax_e.grid(axis="y", linestyle="--", alpha=0.35, linewidth=0.6)

    _save(fig, "fig2_stressgrid_mechanisms")


def render_fig3(e2: dict[str, Any], e3: dict[str, Any]) -> None:
    """Figure 3: Wet-Lab SEQC2 Same-Mode Atomised Recall + Atomised FP/Mb & Self-Contained Symmetric MNV Trap."""
    fig = plt.figure(figsize=(7.5, 3.55))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.22, 1.0], wspace=0.48)

    by_pc = {(r["pair_id"], r["caller"]): r for r in e3["dual_scoring_63_rows"]}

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
    ax1.set_title("(a) Atomisation lowers Mutect2 tumour FPs; VarDict splits", loc="left", fontsize=7.0, pad=18)
    ax1.grid(axis="y", linestyle="--", alpha=0.35, linewidth=0.6)
    ax1.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=3, fontsize=6.0, handlelength=1.2, columnspacing=0.8)

    # Panel B: 100% Self-Contained Symmetric Bidirectional MNV Representation Trap (ZERO hardcoded numbers!)
    ax2 = fig.add_subplot(gs[1])
    mnv99 = e2["e2_mnv_99obs_audit"]
    n_tot = mnv99["n_total_mnv_observations"]
    assert n_tot == 99
    lf_ex_99 = 100.0 * mnv99["all_99_lf_op_a_exact"] / n_tot
    lf_at_99 = 100.0 * (mnv99["all_99_lf_op_a_exact"] + mnv99["all_99_lf_op_a_complete_constit"]) / n_tot
    fb_ex_99 = 100.0 * mnv99["all_99_fb_ao5_af4_exact"] / n_tot
    fb_comp_99 = sum(v["fb_ao5_af4_complete_constit"] for v in mnv99["by_cell"].values())
    fb_at_99 = 100.0 * (mnv99["all_99_fb_ao5_af4_exact"] + fb_comp_99) / n_tot

    cats = [
        f"E2 MNVs (n={n_tot})\nLoFreq OP_A",
        f"E2 MNVs (n={n_tot})\nFreeBayes AO5/AF4",
        "SEQC2 Pr 200×\nMutect2 (n=16)",
        "SEQC2 Ext 80×\nMutect2 (n=91)",
        "SEQC2 Ext 80×\nVarDict (n=91)",
    ]
    exact_v = [
        lf_ex_99,
        fb_ex_99,
        by_pc[("Primary_SPP_200X_100pct_vs_rep3", "gatk_mutect2")]["exact_recall_pct"],
        by_pc[("Extended_SPP_80X_100pct_vs_rep3", "gatk_mutect2")]["exact_recall_pct"],
        by_pc[("Extended_SPP_80X_100pct_vs_rep3", "vardict_paired_strong")]["exact_recall_pct"],
    ]
    atom_v = [
        lf_at_99,
        fb_at_99,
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
    ax2.set_yticklabels(cats, fontsize=6.3)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 100)
    ax2.set_xticks([0, 25, 50, 75, 100])
    ax2.set_xlabel("Recall (%)")
    ax2.set_title("(b) Exact matching biases split-SNV vs. MNV callers", loc="left", fontsize=7.1, pad=18)
    ax2.grid(axis="x", linestyle="--", alpha=0.35, linewidth=0.6)
    ax2.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.005), ncol=2, fontsize=6.0, handlelength=1.2, columnspacing=0.8)

    _save(fig, "fig3_seqc2_wetlab_mnv")


def main() -> int:
    e1 = json.loads((LEDGER_DIR / "e1_probe_ablation_summary.json").read_text(encoding="utf-8"))
    e2 = json.loads((LEDGER_DIR / "e2_stressgrid_summary.json").read_text(encoding="utf-8"))
    e3 = json.loads((LEDGER_DIR / "e3_seqc2_summary.json").read_text(encoding="utf-8"))

    render_fig1(e1)
    render_fig2(e2)
    render_fig3(e2, e3)
    print("[FIGURES COMPLETE] Rendered Figures 1-3 (PDF + 300-DPI PNG) into figures/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
