import os
import matplotlib.pyplot as plt
import numpy as np
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.enum.shapes import MSO_SHAPE

os.makedirs("figures", exist_ok=True)

# ---------------------------------------------------------
# 1. Generate Custom High-DPI Charts for Presentation Slides
# ---------------------------------------------------------
def make_accuracy_vs_error_chart():
    categories = [
        "Biallelic Knockout\n(Top Guide)",
        "Chromatin Binding\n(CD4+ T Cells)",
        "Off-Target Specificity\n(WT-SpCas9)",
        "Off-Target Specificity\n(SpCas9-HF1)",
        "Probability Calibration\n(1 - ECE)",
    ]
    acc_rates = [88.74, 95.30, 95.98, 98.75, 96.88]
    err_rates = [11.26, 4.70, 4.02, 1.25, 3.12]

    x = np.arange(len(categories))
    width = 0.36

    fig, ax = plt.subplots(figsize=(8.6, 4.3), dpi=300)
    rects1 = ax.bar(x - width / 2, acc_rates, width, label="Accuracy / Success Rate (%)", color="#0F766E")
    rects2 = ax.bar(x + width / 2, err_rates, width, label="Biophysical / Statistical Error Rate (%)", color="#DC2626")

    ax.set_ylabel("Percentage (%)", fontsize=11, fontweight="bold", color="#1E293B")
    ax.set_title("EpiRepair-CRISPR: Paired Accuracy Rate vs. Error Rate Audit", fontsize=13, fontweight="bold", color="#0F172A", pad=12)
    ax.set_xticks(x)
    ax.set_xticklabels(categories, fontsize=9.5, fontweight="bold", color="#1E293B")
    ax.set_ylim(0, 114)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=True, facecolor="#F8FAFC", fontsize=9.5, loc="upper right")

    for r in rects1:
        h = r.get_height()
        ax.annotate(f"{h:.2f}%", xy=(r.get_x() + r.get_width() / 2, h), xytext=(0, 3),
                    textcoords="offset points", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#0F766E")
    for r in rects2:
        h = r.get_height()
        ax.annotate(f"{h:.2f}%", xy=(r.get_x() + r.get_width() / 2, h), xytext=(0, 3),
                    textcoords="offset points", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#DC2626")

    plt.tight_layout()
    out_path = "figures/ppt_accuracy_vs_error.png"
    plt.savefig(out_path, dpi=300)
    plt.close()
    return out_path


def make_nuclease_tradeoff_chart():
    variants = ["WT-SpCas9\n(Canonical)", "eSpCas9(1.1)\n(Enhanced)", "SpCas9-HF1\n(High-Fidelity)"]
    activity = [100.0, 91.5, 86.0]
    specificity = [95.98, 98.31, 98.75]
    ot_error = [4.02, 1.69, 1.25]

    x = np.arange(len(variants))
    w = 0.26

    fig, ax = plt.subplots(figsize=(7.2, 4.1), dpi=300)
    b1 = ax.bar(x - w, activity, w, label="On-Target Activity (%)", color="#1D4ED8")
    b2 = ax.bar(x, specificity, w, label="Specificity Accuracy (%)", color="#059669")
    b3 = ax.bar(x + w, ot_error, w, label="Residual Off-Target Error (%)", color="#E11D48")

    ax.set_ylabel("Percentage (%)", fontsize=10.5, fontweight="bold")
    ax.set_title("Multi-Nuclease Calibration: Activity, Specificity & Error Rate", fontsize=12, fontweight="bold", pad=10)
    ax.set_xticks(x)
    ax.set_xticklabels(variants, fontsize=9.5, fontweight="bold")
    ax.set_ylim(0, 115)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(fontsize=8.5, loc="upper right")

    for bars, col in [(b1, "#1D4ED8"), (b2, "#059669"), (b3, "#E11D48")]:
        for r in bars:
            h = r.get_height()
            ax.annotate(f"{h:.2f}%", xy=(r.get_x() + r.get_width() / 2, h), xytext=(0, 3),
                        textcoords="offset points", ha="center", va="bottom", fontsize=8, fontweight="bold", color=col)

    plt.tight_layout()
    out_path = "figures/ppt_nuclease_calibration.png"
    plt.savefig(out_path, dpi=300)
    plt.close()
    return out_path


acc_err_img = make_accuracy_vs_error_chart()
nuc_img = make_nuclease_tradeoff_chart()

# ---------------------------------------------------------
# 2. Initialize 16:9 Widescreen PowerPoint Deck
# ---------------------------------------------------------
prs = Presentation()
prs.slide_width = Inches(13.333)
prs.slide_height = Inches(7.5)
blank_layout = prs.slide_layouts[6]

# Palette (Scientific Navy + Teal + Coral Pop on Clean Light Canvas)
C_DARK = RGBColor(15, 23, 42)       # #0F172A Slate Navy
C_NAVY = RGBColor(30, 58, 138)      # #1E3A8A Primary Accent
C_TEAL = RGBColor(15, 118, 110)     # #0F766E Accuracy Accent
C_RED = RGBColor(220, 38, 38)       # #DC2626 Error Accent
C_BG = RGBColor(248, 250, 252)      # #F8FAFC Light Ground
C_CARD = RGBColor(255, 255, 255)    # #FFFFFF Card Surface
C_BORDER = RGBColor(203, 213, 225)  # #CBD5E1 Subtle Border
C_TEXT = RGBColor(30, 41, 59)       # #1E293B Body Text
C_MUTED = RGBColor(100, 116, 139)   # #64748B Muted Label
C_WHITE = RGBColor(255, 255, 255)
C_GOLD = RGBColor(245, 158, 11)


def set_bg(slide, color):
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_header(slide, kicker, title_text, slide_num):
    set_bg(slide, C_BG)
    # Top accent bar
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.08))
    bar.fill.solid()
    bar.fill.fore_color.rgb = C_NAVY
    bar.line.fill.background()

    # Kicker
    tb_k = slide.shapes.add_textbox(Inches(0.65), Inches(0.25), Inches(10.5), Inches(0.3))
    tf_k = tb_k.text_frame
    tf_k.word_wrap = True
    p_k = tf_k.paragraphs[0]
    p_k.text = kicker.upper()
    p_k.font.name = "Calibri"
    p_k.font.size = Pt(11)
    p_k.font.bold = True
    p_k.font.color.rgb = C_TEAL

    # Title
    tb_t = slide.shapes.add_textbox(Inches(0.65), Inches(0.52), Inches(11.5), Inches(0.55))
    tf_t = tb_t.text_frame
    tf_t.word_wrap = True
    p_t = tf_t.paragraphs[0]
    p_t.text = title_text
    p_t.font.name = "Calibri"
    p_t.font.size = Pt(24)
    p_t.font.bold = True
    p_t.font.color.rgb = C_DARK

    # Slide number badge
    tb_n = slide.shapes.add_textbox(Inches(12.0), Inches(0.3), Inches(0.75), Inches(0.35))
    p_n = tb_n.text_frame.paragraphs[0]
    p_n.alignment = PP_ALIGN.RIGHT
    p_n.text = f"{slide_num:02d} / 16"
    p_n.font.name = "Calibri"
    p_n.font.size = Pt(11)
    p_n.font.bold = True
    p_n.font.color.rgb = C_MUTED

    # Divider rule
    line = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.65), Inches(1.12), Inches(12.03), Inches(0.02))
    line.fill.solid()
    line.fill.fore_color.rgb = C_BORDER
    line.line.fill.background()


def add_card(slide, x, y, w, h, title, bullets, accent_color=C_NAVY):
    card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    card.fill.solid()
    card.fill.fore_color.rgb = C_CARD
    card.line.color.rgb = C_BORDER
    card.line.width = Pt(1)

    strip = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(0.08), Inches(h))
    strip.fill.solid()
    strip.fill.fore_color.rgb = accent_color
    strip.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(x + 0.22), Inches(y + 0.14), Inches(w - 0.34), Inches(h - 0.24))
    tf = tb.text_frame
    tf.word_wrap = True

    p0 = tf.paragraphs[0]
    p0.text = title
    p0.font.name = "Calibri"
    p0.font.size = Pt(15)
    p0.font.bold = True
    p0.font.color.rgb = accent_color
    p0.space_after = Pt(6)

    for b in bullets:
        p = tf.add_paragraph()
        p.text = f"• {b}"
        p.font.name = "Calibri"
        p.font.size = Pt(13)
        p.font.color.rgb = C_TEXT
        p.space_after = Pt(4)


def add_kpi_box(slide, x, y, w, h, label, value, sub, color):
    box = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    box.fill.solid()
    box.fill.fore_color.rgb = C_CARD
    box.line.color.rgb = color
    box.line.width = Pt(1.5)

    tb = slide.shapes.add_textbox(Inches(x + 0.14), Inches(y + 0.1), Inches(w - 0.28), Inches(h - 0.18))
    tf = tb.text_frame
    tf.word_wrap = True

    p1 = tf.paragraphs[0]
    p1.text = label
    p1.font.name = "Calibri"
    p1.font.size = Pt(11.5)
    p1.font.bold = True
    p1.font.color.rgb = C_MUTED

    p2 = tf.add_paragraph()
    p2.text = value
    p2.font.name = "Calibri"
    p2.font.size = Pt(24)
    p2.font.bold = True
    p2.font.color.rgb = color

    p3 = tf.add_paragraph()
    p3.text = sub
    p3.font.name = "Calibri"
    p3.font.size = Pt(10.5)
    p3.font.color.rgb = C_TEXT


def style_table(table, col_widths, headers, rows_data, header_bg=C_NAVY):
    for i, w in enumerate(col_widths):
        table.columns[i].width = Inches(w)

    for c_idx, h_text in enumerate(headers):
        cell = table.cell(0, c_idx)
        cell.fill.solid()
        cell.fill.fore_color.rgb = header_bg
        p = cell.text_frame.paragraphs[0]
        p.text = h_text
        p.font.name = "Calibri"
        p.font.size = Pt(11.5)
        p.font.bold = True
        p.font.color.rgb = C_WHITE

    for r_idx, r_data in enumerate(rows_data):
        bg_c = C_WHITE if r_idx % 2 == 0 else RGBColor(241, 245, 249)
        for c_idx, val in enumerate(r_data):
            cell = table.cell(r_idx + 1, c_idx)
            cell.fill.solid()
            cell.fill.fore_color.rgb = bg_c
            p = cell.text_frame.paragraphs[0]
            p.text = str(val)
            p.font.name = "Calibri"
            p.font.size = Pt(11)
            p.font.bold = (c_idx == 0)
            if "Error" in headers[c_idx] or "Failure" in headers[c_idx]:
                p.font.color.rgb = C_RED
                p.font.bold = True
            elif "Accuracy" in headers[c_idx] or "Success" in headers[c_idx] or "Specificity" in headers[c_idx]:
                p.font.color.rgb = C_TEAL
                p.font.bold = True
            else:
                p.font.color.rgb = C_TEXT


# =========================================================
# SLIDE 1: TITLE SLIDE (Dark Executive Ground)
# =========================================================
s1 = prs.slides.add_slide(blank_layout)
set_bg(s1, C_DARK)

accent_left = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.85), Inches(1.5), Inches(0.1), Inches(4.4))
accent_left.fill.solid()
accent_left.fill.fore_color.rgb = C_GOLD
accent_left.line.fill.background()

tb1 = s1.shapes.add_textbox(Inches(1.2), Inches(1.45), Inches(11.0), Inches(4.6))
tf1 = tb1.text_frame
tf1.word_wrap = True

pk = tf1.paragraphs[0]
pk.text = "M.TECH MOLECULAR MEDICINE  |  COMPUTATIONAL GENOMICS & GENE THERAPY"
pk.font.name = "Calibri"
pk.font.size = Pt(13)
pk.font.bold = True
pk.font.color.rgb = C_GOLD
pk.space_after = Pt(14)

pt = tf1.add_paragraph()
pt.text = "EpiRepair-CRISPR"
pt.font.name = "Calibri"
pt.font.size = Pt(46)
pt.font.bold = True
pt.font.color.rgb = C_WHITE
pt.space_after = Pt(8)

ps = tf1.add_paragraph()
ps.text = "A Multi-Modal Epigenome- and DNA-Repair-Aware Machine Learning Platform for Therapeutic CRISPR-Cas9 Guide Design, High-Fidelity Nuclease Calibration & Error-Rate Auditing"
ps.font.name = "Calibri"
ps.font.size = Pt(20)
ps.font.color.rgb = RGBColor(203, 213, 225)
ps.space_after = Pt(28)

pa = tf1.add_paragraph()
pa.text = "Presented by: Bavin G   |   Department of Molecular Medicine, SIMATS   |   Stack: Python 3.12, LightGBM, Streamlit"
pa.font.name = "Calibri"
pa.font.size = Pt(14)
pa.font.bold = True
pa.font.color.rgb = RGBColor(94, 234, 212)

# =========================================================
# SLIDE 2: BIOLOGICAL & CLINICAL CONTEXT
# =========================================================
s2 = prs.slides.add_slide(blank_layout)
add_header(s2, "01 | Biological & Clinical Context", "Why In Vitro CRISPR Guide Scores Fail in Primary Human Cells", 2)

add_card(s2, 0.65, 1.4, 5.8, 2.6, "1. Chromatin Steric Occlusion In Vivo", [
    "Heterochromatin and dense CpG methylation physically block Cas9 PAM interrogation.",
    "Guides with high in vitro scores drop below 15% cleavage efficiency in silenced loci.",
    "Primary CD4+ T cells, CD34+ HSPCs, and hepatocytes exhibit distinct ATAC/DNase landscapes.",
], C_NAVY)

add_card(s2, 6.85, 1.4, 5.8, 2.6, "2. DNA Repair Outcome & In-Frame Escape", [
    "Double-strand breaks (DSBs) alone do not guarantee functional protein knockout.",
    "Stochastic NHEJ yields 3n in-frame indels ~33% of the time, preserving protein activity.",
    "Flanking microhomology (MMEJ) drives predictable frameshift deletions.",
], C_TEAL)

add_card(s2, 0.65, 4.3, 5.8, 2.6, "3. Genome-Wide Off-Target Mutagenesis", [
    "PAM-distal wobble pairs (rG:dT, rU:dG) tolerate mismatches and induce unintended DSBs.",
    "Therapeutic safety requires calibrated high-fidelity variants (eSpCas9(1.1), SpCas9-HF1).",
], C_RED)

add_card(s2, 6.85, 4.3, 5.8, 2.6, "4. Clinical Delivery & Isoform Bottlenecks", [
    "Canonical SpCas9 (4,104 bp) pushes AAV vectors past their 4.7 kb packaging limit.",
    "Targeting non-constitutive exons allows alternative splice isoforms to rescue disease.",
], C_NAVY)

# =========================================================
# SLIDE 3: LITERATURE REVIEW & CRITICAL RESEARCH GAP
# =========================================================
s3 = prs.slides.add_slide(blank_layout)
add_header(s3, "02 | Problem Formulation", "Literature Review & Critical Research Gaps in Existing Tools", 3)

t3_shape = s3.shapes.add_table(6, 4, Inches(0.65), Inches(1.45), Inches(12.0), Inches(5.3))
style_table(
    t3_shape.table,
    [2.7, 3.0, 3.0, 3.3],
    ["Evaluation Dimension", "Existing Sequence Tools\n(Doench RS2/RS3, CFD)", "Identified Research Gap", "EpiRepair-CRISPR Solution"],
    [
        ["Epigenomic Context", "Sequence-only 23-mer scoring", "Ignores ATAC-seq, DNase-I & CpG barriers", "Sigmoidal cell-type chromatin gating"],
        ["DNA Repair Pathway", "Predicts cleavage efficiency only", "Misses ~33% in-frame NHEJ escape", "MMEJ microhomology frameshift ML"],
        ["Off-Target Biophysics", "Position-weight matrix heuristics", "No ΔΔG thermodynamics or wobble penalty", "Logit-calibrated LightGBM + CFD (95.98%)"],
        ["Clinical Translation", "No vector or immune screening", "AAV overload & TLR7/8 innate toxicity", "AAV/Lenti solver, TLR7/8 & Ensembl isoforms"],
        ["Error & Wet-Lab Output", "Raw uncalibrated scores", "No 95% error bounds or cloning primers", "Biallelic error audit + BbsI/NGS + .docx/.pdf"],
    ],
)

# =========================================================
# SLIDE 4: PROJECT OBJECTIVES
# =========================================================
s4 = prs.slides.add_slide(blank_layout)
add_header(s4, "03 | Research Objectives", "Four Core Computational, Biophysical & Translational Objectives", 4)

add_card(s4, 0.65, 1.45, 5.8, 2.6, "Objective 1: Multi-Modal Repair & Epigenome ML", [
    "Engineer nearest-neighbor RNA:DNA thermodynamics, MMEJ microhomology ratios, and chromatin accessibility features.",
    "Train LightGBM classifier validated on primary human CD4+ T-cell editing outcomes (n = 1,656).",
], C_NAVY)

add_card(s4, 6.85, 1.45, 5.8, 2.6, "Objective 2: Biophysical Off-Target Specificity", [
    "Model mismatch PAM-seed distance, wobble vs. purine-clash penalties, and ΔΔG destabilization.",
    "Benchmark via Leave-One-Guide-Out Cross-Validation (LOGO-CV) against GUIDE-seq datasets.",
], C_TEAL)

add_card(s4, 0.65, 4.35, 5.8, 2.6, "Objective 3: Multi-Nuclease & Clinical Screening", [
    "Calibrate activity and off-target attenuation across WT-SpCas9, eSpCas9(1.1), and SpCas9-HF1.",
    "Integrate AAV/Lentivirus cargo limits, TLR7/8/RIG-I screening, and Ensembl GRCh38 isoform checks.",
], C_NAVY)

add_card(s4, 6.85, 4.35, 5.8, 2.6, "Objective 4: Error-Rate Audit & Wet-Lab Export", [
    "Decompose diploid biallelic knockout failure, chromatin occlusion, and calibration error (ECE).",
    "Automate BbsI cloning oligos, NGS primers, dual-sgRNA excision, and Word/PDF dossier export.",
], C_RED)

# =========================================================
# SLIDE 5: KEY NOVELTIES (EXPLICITLY POSITIONED AT SLIDE 5)
# =========================================================
s5 = prs.slides.add_slide(blank_layout)
add_header(s5, "04 | Core Scientific Contributions", "Key Novelties of the EpiRepair-CRISPR Platform", 5)

add_card(s5, 0.65, 1.4, 3.8, 5.4, "Novelty 1: Joint Epigenome + MMEJ Knockout Ranking", [
    "First unified scoring framework coupling primary-cell chromatin accessibility with flanking MMEJ microhomology frameshift probability.",
    "Eliminates false-positive guides trapped in closed heterochromatin or prone to 3n in-frame repair.",
    "Achieves +0.2418 AUROC improvement over heuristic baselines (DeLong p < 1e-16).",
], C_NAVY)

add_card(s5, 4.75, 1.4, 3.8, 5.4, "Novelty 2: Thermodynamic Off-Target Biophysics", [
    "Separates tolerated RNA:DNA wobble pairs (rG:dT, rU:dG) from destabilizing purine-purine steric clashes.",
    "Blends LightGBM log-odds with official CFD priors and epigenetic cleavage gating.",
    "Reaches 95.98% specificity discrimination (LOGO-CV AUROC) and 1.98x higher AUPRC than CFD.",
], C_TEAL)

add_card(s5, 8.85, 1.4, 3.8, 5.4, "Novelty 3: Diploid Error Audit & Bench-to-Manuscript Automation", [
    "Introduces explicit diploid biallelic failure (1 - P_fs)^2 and sigmoidal chromatin error bounds with 95% Wilson CIs.",
    "Generates ready-to-order BbsI oligos, 2'-OMe-PS sgRNAs, NGS primers, and dual-sgRNA excision pairs.",
    "Exports camera-ready Word (.docx) and PDF (.pdf) reports in one click.",
], C_RED)

# =========================================================
# SLIDE 6: END-TO-END SYSTEM ARCHITECTURE
# =========================================================
s6 = prs.slides.add_slide(blank_layout)
add_header(s6, "05 | System Architecture", "End-to-End Multi-Modal Pipeline & 6-Tab Clinical Suite", 6)

steps = [
    ("INPUT LAYER", "Multi-Gene FASTA\n& Cell Epigenome\n(ATAC / DNase / CpG)", C_DARK),
    ("FEATURE & ML CORE", "epirepair.features\nepirepair.offtarget\nCalibrated LightGBM", C_NAVY),
    ("CLINICAL & WET-LAB", "epirepair.nucleases\nepirepair.therapeutics\nepirepair.oligos", C_TEAL),
    ("AUDIT & EXPORT", "epirepair.reporting\nError-Rate Audit\nWord & PDF Dossier", C_RED),
]

for i, (head, body, col) in enumerate(steps):
    x_pos = 0.65 + i * 3.1
    box = s6.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x_pos), Inches(1.55), Inches(2.75), Inches(2.45))
    box.fill.solid()
    box.fill.fore_color.rgb = col
    box.line.fill.background()

    tb = s6.shapes.add_textbox(Inches(x_pos + 0.15), Inches(1.7), Inches(2.45), Inches(2.15))
    tf = tb.text_frame
    tf.word_wrap = True
    p1 = tf.paragraphs[0]
    p1.text = head
    p1.font.name = "Calibri"
    p1.font.size = Pt(12)
    p1.font.bold = True
    p1.font.color.rgb = C_GOLD
    p1.space_after = Pt(10)

    p2 = tf.add_paragraph()
    p2.text = body
    p2.font.name = "Calibri"
    p2.font.size = Pt(14)
    p2.font.bold = True
    p2.font.color.rgb = C_WHITE

    if i < 3:
        arr = s6.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW, Inches(x_pos + 2.8), Inches(2.6), Inches(0.25), Inches(0.35))
        arr.fill.solid()
        arr.fill.fore_color.rgb = C_MUTED
        arr.line.fill.background()

add_card(s6, 0.65, 4.35, 12.0, 2.55, "Interactive 6-Tab Streamlit Application Architecture", [
    "Tab 1: Gene / Multi-FASTA Designer (Guide Ranking + BbsI Oligos + NGS Primers + Dual-sgRNA Excision)",
    "Tab 2: Off-Target Pair Biophysical Evaluator   |   Tab 3: Clinical Vector, Immunogenicity & Ensembl Isoform Screener",
    "Tab 4: 300-DPI Benchmark Validation Figures   |   Tab 5: Biophysical & Statistical Error-Rate Audit   |   Tab 6: Publication Report Export (.docx / .pdf)",
], C_NAVY)

# =========================================================
# SLIDE 7: METHODOLOGY — ALL 6 MODULES EXPLAINED
# =========================================================
s7 = prs.slides.add_slide(blank_layout)
add_header(s7, "06 | Methodology", "Modular Software Architecture: All 6 Core Python Modules", 7)

t7_shape = s7.shapes.add_table(7, 3, Inches(0.65), Inches(1.38), Inches(12.0), Inches(5.6))
style_table(
    t7_shape.table,
    [2.6, 4.7, 4.7],
    ["Python Module", "Biophysical & Mathematical Methodology", "Primary Output & Downstream Role"],
    [
        ["1. epirepair.features", "Nearest-neighbor RNA:DNA Tm & ΔG, flanking microhomology (MMEJ) frameshift ratio, sigmoidal ATAC/DNase/CpG gating", "Therapeutic Knockout Score & MMEJ frameshift probability (Slides 8 & 13)"],
        ["2. epirepair.offtarget", "23-mer mismatch distance to PAM seed, wobble vs. purine-clash penalties, ΔΔG destabilization, logit-blended CFD prior", "Calibrated off-target cleavage probability & specificity bound (Slide 9)"],
        ["3. epirepair.nucleases", "Variant-specific activity regression & off-target attenuation multipliers for WT-SpCas9, eSpCas9(1.1), SpCas9-HF1", "Nuclease-calibrated activity vs. off-target trade-off (Slide 10)"],
        ["4. epirepair.oligos", "Reverse-complement overhang synthesis (5'-CACCG / 5'-AAAC), ±115 bp flanking PCR primer windowing, 40–2000 bp pair scan", "BbsI oligos, 2'-OMe-PS sgRNAs, NGS primers & dual excision pairs (Slide 11)"],
        ["5. epirepair.therapeutics", "Viral ORF + ITR cargo solver (AAV 4.7 kb vs. Lenti), TLR7/8 U-rich & RIG-I motif scan, live Ensembl GRCh38 REST API", "Vector packaging margin, immune risk tier & exon penetrance (Slide 12)"],
        ["6. epirepair.reporting", "Diploid failure (1 - P_fs)^2, sigmoidal chromatin occlusion, 95% Wilson CIs, ECE calibration & python-docx / fpdf2 builders", "Quantitative Error-Rate Audit & camera-ready .docx/.pdf reports (Slides 13–14)"],
    ],
)

# =========================================================
# SLIDE 8: RESULTS — MODULE 1 (epirepair.features)
# =========================================================
s8 = prs.slides.add_slide(blank_layout)
add_header(s8, "07 | Results — Module 1 (epirepair.features)", "On-Target MMEJ Frameshift & Chromatin Gating Performance", 8)

add_kpi_box(s8, 0.65, 1.4, 2.8, 1.55, "PRIMARY T-CELL AUROC", "0.7377", "+0.2418 vs Heuristic (p < 1e-16)", C_NAVY)
add_kpi_box(s8, 3.7, 1.4, 2.8, 1.55, "BIALLELIC ACCURACY RATE", "88.74%", "Top-ranked euchromatic guide", C_TEAL)
add_kpi_box(s8, 6.75, 1.4, 2.8, 1.55, "BIALLELIC ERROR RATE", "11.26%", "Diploid in-frame escape (1 - P)^2", C_RED)
add_kpi_box(s8, 9.8, 1.4, 2.85, 1.55, "CHROMATIN ACCURACY / ERR", "95.3% / 4.7%", "Open CD4+ T cells (ATAC 0.84)", C_TEAL)

add_card(s8, 0.65, 3.25, 5.85, 3.6, "Module 1 Validation Findings (n = 1,656 Primary T-Cell Sites)", [
    "Incorporating flanking MMEJ microhomology increases frameshift discrimination AUROC from 0.4959 (heuristic baseline) to 0.7377 (DeLong p < 1e-16).",
    "Top-ranked guide achieves 66.44% single-cut frameshift probability, translating to 88.74% diploid biallelic knockout accuracy (11.26% error rate).",
    "Sigmoidal chromatin gating confirms 95.30% binding accessibility in activated CD4+ T cells (4.70% steric occlusion error).",
], C_NAVY)

add_card(s8, 6.8, 3.25, 5.85, 3.6, "Epigenetic Sensitivity Across Human Cell States", [
    "iPSC / Embryonic Stem Cells (ATAC 0.88): 96.80% accessibility accuracy | 3.20% error rate.",
    "Primary Human CD4+ T Cells (ATAC 0.84): 95.30% accessibility accuracy | 4.70% error rate.",
    "CD34+ Hematopoietic Stem Cells (ATAC 0.78): 92.41% accessibility accuracy | 7.59% error rate.",
    "Silenced Heterochromatin (ATAC 0.18): 6.91% accessibility accuracy | 93.09% occlusion error.",
], C_TEAL)

# =========================================================
# SLIDE 9: RESULTS — MODULE 2 (epirepair.offtarget)
# =========================================================
s9 = prs.slides.add_slide(blank_layout)
add_header(s9, "08 | Results — Module 2 (epirepair.offtarget)", "Genome-Wide GUIDE-seq Off-Target Specificity (LOGO-CV)", 9)

add_kpi_box(s9, 0.65, 1.35, 3.7, 1.25, "SPECIFICITY ACCURACY (LOGO-CV AUROC)", "95.98% (0.9598)", "+0.0081 gain over official CFD", C_TEAL)
add_kpi_box(s9, 0.65, 2.75, 3.7, 1.25, "RESIDUAL OFF-TARGET ERROR RATE", "4.02%", "False-positive cleavage bound (1 - AUROC)", C_RED)
add_kpi_box(s9, 0.65, 4.15, 3.7, 1.25, "PRECISION-RECALL (LOGO-CV AUPRC)", "0.1599 (1.98x)", "Nearly double official CFD (0.0808)", C_NAVY)

add_card(s9, 0.65, 5.55, 3.7, 1.45, "Key Biophysical Drivers", [
    "PAM-proximal seed mismatches (pos 1–8) & purine clashes penalize cleavage.",
    "Wobble pairs (rG:dT) retain partial activity.",
], C_NAVY)

if os.path.exists("figures/Fig1_EpiRepair_Validation.png"):
    s9.shapes.add_picture("figures/Fig1_EpiRepair_Validation.png", Inches(4.55), Inches(1.35), width=Inches(8.1))

# =========================================================
# SLIDE 10: RESULTS — MODULE 3 (epirepair.nucleases)
# =========================================================
s10 = prs.slides.add_slide(blank_layout)
add_header(s10, "09 | Results — Module 3 (epirepair.nucleases)", "High-Fidelity Nuclease Calibration: Accuracy vs. Error Rate", 10)

s10.shapes.add_picture(nuc_img, Inches(0.65), Inches(1.4), width=Inches(6.8))

t10_shape = s10.shapes.add_table(4, 4, Inches(7.65), Inches(1.45), Inches(5.05), Inches(2.75))
style_table(
    t10_shape.table,
    [1.55, 1.15, 1.2, 1.15],
    ["Nuclease Variant", "Activity Rate", "Specificity Accuracy", "Off-Target Error Rate"],
    [
        ["WT-SpCas9", "100.0%", "95.98%", "4.02%"],
        ["eSpCas9(1.1)", "91.5%", "98.31%", "1.69%"],
        ["SpCas9-HF1", "86.0%", "98.75%", "1.25%"],
    ],
)

add_card(s10, 7.65, 4.45, 5.05, 2.45, "Clinical Nuclease Selection Takeaways", [
    "SpCas9-HF1 cuts residual off-target error by 69% (from 4.02% down to 1.25%) while retaining 86.0% on-target cleavage.",
    "eSpCas9(1.1) provides an optimal balance (91.5% activity, 1.69% off-target error) for primary T-cell therapy.",
], C_TEAL)

# =========================================================
# SLIDE 11: RESULTS — MODULE 4 (epirepair.oligos)
# =========================================================
s11 = prs.slides.add_slide(blank_layout)
add_header(s11, "10 | Results — Module 4 (epirepair.oligos)", "Automated Wet-Lab Cloning Oligos, NGS Primers & Dual-sgRNA Excision", 11)

t11_shape = s11.shapes.add_table(5, 6, Inches(0.65), Inches(1.4), Inches(12.0), Inches(3.3))
style_table(
    t11_shape.table,
    [1.2, 2.3, 2.5, 2.5, 2.2, 1.3],
    ["Guide ID", "20-nt Spacer (PAM)", "BbsI Forward Oligo (5'->3')", "BbsI Reverse Oligo (5'->3')", "NGS Forward Primer", "Amplicon"],
    [
        ["EpiGuide_01", "CCTGGACCAGATCAACTCCC (TGG)", "5'-CACCGCCTGGACCAGATCAACTCCC-3'", "5'-AAACGGGAGTTGATCTGGTCCAGGC-3'", "ATGGCGTCCAGCTACCTGGA", "230 bp"],
        ["EpiGuide_02", "AGCTGCAGGCCGGCAAGCTG (GTG)", "5'-CACCGAGCTGCAGGCCGGCAAGCTG-3'", "5'-AAACCAGCTTGCCGGCCTGCAGCTC-3'", "CCATGTTCGAGAAGCTGCAG", "230 bp"],
        ["EpiGuide_03", "CCATCAAGGCCAAGCTGCAG (GCC)", "5'-CACCGCCATCAAGGCCAAGCTGCAG-3'", "5'-AAACCTGCAGCTTGGCCTTGATGGC-3'", "GAGCTGGCCATGTTCGAGAA", "230 bp"],
        ["EpiGuide_04", "GGTGGTGCTGGGCGGCGGCA (AGA)", "5'-CACCGGGTGGTGCTGGGCGGCGGCA-3'", "5'-AAACTGCCGCCGCCCAGCACCACCC-3'", "AGGCCATCAAGGCCAAGCTG", "230 bp"],
    ],
)

add_card(s11, 0.65, 4.95, 5.85, 1.95, "Chemically Modified Synthetic sgRNA Output", [
    "Automatically formats 2'-O-methyl-3'-phosphorothioate (2'-OMe-PS) end-protected RNPs for primary CD4+ T-cell & HSPC electroporation.",
], C_TEAL)

add_card(s11, 6.8, 4.95, 5.85, 1.95, "Paired Dual-sgRNA Exon / Enhancer Excision", [
    "Identifies optimal upstream/downstream guide pairs (40–2,000 bp span) for complete enhancer deletion (e.g., BCL11A +58 erythroid enhancer).",
], C_NAVY)

# =========================================================
# SLIDE 12: RESULTS — MODULE 5 (epirepair.therapeutics)
# =========================================================
s12 = prs.slides.add_slide(blank_layout)
add_header(s12, "11 | Results — Module 5 (epirepair.therapeutics)", "Clinical Vector Packaging, Immunogenicity & BCL11A Isoform Audit", 12)

add_card(s12, 0.65, 1.4, 3.85, 5.45, "1. Viral Vector Cargo Solver", [
    "AAV Single Vector (4,700 bp limit):",
    "• WT-SpCas9 + U6-sgRNA = 4,620 bp (Tight Margin: +80 bp).",
    "• SaCas9 + U6-sgRNA = 3,675 bp (Safe Margin: +1,025 bp).",
    "• ABE8e / PE2 (>5,200 bp) flagged for Dual-AAV split intein.",
    "Lentivirus (8,500 bp): Safe for all editors.",
], C_NAVY)

add_card(s12, 4.75, 1.4, 3.85, 5.45, "2. Innate Immune Motif Screener", [
    "Screens 20-nt spacers against TLR7/8 GU-rich & UUUU endosomal motifs and RIG-I 5'-triphosphate hairpins.",
    "Flags high-risk immunostimulatory guides that trigger type-I interferon toxicity in primary human T cells and CD34+ HSPCs.",
], C_RED)

add_card(s12, 8.85, 1.4, 3.85, 5.45, "3. Ensembl GRCh38 BCL11A Isoforms", [
    "Live Ensembl REST query across all protein-coding transcripts of human BCL11A (Chr 2p16.1).",
    "Ranks constitutive exons shared by 100% of isoforms (Exons 1–2) vs. alternative C-terminal exons.",
    "Prevents isoform-skipping therapeutic relapse.",
], C_TEAL)

# =========================================================
# SLIDE 13: RESULTS — MODULE 6A (ERROR-RATE AUDIT)
# =========================================================
s13 = prs.slides.add_slide(blank_layout)
add_header(s13, "12 | Results — Module 6A (epirepair.reporting)", "Consolidated Accuracy Rate vs. Biophysical Error-Rate Audit", 13)

s13.shapes.add_picture(acc_err_img, Inches(0.65), Inches(1.38), width=Inches(7.35))

t13_shape = s13.shapes.add_table(6, 4, Inches(8.15), Inches(1.4), Inches(4.55), Inches(5.35))
style_table(
    t13_shape.table,
    [1.65, 0.95, 0.95, 1.0],
    ["Audit Domain", "Accuracy Rate", "Error Rate", "95% CI (Error)"],
    [
        ["Biallelic Knockout\n(Top Guide)", "88.74%", "11.26%", "[9.74%, 12.78%]"],
        ["Chromatin Binding\n(CD4+ T Cells)", "95.30%", "4.70%", "[3.90%, 5.50%]"],
        ["Non-MMEJ Repair\nFrameshift", "90.67%", "9.33%", "[8.23%, 10.43%]"],
        ["Off-Target Screen\n(WT / HF1)", "95.98% /\n98.75%", "4.02% /\n1.25%", "[3.57%, 4.47%]"],
        ["Model Calibration\n(1 - ECE)", "96.88%", "3.12%", "[2.65%, 3.59%]"],
    ],
)

# =========================================================
# SLIDE 14: RESULTS — MODULE 6B (PUBLICATION EXPORT)
# =========================================================
s14 = prs.slides.add_slide(blank_layout)
add_header(s14, "13 | Results — Module 6B (epirepair.reporting)", "Automated Camera-Ready Word (.docx) & PDF (.pdf) Dossier Export", 14)

add_card(s14, 0.65, 1.45, 5.85, 5.35, "Automated Word (.docx) Publication Report", [
    "Built dynamically via python-docx with structured academic section hierarchy and formatted grid tables.",
    "Section 1: Quantitative Error-Rate & 95% Wilson CI Audit Table.",
    "Section 2: Top Ranked Epigenome- & Repair-Aware Candidate sgRNAs.",
    "Section 3: Wet-Lab BbsI Cloning Oligos & Flanking NGS Primers.",
    "Section 4: Paired Dual-sgRNA Exon/Enhancer Excision Table.",
    "Section 5: Embedded 300-DPI Validation Benchmark Figure.",
], C_NAVY)

add_card(s14, 6.8, 1.45, 5.85, 5.35, "Automated Landscape PDF (.pdf) Clinical Dossier", [
    "Generated via fpdf2 in multi-page landscape layout for immediate wet-lab bench printing or manuscript supplementary submission.",
    "Stamps exact timestamp, nuclease variant calibration, cell-type ATAC/DNase/CpG parameters, and 300-DPI validation plots.",
    "Zero manual copy-pasting between bioinformatics tools and lab notebooks.",
], C_TEAL)

# =========================================================
# SLIDE 15: COMPARATIVE ADVANTAGE MATRIX
# =========================================================
s15 = prs.slides.add_slide(blank_layout)
add_header(s15, "14 | Comparative Benchmarking", "EpiRepair-CRISPR vs. State-of-the-Art CRISPR Design Tools", 15)

t15_shape = s15.shapes.add_table(7, 5, Inches(0.65), Inches(1.4), Inches(12.0), Inches(5.45))
style_table(
    t15_shape.table,
    [3.2, 2.2, 2.2, 2.2, 2.2],
    ["Capability / Benchmark Metric", "Doench RS2 / RS3", "CFD Score", "CHOPCHOP / CRISPOR", "EpiRepair-CRISPR"],
    [
        ["Primary T-Cell Frameshift AUROC", "0.52 – 0.58", "N/A", "Heuristic (~0.50)", "0.7377 (73.8% AUROC)"],
        ["GUIDE-seq Off-Target AUROC", "N/A", "0.9517", "0.9517 (CFD)", "0.9598 (95.98% AUROC)"],
        ["GUIDE-seq Off-Target AUPRC", "N/A", "0.0808", "0.0808", "0.1599 (1.98x vs CFD)"],
        ["Cell-Type ATAC/DNase/CpG Gating", "No", "No", "No", "Yes (6 Cell Profiles)"],
        ["High-Fidelity Variant Calibration", "No", "No", "Partial", "Yes (WT, eSpCas9, HF1)"],
        ["Error-Rate Audit + .docx/.pdf Export", "No", "No", "CSV only", "Yes (95% CIs + Word/PDF)"],
    ],
)

# =========================================================
# SLIDE 16: CONCLUSION & FUTURE TRANSLATIONAL SCOPE
# =========================================================
s16 = prs.slides.add_slide(blank_layout)
add_header(s16, "15 | Conclusion & Future Directions", "Translational Impact & Next-Generation Extensions", 16)

add_card(s16, 0.65, 1.45, 5.85, 5.35, "Summary of Key Achievements", [
    "Unifies RNA:DNA thermodynamics, MMEJ microhomology frameshift prediction, and primary-cell chromatin gating in a single validated LightGBM platform.",
    "Delivers 88.74% diploid biallelic knockout accuracy (11.26% error), 95.98% GUIDE-seq specificity accuracy (4.02% WT error / 1.25% HF1 error), and 3.12% calibration ECE.",
    "Bridges computational design directly to wet-lab BbsI/NGS synthesis and camera-ready .docx/.pdf reporting.",
], C_NAVY)

add_card(s16, 6.8, 1.45, 5.85, 5.35, "Future Translational Roadmap", [
    "1. Base & Prime Editing Extension: Add bystander-window editing efficiency models for ABE8e, CBE4max, and pegRNA RTT/PBS optimization.",
    "2. Single-Cell Multiome Integration: Ingest patient-specific scATAC-seq BED/BigWig tracks for personalized ex vivo CAR-T and HSC gene therapy.",
    "3. Open-Source Release: Publish peer-reviewed software manuscript (JOSS / Computational Biology and Chemistry) with Zenodo DOI.",
], C_TEAL)

out_pptx = "EpiRepair_CRISPR_Presentation.pptx"
prs.save(out_pptx)
print(f"SUCCESS: Generated 16-slide presentation -> {os.path.abspath(out_pptx)}")