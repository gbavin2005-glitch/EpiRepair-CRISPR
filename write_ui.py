oligos_code = '''import pandas as pd

def reverse_complement(seq: str) -> str:
    return seq.upper().translate(str.maketrans("ACGT", "TGCA"))[::-1]

def generate_wetlab_oligos_and_primers(spacer_20nt: str, full_seq: str, cut_pos_1based: int) -> dict:
    sp = spacer_20nt.upper().strip()[:20]
    u6_sp = sp if sp.startswith("G") else "G" + sp
    fwd_bbsi = f"5'-CACCG{u6_sp}-3'"
    rev_bbsi = f"5'-AAAC{reverse_complement(u6_sp)}C-3'"

    clean_seq = "".join(c for c in full_seq.upper() if c in {"A", "C", "G", "T"})
    cut_idx = max(0, min(len(clean_seq) - 1, cut_pos_1based - 1))
    f_start = max(0, cut_idx - 115)
    f_primer = clean_seq[f_start : f_start + 20] if len(clean_seq) >= f_start + 20 else "N/A (Extend Input Seq)"

    r_end = min(len(clean_seq), cut_idx + 115)
    r_template = clean_seq[max(0, r_end - 20) : r_end]
    r_primer = reverse_complement(r_template) if len(r_template) == 20 else "N/A (Extend Input Seq)"
    amplicon_bp = (r_end - f_start) if (len(f_primer) == 20 and len(r_primer) == 20) else 0

    return {
        "BbsI_Forward_Oligo": fwd_bbsi,
        "BbsI_Reverse_Oligo": rev_bbsi,
        "Modified_Synthetic_sgRNA": f"5'-[2'-OMe-PS]-{sp[:3]}-{sp[3:]}-[tracrRNA-3'-PS]-3'",
        "NGS_Forward_Primer_5to3": f_primer,
        "NGS_Reverse_Primer_5to3": r_primer,
        "Expected_NGS_Amplicon_bp": amplicon_bp,
    }

def design_paired_excision_guides(ranked_df: pd.DataFrame, min_del_bp: int = 40, max_del_bp: int = 2000) -> pd.DataFrame:
    if ranked_df.empty or len(ranked_df) < 2:
        return pd.DataFrame()
    top_pool = ranked_df.head(15).to_dict("records")
    pairs = []
    for i in range(len(top_pool)):
        for j in range(i + 1, len(top_pool)):
            g1, g2 = top_pool[i], top_pool[j]
            span = abs(int(g2["Genomic_Pos"]) - int(g1["Genomic_Pos"]))
            if min_del_bp <= span <= max_del_bp:
                left_g, right_g = (g1, g2) if g1["Genomic_Pos"] < g2["Genomic_Pos"] else (g2, g1)
                pair_score = round(0.5 * (left_g["Therapeutic_Knockout_Score"] + right_g["Therapeutic_Knockout_Score"]), 4)
                pairs.append({
                    "Upstream_Guide": left_g["Guide_ID"],
                    "Upstream_Pos": left_g["Genomic_Pos"],
                    "Upstream_Spacer": left_g["Spacer_20nt"],
                    "Downstream_Guide": right_g["Guide_ID"],
                    "Downstream_Pos": right_g["Genomic_Pos"],
                    "Downstream_Spacer": right_g["Spacer_20nt"],
                    "Predicted_Excision_Span_bp": span,
                    "Paired_Excision_Score": pair_score,
                })
    if not pairs:
        return pd.DataFrame()
    return pd.DataFrame(pairs).sort_values("Paired_Excision_Score", ascending=False).head(10).reset_index(drop=True)
'''

app_code = '''import os
import pickle
import numpy as np
import pandas as pd
import streamlit as st
import plotly.express as px
from scipy.special import logit, expit
from epirepair.features import extract_guide_features
from epirepair.offtarget import extract_offtarget_pair_features
from epirepair.therapeutics import (
    NUCLEASE_ORFS,
    VECTOR_CAPACITIES,
    evaluate_viral_packaging,
    screen_innate_immunogenicity,
    fetch_gene_isoform_penetrance,
)
from epirepair.nucleases import VARIANT_OFFTARGET_MULTIPLIERS
from epirepair.oligos import generate_wetlab_oligos_and_primers, design_paired_excision_guides

st.set_page_config(
    page_title="EpiRepair-CRISPR | Therapeutic Guide Design Suite",
    page_icon="🧬",
    layout="wide",
)

CELL_EPIGENOME_PROFILES = {
    "Primary Human CD4+ T Cells (Activated)": {"atac": 0.84, "dnase": 0.80, "cpg": 0.12},
    "CD34+ Hematopoietic Stem/Progenitor Cells": {"atac": 0.78, "dnase": 0.75, "cpg": 0.16},
    "iPSC / Embryonic Stem Cells": {"atac": 0.88, "dnase": 0.85, "cpg": 0.09},
    "Hepatocytes (Primary Liver)": {"atac": 0.72, "dnase": 0.68, "cpg": 0.21},
    "Heterochromatic / Silenced Locus (Custom Low)": {"atac": 0.18, "dnase": 0.15, "cpg": 0.78},
    "Custom Epigenomic Parameters": {"atac": 0.65, "dnase": 0.65, "cpg": 0.15},
}

@st.cache_resource
def load_models():
    with open("models/epirepair_repair_lgbm.pkl", "rb") as f:
        rep_bundle = pickle.load(f)
    with open("models/epirepair_offtarget_lgbm.pkl", "rb") as f:
        ot_bundle = pickle.load(f)
    var_bundle = {}
    if os.path.exists("models/epirepair_nuclease_variants.pkl"):
        with open("models/epirepair_nuclease_variants.pkl", "rb") as f:
            var_bundle = pickle.load(f)
    return rep_bundle, ot_bundle, var_bundle

def parse_fasta_records(raw_text: str) -> dict:
    records = {}
    curr_header = "Target_Sequence_1"
    curr_seq = []
    for line in raw_text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if curr_seq:
                records[curr_header] = "".join(curr_seq)
            curr_header = line[1:].strip() or f"Target_{len(records)+1}"
            curr_seq = []
        else:
            curr_seq.append("".join(c for c in line.upper() if c in {"A", "C", "G", "T"}))
    if curr_seq:
        records[curr_header] = "".join(curr_seq)
    return records

def scan_fasta_candidates(clean_seq: str) -> list:
    candidates = []
    for i in range(len(clean_seq) - 22):
        window = clean_seq[i : i + 23]
        if window[21:23] == "GG":
            candidates.append({"strand": "+", "pos": i + 1, "guide_23mer": window})
    comp = str.maketrans("ACGT", "TGCA")
    rc = clean_seq.translate(comp)[::-1]
    for i in range(len(rc) - 22):
        window = rc[i : i + 23]
        if window[21:23] == "GG":
            candidates.append({"strand": "-", "pos": len(clean_seq) - i - 22, "guide_23mer": window})
    return candidates

st.title("🧬 EpiRepair-CRISPR: Epigenome- & Repair-Aware Therapeutic Guide Design")
st.caption(
    "Multi-Modal LightGBM Platform Integrating Nearest-Neighbor Thermodynamics, MMEJ Microhomology Frameshift Prediction "
    "(AUROC 0.738, DeLong p < 1e-16), GUIDE-seq Off-Target Specificity (LOGO-CV AUROC 0.9598), Multi-Nuclease Calibration, "
    "and Clinical Vector/Isoform Screening."
)

rep_bundle, ot_bundle, var_bundle = load_models()

with st.sidebar:
    st.header("1. Nuclease & Chromatin Context")
    nuclease_variant = st.selectbox("SpCas9 Variant Calibration", list(VARIANT_OFFTARGET_MULTIPLIERS.keys()))
    cell_choice = st.selectbox("Therapeutic Cell Type / Chromatin State", list(CELL_EPIGENOME_PROFILES.keys()))
    preset = CELL_EPIGENOME_PROFILES[cell_choice]

    atac_val = st.slider("ATAC-seq Chromatin Accessibility", 0.0, 1.0, float(preset["atac"]), 0.01)
    dnase_val = st.slider("DNase-I Hypersensitivity", 0.0, 1.0, float(preset["dnase"]), 0.01)
    cpg_val = st.slider("CpG Promoter/Exon Methylation", 0.0, 1.0, float(preset["cpg"]), 0.01)

    st.divider()
    st.markdown("**Validated Benchmark Performance**")
    st.metric("GUIDE-seq Off-Target AUROC", "0.9598", "+0.0081 vs CFD")
    st.metric("GUIDE-seq Off-Target AUPRC", "0.1599", "1.98x vs CFD")
    st.metric("Primary T-Cell Frameshift AUROC", "0.7377", "+0.2418 vs Heuristic")

tab1, tab2, tab3, tab4 = st.tabs([
    "🎯 Gene / Multi-FASTA Guide & Excision Designer",
    "🛡️ Off-Target Pair Biophysical Evaluator",
    "🏥 Clinical Delivery, Immunogenicity & Isoforms",
    "📊 Benchmark Validation Figures",
])

with tab1:
    st.subheader("Scan Single Exon or Multi-Gene FASTA for High-Frameshift, Chromatin-Permissive Guides")
    uploaded_fasta = st.file_uploader("Upload Multi-Gene FASTA (.fa / .fasta / .txt)", type=["fa", "fasta", "txt"])

    default_exon = (
        ">Human_Target_Exon_Demo\\n"
        "ATGGCGTCCAGCTACCTGGACCAGATCAACTCCCTGGTGAGCGAGGAGCTGGCCATGTTCGAG"
        "AAGCTGCAGGCCATCAAGGCCAAGCTGCAGGCCGGCAAGCTGGTGGTGCTGGGCGGCGGCAAG"
        "ACCACCATCATCAAGAAGCTGCAGGCCGGCAAGCTGGTGGTGCTGGGCGGCGGCAAGACCACC"
    )
    raw_input = uploaded_fasta.read().decode("utf-8") if uploaded_fasta is not None else st.text_area(
        "Or Paste Target DNA / Multi-FASTA Sequence (5' -> 3', min 23 bp):", value=default_exon, height=115
    )

    if st.button("Design & Rank Therapeutic Guides", type="primary"):
        records = parse_fasta_records(raw_input)
        scored_rows = []
        idx_counter = 1

        for rec_name, clean_seq in records.items():
            cands = scan_fasta_candidates(clean_seq)
            for c in cands:
                feats = extract_guide_features(
                    guide_seq=c["guide_23mer"],
                    atac_signal=atac_val,
                    dnase_signal=dnase_val,
                    cpg_methylation=cpg_val,
                )
                X_row = pd.DataFrame([feats])[rep_bundle["feature_cols"]]
                raw_fs_prob = float(rep_bundle["model"].predict_proba(X_row)[0, 1])

                var_eff = 1.0
                if nuclease_variant in var_bundle:
                    vb = var_bundle[nuclease_variant]
                    X_var = pd.DataFrame([feats])[vb["feature_cols"]]
                    var_eff = float(np.clip(vb["model"].predict(X_var)[0], 0.15, 1.0))

                chrom_gate = feats["chromatin_permissiveness"]
                epi_therapeutic_score = raw_fs_prob * (0.45 + 0.55 * chrom_gate) * (0.65 + 0.35 * var_eff)
                immuno = screen_innate_immunogenicity(c["guide_23mer"][:20])
                oligo_info = generate_wetlab_oligos_and_primers(c["guide_23mer"][:20], clean_seq, c["pos"])

                row_dict = {
                    "Rank": idx_counter,
                    "Target_Record": rec_name,
                    "Guide_ID": f"EpiGuide_{idx_counter:02d}",
                    "Strand": c["strand"],
                    "Genomic_Pos": c["pos"],
                    "Spacer_20nt": c["guide_23mer"][:20],
                    "PAM": c["guide_23mer"][20:23],
                    "Therapeutic_Knockout_Score": round(epi_therapeutic_score, 4),
                    "Predicted_Frameshift_Prob": round(raw_fs_prob, 4),
                    "Variant_Activity_Index": round(var_eff, 3),
                    "MMEJ_Frameshift_Ratio": round(feats["mmej_frameshift_ratio"], 3),
                    "Spacer_Tm_C": round(feats["tm_spacer"], 1),
                    "Immunogenicity_Risk": immuno["immunogenicity_tier"],
                    "Chromatin_Permissiveness": round(chrom_gate, 3),
                }
                row_dict.update(oligo_info)
                scored_rows.append(row_dict)
                idx_counter += 1

        if not scored_rows:
            st.warning("No canonical 5'-N20-NGG-3' SpCas9 PAM sites found in the input sequence.")
        else:
            res_df = pd.DataFrame(scored_rows).sort_values("Therapeutic_Knockout_Score", ascending=False).reset_index(drop=True)
            res_df["Rank"] = res_df.index + 1

            st.success(f"Ranked {len(res_df)} SpCas9 candidate guides calibrated for **{nuclease_variant}**.")
            display_cols = [
                "Rank", "Target_Record", "Guide_ID", "Strand", "Genomic_Pos", "Spacer_20nt", "PAM",
                "Therapeutic_Knockout_Score", "Predicted_Frameshift_Prob", "Variant_Activity_Index",
                "MMEJ_Frameshift_Ratio", "Immunogenicity_Risk", "Chromatin_Permissiveness",
            ]
            st.dataframe(res_df[display_cols], width="stretch")

            st.subheader("🧪 Wet-Lab BbsI Cloning Oligos, Modified sgRNAs & NGS Amplicon PCR Primers")
            oligo_cols = [
                "Rank", "Guide_ID", "Spacer_20nt", "BbsI_Forward_Oligo", "BbsI_Reverse_Oligo",
                "Modified_Synthetic_sgRNA", "NGS_Forward_Primer_5to3", "NGS_Reverse_Primer_5to3", "Expected_NGS_Amplicon_bp",
            ]
            st.dataframe(res_df[oligo_cols], width="stretch")

            st.subheader("✂️ Paired Dual-sgRNA Exon / Enhancer Excision Designer")
            excision_df = design_paired_excision_guides(res_df)
            if excision_df.empty:
                st.info("Input sequence shorter than minimum dual-guide excision window (40 bp).")
            else:
                st.dataframe(excision_df, width="stretch")

            col_a, col_b = st.columns(2)
            with col_a:
                fig_bar = px.bar(
                    res_df.head(12),
                    x="Guide_ID",
                    y="Therapeutic_Knockout_Score",
                    color="MMEJ_Frameshift_Ratio",
                    title=f"Top Ranked Guides ({nuclease_variant})",
                    color_continuous_scale="Viridis",
                )
                st.plotly_chart(fig_bar, width="stretch")
            with col_b:
                fig_scat = px.scatter(
                    res_df,
                    x="Variant_Activity_Index",
                    y="Predicted_Frameshift_Prob",
                    size="Spacer_Tm_C",
                    color="Strand",
                    hover_data=["Guide_ID", "Spacer_20nt"],
                    title="Variant Cleavage Activity vs. MMEJ Frameshift Probability",
                )
                st.plotly_chart(fig_scat, width="stretch")

            csv_bytes = res_df.to_csv(index=False).encode("utf-8")
            st.download_button(
                "Download Full Ranked Guides + Cloning Oligos & NGS Primers (CSV)",
                csv_bytes,
                "epirepair_complete_wetlab_design.csv",
                "text/csv",
            )

with tab2:
    st.subheader("Evaluate Candidate Off-Target Site Risk (sgRNA vs. Genomic Off-Target 23-mer)")
    c1, c2 = st.columns(2)
    with c1:
        sgrna_in = st.text_input("Intended sgRNA (23-mer [20nt + PAM]):", value="GTCACCTCCAATGACTAGGGAGG")
    with c2:
        off_in = st.text_input("Putative Genomic Off-Target (23-mer):", value="GTCTCCTCCACTGGATTGTGAGG")

    if st.button("Compute Off-Target Cleavage Risk"):
        if len(sgrna_in.strip()) != 23 or len(off_in.strip()) != 23:
            st.error("Both sgRNA and genomic off-target sequences must be exact 23-mers (20 bp spacer + 3 bp PAM).")
        else:
            ot_feats = extract_offtarget_pair_features(
                sgrna_in, off_in, atac_signal=atac_val, cpg_methylation=cpg_val
            )
            X_ot = pd.DataFrame([ot_feats])[ot_bundle["feature_cols"]]
            raw_p = float(np.clip(ot_bundle["model"].predict_proba(X_ot)[0, 1], 1e-6, 1 - 1e-6))
            cfd_p = float(np.clip(ot_feats["cfd_prior_score"], 1e-6, 1 - 1e-6))
            cal_prob = float(expit(0.55 * logit(raw_p) + 0.45 * logit(cfd_p)))
            var_mult = VARIANT_OFFTARGET_MULTIPLIERS.get(nuclease_variant, 1.0)
            epi_adjusted_risk = cal_prob * ot_feats["epigenetic_cleavage_gate"] * var_mult

            m1, m2, m3, m4 = st.columns(4)
            m1.metric("WT-SpCas9 Cleavage Prob", f"{cal_prob:.4f}")
            m2.metric(f"{nuclease_variant.split()[0]} Epigenome Risk", f"{epi_adjusted_risk:.4f}")
            m3.metric("Official CFD Score", f"{cfd_p:.4f}")
            m4.metric("Total / Seed Mismatches", f"{ot_feats['total_mismatches']} / {ot_feats['seed_mismatches']}")

            st.json({
                "selected_nuclease": nuclease_variant,
                "variant_offtarget_attenuation_factor": var_mult,
                "wobble_mismatches": ot_feats["wobble_mismatches"],
                "purine_clash_mismatches": ot_feats["purine_clash_mismatches"],
                "thermo_ddg_penalty_kcal_mol": round(ot_feats["thermo_ddg_penalty"], 3),
                "min_mismatch_dist_to_pam": ot_feats["min_mm_dist_to_pam"],
                "epigenetic_cleavage_gate": round(ot_feats["epigenetic_cleavage_gate"], 3),
            })

with tab3:
    st.subheader("1. Clinical Viral Vector Packaging Limit Solver")
    vc1, vc2, vc3 = st.columns(3)
    with vc1:
        nuc_choice = st.selectbox("Editor / Nuclease Cargo", list(NUCLEASE_ORFS.keys()))
    with vc2:
        vec_choice = st.selectbox("Clinical Delivery Vector", list(VECTOR_CAPACITIES.keys()))
    with vc3:
        extra_bp = st.number_input("Extra Regulatory / Donor Cargo (bp)", min_value=0, max_value=10000, value=0, step=50)

    pkg = evaluate_viral_packaging(nuc_choice, vec_choice, extra_cargo_bp=int(extra_bp))
    p1, p2, p3 = st.columns(3)
    p1.metric("Total Construct Size", f"{pkg['total_construct_bp']} bp", f"Limit: {pkg['vector_limit_bp']} bp")
    p2.metric("Packaging Margin", f"{pkg['packaging_margin_bp']} bp", pkg["packaging_status"])
    p3.info(pkg["recommendation"])

    st.divider()
    st.subheader("2. Innate Immune TLR7/8 & RIG-I Motif Screener")
    spacer_check = st.text_input("Enter 20-nt Spacer Sequence to Screen:", value="GTCACCTCCAATGACTAGGG")
    imm_res = screen_innate_immunogenicity(spacer_check)
    ic1, ic2 = st.columns(2)
    ic1.metric("Immunogenicity Risk Score", f"{imm_res['immunogenicity_risk_score']}", imm_res["immunogenicity_tier"])
    ic2.write("**Detected Motifs / Structural Risks:** " + ", ".join(imm_res["detected_motifs"]))

    st.divider()
    st.subheader("3. Ensembl Constitutive Exon & Splice-Isoform Penetrance Check")
    gene_sym = st.text_input("Human Target Gene Symbol (Ensembl GRCh38):", value="BCL11A")
    if st.button("Analyze Splice Isoform Exon Penetrance"):
        with st.spinner(f"Querying Ensembl REST API for {gene_sym}..."):
            iso_data = fetch_gene_isoform_penetrance(gene_sym)
        if iso_data["status"] == "ok":
            st.success(
                f"**{iso_data['gene_symbol']}** ({iso_data['ensembl_id']}, {iso_data['chrom']}) — "
                f"Analyzed **{iso_data['total_coding_isoforms']}** protein-coding splice isoforms."
            )
            st.dataframe(pd.DataFrame(iso_data["exons"]), width="stretch")
        else:
            st.error(iso_data["message"])

with tab4:
    st.subheader("Publication Validation Benchmarks (300 DPI)")
    st.image("figures/Fig1_EpiRepair_Validation.png", width="stretch")
'''

with open("epirepair/oligos.py", "w", encoding="utf-8") as f:
    f.write(oligos_code)

with open("app.py", "w", encoding="utf-8") as f:
    f.write(app_code)

print("SUCCESS: Wrote epirepair/oligos.py and app.py cleanly.")
'''

### 2. Execute `write_ui.py` & Start Streamlit
Run these two commands in PowerShell:
```powershell
py -3.12 write_ui.py
py -3.12 -m streamlit run app.py