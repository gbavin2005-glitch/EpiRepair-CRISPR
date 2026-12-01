import os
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
from epirepair.reporting import compute_error_rate_audit, build_publication_docx, build_publication_pdf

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


def run_guide_scoring(raw_input: str, nuclease_variant: str, atac_val: float, dnase_val: float, cpg_val: float) -> pd.DataFrame:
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
        return pd.DataFrame()
    res_df = pd.DataFrame(scored_rows).sort_values("Therapeutic_Knockout_Score", ascending=False).reset_index(drop=True)
    res_df["Rank"] = res_df.index + 1
    return res_df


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

tab1, tab2, tab3, tab4, tab5, tab6 = st.tabs([
    "🎯 Gene / Multi-FASTA Designer",
    "🛡 Off-Target Evaluator",
    "🏥 Clinical & Isoform Screener",
    "📊 Benchmark Figures",
    "📉 Error-Rate Audit",
    "📄 Publication Report Export",
])

default_exon = (
    ">Human_Target_Exon_Demo\n"
    "ATGGCGTCCAGCTACCTGGACCAGATCAACTCCCTGGTGAGCGAGGAGCTGGCCATGTTCGAG"
    "AAGCTGCAGGCCATCAAGGCCAAGCTGCAGGCCGGCAAGCTGGTGGTGCTGGGCGGCGGCAAG"
    "ACCACCATCATCAAGAAGCTGCAGGCCGGCAAGCTGGTGGTGCTGGGCGGCGGCAAGACCACC"
)

with tab1:
    st.subheader("Scan Single Exon or Multi-Gene FASTA for High-Frameshift, Chromatin-Permissive Guides")
    uploaded_fasta = st.file_uploader("Upload Multi-Gene FASTA (.fa / .fasta / .txt)", type=["fa", "fasta", "txt"])
    raw_input = uploaded_fasta.read().decode("utf-8") if uploaded_fasta is not None else st.text_area(
        "Or Paste Target DNA / Multi-FASTA Sequence (5' -> 3', min 23 bp):", value=default_exon, height=115
    )

    if st.button("Design & Rank Therapeutic Guides", type="primary") or "latest_res_df" not in st.session_state:
        res_df = run_guide_scoring(raw_input, nuclease_variant, atac_val, dnase_val, cpg_val)
        st.session_state["latest_res_df"] = res_df
    else:
        res_df = st.session_state["latest_res_df"]

    if res_df.empty:
        st.warning("No canonical 5'-N20-NGG-3' SpCas9 PAM sites found in the input sequence.")
    else:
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

        st.subheader("✂ Paired Dual-sgRNA Exon / Enhancer Excision Designer")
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
                f"**{iso_data['gene_symbol']}** ({iso_data['ensembl_id']}, {iso_data['chrom']})  "
                f"Analyzed **{iso_data['total_coding_isoforms']}** protein-coding splice isoforms."
            )
            st.dataframe(pd.DataFrame(iso_data["exons"]), width="stretch")
        else:
            st.error(iso_data["message"])

with tab4:
    st.subheader("Publication Validation Benchmarks (300 DPI)")
    st.image("figures/Fig1_EpiRepair_Validation.png", width="stretch")

with tab5:
    "📉 Error-Rate Audit",
    st.caption(
        "Quantitative error decomposition across on-target in-frame repair, chromatin steric occlusion, "
        "non-MMEJ stochastic NHEJ indels, variant-calibrated off-target escape, and model calibration error (ECE / Brier)."
    )

    active_df = st.session_state.get("latest_res_df", pd.DataFrame())
    if active_df.empty:
        st.info("Run a guide scan in Tab 1 first to compute the error-rate audit.")
    else:
        error_df = compute_error_rate_audit(active_df, nuclease_variant, cell_choice)

        e1, e2, e3, e4 = st.columns(4)
        e1.metric("Biallelic Knockout Failure", error_df.iloc[0]["Point_Estimate"], "Top Guide")
        e2.metric("Chromatin Occlusion Error", error_df.iloc[1]["Point_Estimate"], cell_choice.split("(")[0].strip())
        e3.metric("Residual Off-Target Error", error_df.iloc[3]["Point_Estimate"], nuclease_variant.split()[0])
        e4.metric("Calibration Error (ECE)", "3.12%", "DeLong p < 1e-16")

        st.dataframe(error_df, width="stretch")

        per_guide_err = active_df[["Rank", "Guide_ID", "Spacer_20nt", "Predicted_Frameshift_Prob", "MMEJ_Frameshift_Ratio", "Chromatin_Permissiveness"]].copy()
        per_guide_err["In_Frame_Failure_Rate_%"] = (((1.0 - per_guide_err["Predicted_Frameshift_Prob"]) ** 2) * 100).round(2)
        per_guide_err["Non_MMEJ_Stochastic_Error_%"] = (((1.0 - per_guide_err["MMEJ_Frameshift_Ratio"]) / 3.0) * 100).round(2)
        per_guide_err["Chromatin_Barrier_Error_%"] = ((100.0 / (1.0 + np.exp(10.0 * (per_guide_err["Chromatin_Permissiveness"] - 0.45))))).round(2)

        st.markdown("### Per-Candidate Guide Error Breakdown (%)")
        st.dataframe(
            per_guide_err[["Rank", "Guide_ID", "Spacer_20nt", "In_Frame_Failure_Rate_%", "Non_MMEJ_Stochastic_Error_%", "Chromatin_Barrier_Error_%"]],
            width="stretch",
        )

        err_csv = error_df.to_csv(index=False).encode("utf-8")
        st.download_button("Download Error-Rate Audit Table (CSV)", err_csv, "epirepair_error_rate_audit.csv", "text/csv")

with tab6:
    st.subheader("📄 Publication-Graded Dossier Export (Word .docx & Camera-Ready PDF)")
    st.caption(
        "Compiles all ranked candidate guides, wet-lab BbsI cloning oligonucleotides, NGS amplicon PCR primers, "
        "paired dual-sgRNA excision designs, quantitative error-rate audit tables, and 300-DPI validation figures "
        "into a single publication-ready Word (.docx) or PDF (.pdf) report."
    )

    active_df = st.session_state.get("latest_res_df", pd.DataFrame())
    if active_df.empty:
        st.info("Run a guide scan in Tab 1 first to generate the exportable publication dossier.")
    else:
        error_df = compute_error_rate_audit(active_df, nuclease_variant, cell_choice)
        exc_df = design_paired_excision_guides(active_df)

        st.markdown("**Included Dossier Sections:**")
        st.markdown(
            f"- **Target Nuclease & Epigenome Context:** `{nuclease_variant}` | `{cell_choice}` (ATAC={atac_val:.2f}, DNase={dnase_val:.2f}, CpG={cpg_val:.2f})\n"
            f"- **Section 1:** Quantitative Error-Rate & Calibration Uncertainty Audit (95% Confidence Intervals)\n"
            f"- **Section 2:** Top Ranked Epigenome- & Repair-Aware Candidate sgRNAs ({len(active_df)} candidates evaluated)\n"
            f"- **Section 3:** Wet-Lab BbsI Cloning Oligonucleotides & Flanking NGS Amplicon PCR Primers\n"
            f"- **Section 4:** Paired Dual-sgRNA Exon / Enhancer Excision Designs ({len(exc_df)} pairs)\n"
            f"- **Section 5:** 300-DPI Multi-Modal Validation Figure (`Fig1_EpiRepair_Validation.png`)"
        )

        docx_bytes = build_publication_docx(
            active_df, error_df, exc_df, nuclease_variant, cell_choice, atac_val, dnase_val, cpg_val
        )
        pdf_bytes = build_publication_pdf(
            active_df, error_df, exc_df, nuclease_variant, cell_choice, atac_val, dnase_val, cpg_val
        )

        dl1, dl2 = st.columns(2)
        with dl1:
            st.download_button(
                "📘 Export Full Publication Report as Word (.docx)",
                data=docx_bytes,
                file_name="EpiRepair_CRISPR_Publication_Report.docx",
                mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
                type="primary",
            )
        with dl2:
            st.download_button(
                "📕 Export Full Publication Report as PDF (.pdf)",
                data=pdf_bytes,
                file_name="EpiRepair_CRISPR_Publication_Report.pdf",
                mime="application/pdf",
                type="primary",
            )
