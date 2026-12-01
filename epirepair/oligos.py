import pandas as pd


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