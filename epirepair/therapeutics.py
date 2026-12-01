import requests
import numpy as np

# Clinical Nuclease & Regulatory Element Sizes (bp)
NUCLEASE_ORFS = {
    "SpCas9 (Streptococcus pyogenes, NGG)": 4104,
    "SaCas9 (Staphylococcus aureus, NNGRRT)": 3159,
    "AsCas12a (Acidaminococcus, TTTV)": 3921,
    "Cas12f1 / Un1Cas12f1 (Mini-Cas, TTTR)": 1587,
    "ABE8e-SpCas9 (Adenine Base Editor)": 4695,
}

VECTOR_CAPACITIES = {
    "AAV (Single-Vector Clinical Limit)": 4700,
    "Dual-AAV Split-Intein System": 9000,
    "Lentivirus (Third-Gen SIN Vector)": 8500,
    "Non-Viral LNP (mRNA / RNP Delivery)": 25000,
}

# Known TLR7/8 & RIG-I immunostimulatory RNA motifs (converted to DNA spacer equivalents)
IMMUNOSTIMULATORY_MOTIFS = {
    "TGTGT": ("TLR7/8 GU-rich agonist motif", 0.35),
    "GTGTG": ("TLR7/8 GU-rich agonist motif", 0.35),
    "GTCCTTCAA": ("TLR7/8 potent IFN-alpha motif (GUCCUUCAA)", 0.55),
    "TTGTT": ("TLR8 uridine-rich motif (UUGUU)", 0.30),
    "TTTT": ("Pol-III premature terminator & RIG-I U-tract", 0.40),
    "GGGG": ("G-quadruplex structural steric block", 0.25),
}


def evaluate_viral_packaging(
    nuclease_name: str,
    vector_name: str,
    promoter_bp: int = 250,
    sgrna_cassette_bp: int = 110,
    itr_ltr_overhead_bp: int = 290,
    extra_cargo_bp: int = 0,
) -> dict:
    """Verify exact construct bp against clinical viral vector packaging limits."""
    orf_bp = NUCLEASE_ORFS.get(nuclease_name, 4104)
    limit_bp = VECTOR_CAPACITIES.get(vector_name, 4700)
    total_bp = orf_bp + promoter_bp + sgrna_cassette_bp + itr_ltr_overhead_bp + extra_cargo_bp
    margin_bp = limit_bp - total_bp
    fits = margin_bp >= 0

    recommendation = "PASS: Fits within clinical packaging limit."
    if not fits:
        recommendation = (
            f"FAIL (+{abs(margin_bp)} bp over {limit_bp} bp limit): Switch to SaCas9 (3,159 bp), "
            "Cas12f1 (1,587 bp), Dual-AAV split-intein, or LNP-RNP delivery."
        )

    return {
        "nuclease": nuclease_name,
        "vector": vector_name,
        "total_construct_bp": total_bp,
        "vector_limit_bp": limit_bp,
        "packaging_margin_bp": margin_bp,
        "packaging_status": "PASS" if fits else "EXCEEDS LIMIT",
        "recommendation": recommendation,
    }


def screen_innate_immunogenicity(spacer_20nt: str) -> dict:
    """Screen 20-nt sgRNA spacer for TLR7/8 GU-rich motifs and self-complementary RIG-I hairpins."""
    seq = spacer_20nt.upper().strip()[:20]
    triggered = []
    penalty = 0.0

    for motif, (desc, weight) in IMMUNOSTIMULATORY_MOTIFS.items():
        if motif in seq:
            triggered.append(f"{motif} ({desc})")
            penalty += weight

    comp = str.maketrans("ACGT", "TGCA")
    five_prime = seq[:6]
    three_prime_rc = seq[14:20].translate(comp)[::-1]
    hairpin_matches = sum(a == b for a, b in zip(five_prime, three_prime_rc))
    if hairpin_matches >= 5:
        triggered.append(f"5'-3' terminal stem-loop ({hairpin_matches}/6 bp match — RIG-I hairpin risk)")
        penalty += 0.30

    risk_score = min(1.0, round(penalty, 3))
    tier = "LOW (Safe)" if risk_score < 0.25 else ("MODERATE" if risk_score < 0.50 else "HIGH (Modify/Avoid)")

    return {
        "immunogenicity_risk_score": risk_score,
        "immunogenicity_tier": tier,
        "detected_motifs": triggered if triggered else ["None detected"],
    }


def fetch_gene_isoform_penetrance(gene_symbol: str, species: str = "homo_sapiens") -> dict:
    """
    Query Ensembl REST API to retrieve all protein-coding splice isoforms and
    exon inclusion frequencies to prevent exon-skipping escape.
    """
    url = f"https://rest.ensembl.org/lookup/symbol/{species}/{gene_symbol.strip()}?expand=1"
    headers = {"Content-Type": "application/json"}
    try:
        resp = requests.get(url, headers=headers, timeout=10)
        if resp.status_code != 200:
            return {"status": "error", "message": f"Ensembl lookup failed (HTTP {resp.status_code})"}
        data = resp.json()
        transcripts = [
            t for t in data.get("Transcript", [])
            if t.get("biotype") == "protein_coding"
        ]
        if not transcripts:
            return {"status": "error", "message": "No protein-coding transcripts found."}

        exon_counts = {}
        exon_coords = {}
        for t in transcripts:
            seen_in_tx = set()
            for ex in t.get("Exon", []):
                eid = ex["id"]
                if eid not in seen_in_tx:
                    exon_counts[eid] = exon_counts.get(eid, 0) + 1
                    exon_coords[eid] = (ex["start"], ex["end"], ex.get("seq_region_name", data.get("seq_region_name")))
                    seen_in_tx.add(eid)

        n_tx = len(transcripts)
        exon_table = []
        for eid, count in exon_counts.items():
            penetrance = count / n_tx
            start, end, chrom = exon_coords[eid]
            exon_table.append({
                "Exon_ID": eid,
                "Chrom": f"chr{chrom}",
                "Start": start,
                "End": end,
                "Length_bp": abs(end - start) + 1,
                "Isoforms_Included": f"{count}/{n_tx}",
                "Isoform_Penetrance_%": round(penetrance * 100.0, 1),
                "Exon_Skipping_Risk": "LOW (Constitutive)" if penetrance >= 0.80 else "HIGH (Alternative Exon)",
            })

        exon_table.sort(key=lambda x: (-x["Isoform_Penetrance_%"], x["Start"]))
        return {
            "status": "ok",
            "gene_symbol": data.get("display_name", gene_symbol.upper()),
            "ensembl_id": data.get("id"),
            "chrom": f"chr{data.get('seq_region_name')}",
            "total_coding_isoforms": n_tx,
            "exons": exon_table,
        }
    except Exception as e:
        return {"status": "error", "message": str(e)}