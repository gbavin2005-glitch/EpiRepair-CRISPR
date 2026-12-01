import numpy as np
import pandas as pd
from itertools import product

NN_PARAMS = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2), "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7), "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0), "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4), "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}

BASES = ["A", "C", "G", "T"]
DINUCS = ["".join(p) for p in product(BASES, repeat=2)]


def calc_melting_temp(seq: str, na_conc: float = 0.05, oligo_conc: float = 2.5e-7) -> float:
    seq = seq.upper()
    dh, ds = 0.2, -5.7
    for i in range(len(seq) - 1):
        pair = seq[i : i + 2]
        if pair in NN_PARAMS:
            h, s = NN_PARAMS[pair]
            dh += h
            ds += s
    ds_salt = ds + 0.368 * (len(seq) - 1) * np.log(na_conc)
    tm = (dh * 1000.0) / (ds_salt + 1.987 * np.log(oligo_conc / 4.0)) - 273.15
    return float(tm)


def compute_mmej_microhomology_score(seq: str, cut_pos: int = 17) -> dict:
    """
    Quantify flanking microhomology arms around the SpCas9 cut site (position 17 in a 23-mer).
    Strong microhomology drives MMEJ-mediated deletions and frameshift predictability.
    """
    seq = seq.upper()
    left = seq[max(0, cut_pos - 12) : cut_pos]
    right = seq[cut_pos : min(len(seq), cut_pos + 12)]

    mh_score = 0.0
    max_mh_len = 0
    frameshift_mh_weight = 0.0
    inframe_mh_weight = 0.0

    for k in range(2, 7):
        for i in range(len(left) - k + 1):
            sub = left[i : i + k]
            gc_bonus = 1.0 + 0.25 * (sub.count("G") + sub.count("C"))
            for j in range(len(right) - k + 1):
                if right[j : j + k] == sub:
                    del_len = (len(left) - i) + j
                    dist_decay = np.exp(-0.12 * del_len)
                    weight = (k ** 1.5) * gc_bonus * dist_decay
                    mh_score += weight
                    max_mh_len = max(max_mh_len, k)
                    if del_len % 3 != 0:
                        frameshift_mh_weight += weight
                    else:
                        inframe_mh_weight += weight

    total_mh = frameshift_mh_weight + inframe_mh_weight + 1e-6
    return {
        "mmej_total_score": mh_score,
        "mmej_max_arm_len": max_mh_len,
        "mmej_frameshift_ratio": frameshift_mh_weight / total_mh,
        "cut_site_dinuc_GC": int(seq[cut_pos - 1 : cut_pos + 1] in {"GC", "CG", "GG", "CC"}),
        "cut_pos_minus1_A_or_T": int(seq[cut_pos - 1] in {"A", "T"}),
        "cut_pos_plus1_G": int(seq[cut_pos] == "G"),
    }


def extract_guide_features(
    guide_seq: str,
    atac_signal: float = 0.5,
    dnase_signal: float = 0.5,
    cpg_methylation: float = 0.1,
) -> dict:
    """
    Accepts either a 23-mer [20bp spacer + 3bp PAM] or a 30-mer [4bp + 20bp spacer + 3bp PAM + 3bp].
    Normalizes internally to the canonical 23-mer target window.
    """
    raw = guide_seq.upper().strip()
    if len(raw) == 30:
        seq23 = raw[4:27]
    elif len(raw) == 23:
        seq23 = raw
    else:
        raise ValueError(f"Expected 23-mer or 30-mer sequence, got length {len(raw)}")

    spacer = seq23[0:20]
    seed = spacer[12:20]      # PAM-proximal 8 bp seed
    non_seed = spacer[0:12]   # PAM-distal 12 bp
    pam = seq23[20:23]

    feats = {}
    # 1. Positional 1-mer and 2-mer encodings across canonical 23-mer
    for idx, base in enumerate(seq23):
        for b in BASES:
            feats[f"pos{idx}_{b}"] = int(base == b)

    for idx in range(len(seq23) - 1):
        dinuc = seq23[idx : idx + 2]
        for d in DINUCS:
            feats[f"di{idx}_{d}"] = int(dinuc == d)

    # 2. Thermodynamics & Composition
    feats["spacer_gc"] = (spacer.count("G") + spacer.count("C")) / 20.0
    feats["seed_gc"] = (seed.count("G") + seed.count("C")) / 8.0
    feats["non_seed_gc"] = (non_seed.count("G") + non_seed.count("C")) / 12.0
    feats["gc_asymmetry"] = feats["seed_gc"] - feats["non_seed_gc"]
    feats["tm_spacer"] = calc_melting_temp(spacer)
    feats["tm_seed"] = calc_melting_temp(seed)
    feats["tm_non_seed"] = calc_melting_temp(non_seed)
    feats["pam_gg_dinuc"] = int(pam[1:3] == "GG")
    feats["poly_t_flag"] = int("TTTT" in spacer)

    # 3. DNA Repair / Microhomology Features (cut between index 16 and 17)
    feats.update(compute_mmej_microhomology_score(seq23, cut_pos=17))

    # 4. Epigenomic Accessibility Features
    feats["atac_accessibility"] = float(atac_signal)
    feats["dnase_hypersensitivity"] = float(dnase_signal)
    feats["cpg_methylation"] = float(cpg_methylation)
    feats["chromatin_permissiveness"] = (
        0.5 * float(atac_signal) + 0.5 * float(dnase_signal)
    ) * (1.0 - 0.7 * float(cpg_methylation))

    return feats


def featurize_dataframe(df: pd.DataFrame) -> pd.DataFrame:
    seq_col = "GuideSeq" if "GuideSeq" in df.columns else "context_30mer"
    rows = []
    for _, row in df.iterrows():
        rows.append(
            extract_guide_features(
                guide_seq=row[seq_col],
                atac_signal=row.get("atac_signal", 0.5),
                dnase_signal=row.get("dnase_signal", 0.5),
                cpg_methylation=row.get("cpg_methylation", 0.1),
            )
        )
    return pd.DataFrame(rows)