#!/usr/bin/env python3
"""Build a self-contained, zero-CDN interactive HTML supplement
for Conjecture #01 (`conjecture-01-viral-ubiquitin-decoy`).

Reads curated tables and publication figures from `data/` and `figures/`
and writes `interactive_supplement.html` in the conjecture directory.

Run via:
  uv run --with pillow python3 conjecture-01-viral-ubiquitin-decoy/scripts/build_interactive_supplement.py
"""
import base64
import csv
import io
import json
import math
import subprocess
from pathlib import Path
from PIL import Image

CONJ_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = CONJ_DIR / "data"
FIG_DIR = CONJ_DIR / "figures"
PYMOL_DIR = FIG_DIR / "pymol"
OUT_HTML = CONJ_DIR / "interactive_supplement.html"


def get_git_short_hash() -> str:
    return subprocess.check_output(
        ["git", "-C", str(CONJ_DIR.parent), "rev-parse", "--short", "HEAD"],
        text=True,
    ).strip()

HUMAN_UB = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"


def read_csv_rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def fnum(val):
    if val is None:
        return None
    s = str(val).strip()
    if s in ("", "nan", "NaN", "None", "NA"):
        return None
    try:
        v = float(s)
        return None if (math.isnan(v) or math.isinf(v)) else v
    except ValueError:
        return None


def encode_png_optimized(path: Path, max_w: int = 1900) -> str:
    """Resize gently to crisp retina width and re-compress as PNG data URI."""
    im = Image.open(path)
    if im.width > max_w:
        new_h = int(round(im.height * (max_w / im.width)))
        im = im.resize((max_w, new_h), Image.Resampling.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, format="PNG", optimize=True, compress_level=9)
    b64 = base64.b64encode(buf.getvalue()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def build_payload():
    core_v = read_csv_rows(DATA_DIR / "viral_core_vub_clean.csv")
    v_mon = [r for r in core_v if r["family"] != "Pandoraviridae"]
    v_gg = [r for r in v_mon if r["gg_competent"] == "True"]

    def compute_hits(rows_in, fam_list, merge_bac=False, thresh=0.10):
        out = {}
        for p in range(1, 77):
            h = 0
            for fam in fam_list:
                sub = [
                    r for r in rows_in
                    if (
                        "Baculoviridae"
                        if (merge_bac and r["family"] in ("Baculoviridae_Alpha", "Baculoviridae_Beta"))
                        else r["family"]
                    ) == fam
                ]
                mf = sum(
                    1 for r in sub
                    if r["mapped_76"][p - 1] != HUMAN_UB[p - 1] and r["mapped_76"][p - 1] != "-"
                ) / len(sub)
                if mf >= thresh:
                    h += 1
            out[p] = h
        return out

    h6 = compute_hits(v_mon, ["Baculoviridae_Alpha", "Baculoviridae_Beta", "Poxviridae_Entomopox", "Phycodnaviridae", "Marseilleviridae", "Imitervirales_Mimiviridae"], False)
    h5 = compute_hits(v_mon, ["Baculoviridae", "Poxviridae_Entomopox", "Phycodnaviridae", "Marseilleviridae", "Imitervirales_Mimiviridae"], True)
    h4 = compute_hits(v_gg, ["Baculoviridae", "Poxviridae_Entomopox", "Phycodnaviridae", "Imitervirales_Mimiviridae"], True)
    v_gg_noyas = [r for r in v_gg if r["accession"] != "A0A5K0UAC6"]
    h4_ny = compute_hits(v_gg_noyas, ["Baculoviridae", "Poxviridae_Entomopox", "Phycodnaviridae", "Imitervirales_Mimiviridae"], True)

    sites_raw = read_csv_rows(DATA_DIR / "site_76_mavor_tsuboyama_merged.csv")
    slac_m33 = {int(r["pos"]): r for r in read_csv_rows(DATA_DIR / "Marseilleviridae_33_expanded_codon_slac.csv")}
    slac_mim = {int(r["pos"]): r for r in read_csv_rows(DATA_DIR / "Mimiviridae_dGG_codon_slac.csv")}
    pdb_c = {int(r["pos"]): r for r in read_csv_rows(DATA_DIR / "structural/pdb_partner_contacts_4.0A_4.5A.csv")}
    hosts = read_csv_rows(DATA_DIR / "host_ubiquitin_panel.csv")
    lys_mat = read_csv_rows(DATA_DIR / "structural/seven_lysines_accessibility_matrix.csv")

    # Map lysine SASA/clearance
    lys_info = {}
    for k in (6, 11, 27, 29, 33, 48, 63):
        free_r = next((r for r in lys_mat if r["state"] == "Free_BFVD_V9SDB1_Q49S" and int(r["pos"]) == k), None)
        rpn_r = next((r for r in lys_mat if r["state"] == "Bound_Rpn13_5V1Y_Xray" and int(r["pos"]) == k), None)
        cue_r = next((r for r in lys_mat if r["state"] == "Bound_UBD_1P3Q_CUEbio" and int(r["pos"]) == k), None)
        dub_r = next((r for r in lys_mat if r["state"] == "Bound_DUB_1NBF_USP7bio" and int(r["pos"]) == k), None)
        lys_info[k] = {
            "free_nz_sasa": fnum(free_r["nz_sasa_free_A2"]) if free_r else None,
            "free_rsa": fnum(free_r["rsa_free"]) if free_r else None,
            "rpn13_free_nz_sasa": fnum(rpn_r["nz_sasa_free_A2"]) if rpn_r else None,
            "rpn13_nz_sasa": fnum(rpn_r["nz_sasa_bound_A2"]) if rpn_r else None,
            "rpn13_dist": fnum(rpn_r["nz_dist_to_partner_A"]) if rpn_r else None,
            "rpn13_delta_sasa": fnum(rpn_r["delta_sasa_A2"]) if rpn_r else None,
            "cue_nz_sasa": fnum(cue_r["nz_sasa_bound_A2"]) if cue_r else None,
            "cue_dist": fnum(cue_r["nz_dist_to_partner_A"]) if cue_r else None,
            "usp7_nz_sasa": fnum(dub_r["nz_sasa_bound_A2"]) if dub_r else None,
            "usp7_dist": fnum(dub_r["nz_dist_to_partner_A"]) if dub_r else None,
        }

    # Landmark biological notes (strictly QC-locked)
    notes = {
        1: "Initiator Met1: cleaved + NatA-compatible co-translational N-terminal α-acetylation on Ser2 (+42.0106 Da) in Megavirus mg507 (2 Ac-Ser2 PSMs; 12 total / 9 virus-unique PSMs) and Moumouvirus ma434 (3 Ac-Ser2 PSMs; 16 total), chemically blocking linear M1 polyubiquitination.",
        2: "Mavor Tier 2 stress-sensitized surface site (DMSO −0.100, min stress −0.278); 0/4 GG+ viral family hits in the core panel (substituted in CroV ΔG76 [Q2N], Ascoviridae [Q2I], and Pandoraviridae G76D fusions).",
        6: "Canonical Lys6 (0N/4S in 24-CDS Marseilleviridae, p = 1.5×10⁻⁴) AND Mavor Tier 2 stress-only site (1/4 GG+ hits via Yasminevirus A0A5K0UAC6; 0/4 without Yasminevirus). Fully exposed in free solution (NZ SASA 56.9 Å²); sits on the I44 rim (4.4 Å from Rpn13 5V1Y).",
        8: "Canonical Ile44-patch anchor Leu8: 100% invariant across all 33 Marseilleviridae genomes (0N/7S in 24-CDS SLAC, p = 1.1×10⁻⁴; 6-fold synonymous Leu codon jump artifact fixed by QC).",
        11: "Canonical Lys11 (0N/3S in Marseilleviridae, p = 1.4×10⁻³). Stays 100% solvent-exposed (ΔSASA = 0, 14.8 Å clearance) when docked to human Rpn13 (5V1Y). Virus-unique XL-MS cross-link site in Melbournevirus MEL_221c (Reps 1–3).",
        19: "Eukaryote-polymorphic site (>2% div_euk; P19S in A. castellanii & C. variabilis, P19A in B. mori, P19G in D. discoideum). Properly excluded from the 34 strictly conserved eukaryotic surface sites; dark Marseilleviridae column in Fig 1d reflects 100% identity to A. castellanii host Ub.",
        27: "Canonical Lys27 (0N/2S in Marseilleviridae, p = 0.012). Structurally buried core stabilizer (RSA 0.056–0.080).",
        28: "Eukaryote-polymorphic site (A28Q in A. castellanii, A28S in yeast). Excluded from the 34 strictly conserved eukaryotic surface sites; Marseilleviridae matches A. castellanii host Ub.",
        29: "Canonical Lys29 (0N/3S in Marseilleviridae, p = 1.4×10⁻³). Stays 100% solvent-exposed (ΔSASA = 0, 20.4 Å clearance) when docked to human Rpn13 (5V1Y).",
        32: "Mavor Tier 2 stress-only surface site (hit in 2/4 GG+ families even after removing Yasminevirus) AND E1 FCCH-domain contact (2.81–3.66 Å to E1 Arg201/202/239; 19.7 Å from Rpn13). Recurrent viral variant D32E is DMSO-neutral (+0.010), HU-sensitized (−0.136), and folding-stabilizing (+0.315 kcal/mol in 4/4 Tsuboyama constructs). Relaxed in Marseilleviridae (4N/4S).",
        33: "Canonical Lys33 (1N/3S in Marseilleviridae, p = 5.6×10⁻³; K33R in Marseillevirus T19 D2XAP7). Stays 100% solvent-exposed (ΔSASA = 0, 19.3 Å clearance) when docked to Rpn13 (5V1Y). Virus-unique XL-MS site in MEL_221c (Reps 1–3).",
        35: "Mavor Tier 2 stress-only pleiotropic surface site; under relaxed purifying constraint in viral ubiquitins (survives no-Yasminevirus sensitivity) despite strict eukaryotic conservation.",
        39: "E1-exclusive crossover-loop contact (3.18–3.44 Å; 12.0 Å from Rpn13). Strongly relaxed in Marseilleviridae ΔGG (5N/1S across D/I/L/P; note D2XAP7 has WT D39, with K33R/P37F).",
        40: "E1-exclusive crossover-loop contact (10.2 Å from Rpn13). Recurrent variant Q40S is DMSO-neutral (−0.010) yet DTT/HU-sensitized (−0.100/−0.086); relaxed in Marseilleviridae (3N/7S across A/Q/S).",
        42: "Canonical UBD/Rpn13/E1/DUB arginine (0N/10S in 24-CDS Marseilleviridae, p = 2.8×10⁻⁴; 0/143 R→K across non-Pandora viral ubiquitins).",
        44: "Canonical Ile44 hydrophobic patch core: 100% invariant across all 33 Marseilleviridae genomes (0N/0S). Docked clash-free onto human Rpn13 (5V1Y, 0.42–0.45 Å RMSD, 0 clashes < 2.5 Å). Shared across Rpn13, UBDs, DUBs, and ESCRT/autophagy receptors; lost in 73% of Pandoraviridae G76D fusions.",
        46: "Mavor Tier 2 stress-only pleiotropic surface site; under relaxed purifying constraint across viral families (survives no-Yasminevirus sensitivity).",
        48: "Canonical Lys48: 100% invariant across all 33 Marseilleviridae genomes (0N/5S, p = 1.7×10⁻⁵) and 0/11 in Pandoraviridae G76D fusions. Fully exposed in free solution (NZ SASA 56.9 Å²), rim-accessible on Rpn13 (7.6 Å). Note K48 di-Gly peptide LIFAGK[+114]QLEDGR in Melbournevirus virions (4/4 reps) is 100% identical to host P49633 Ub.",
        49: "KEY FINDING — Q49S is 100% exclusive to conjugation-incompetent ΔGG effectors virome-wide (7/26 vs 0/163, Fisher p = 4.31×10⁻⁷; 3 independent intra-Marseilleviridae Fitch-parsimony gains; 4N/0S). Makes 0 contacts ≤ 4.0 Å in human Rpn13 (5V1Y, 4.42 Å, 0 H-bonds), whereas Q49S truncates Q49 — altering the E1 AAD Ile901/Leu940 pocket (rigid S49.OG sits 3.27 Å from Ile901.CD1 in 4II3, 2.90 Å) and abolishing conserved 2.78–3.13 Å DUB H-bonds across 4 DUB complexes.",
        54: "KEY CONVERGENCE — R54K arose independently ≥ 6 times across 5 viral families (Alphabaculovirus Grp I & II, Betabaculovirus HcGV, Orpheovirus/Pithovirus, Mimivirus LCMiAC01, crustacean Nimaviridae_endogenous BDV49910.1) vs 0/143 R→K at R42/R72/R74. Refutes AT-bias (α-Bac GC3 43.4% vs 42.1%, 10/10 AAA, MW p = 0.759; Entomopox GC3 = 16.1%, 0% K). Folding-stabilizing (+0.246 kcal/mol in 4/4 Tsuboyama constructs), DMSO-neutral (−0.007) yet Caffeine/DTT-sensitized (−0.10), and projects 9.13 Å clear of USP2 in experimental 2.10 Å PDB 9WG9 (NZ SASA 50.3 Å²; builds DUB-resistant K54 chains, Negi 2020).",
        57: "Eukaryote-polymorphic site (S57A in A. castellanii & C. variabilis). Properly excluded from the 34 strictly conserved eukaryotic surface sites; Marseilleviridae matches A. castellanii host Ub.",
        60: "Mavor Tier 2 stress-only site. QC structural audit caught that pilot 1P3Q ASU contact (3.80 Å) was a crystal-packing artifact of monomer chain U (true PISA Biomolecule 1 distance = 9.96 Å) and 1NBF contact was cross-ASU (2.40→5.08 Å); removed from UBD15_bio.",
        62: "QC structural audit caught that pilot 1P3Q ASU contact (2.33 Å) was a crystal-packing artifact of monomer chain U (true PISA Biomolecule 1 distance = 13.06 Å); removed from UBD15_bio.",
        63: "Canonical Lys63 (0N/2S in Marseilleviridae, p = 0.012). Stays 100% solvent-exposed (ΔSASA = 0, NZ SASA 52.5 Å², 12.0 Å clearance) when docked to human Rpn13 (5V1Y).",
        68: "Canonical UBD/Rpn13 contact His68: 100% invariant across all 33 Marseilleviridae genomes (0N/4S, p = 1.5×10⁻⁴).",
        70: "Canonical Ile44-patch partner Val70: 100% invariant across all 33 Marseilleviridae genomes (0N/5S, p = 4.1×10⁻³).",
        72: "Canonical UBD/Rpn13/E1/DUB arginine (0N/1S in Marseilleviridae; 0/143 R→K across viral ubiquitins).",
        74: "Terminal Arg74* in conjugation-incompetent ΔGG effectors: 100% invariant across all 33 Marseilleviridae genomes (0N/16S in 24-CDS SLAC, p = 1.4×10⁻⁷; followed directly by 24 TAA, 8 TAG, 1 TGA with 0/33 vestigial GG). Stops 8.56 Å short of ATP α-P in E1 4II3 (2.90 Å; 10.58 Å in human 6DC6), physically blocking adenylation while remaining tightly constrained (heavy DUB/E1 contacts; disordered in human Rpn13 5V1Y).",
        75: "C-terminally truncated in 33/33 Marseilleviridae, 16/16 distinct Megamimivirinae, and Mesomimiviridae FloV-SA2 (ΔGG75–76). Disordered/unused in human Rpn13 (5V1Y) and CUE (1P3Q).",
        76: "C-terminal catalytic Gly76: C-terminally truncated in ΔGG (removes 6.21–7.07 Å reach; in 4II3 [2.90 Å], G76.O → ATP α-P = 3.12 Å and G76.C → ATP α-P = 3.67 Å) and 3 distinct ΔG76 monomers (CroV/Orpheovirus/ChoanoV1), and mutated to G76D in 11/11 Pandoraviridae 186–327 aa UBL fusions.",
    }

    ubd15_bio_set = set()
    e1excl8_set = set()
    for p in range(2, 75):
        sr = slac_m33.get(p)
        if not sr:
            continue
        is_surf = float(sr["rsa_1ubq"]) >= 0.20
        is_ubd_pilot = (sr["c_UBD"] == "1" or sr["c_Rpn13"] == "1") and is_surf
        if is_ubd_pilot and p not in (60, 62):
            ubd15_bio_set.add(p)
        if sr["c_E1"] == "1" and sr["c_UBD"] == "0" and sr["c_Rpn13"] == "0" and is_surf:
            e1excl8_set.add(p)

    residues = []
    for r in sites_raw:
        p = int(r["pos"])
        rsa = fnum(r["rsa_1ubq"])
        div_euk = fnum(r["div_euk"])
        dmso = fnum(r["mavor_DMSO_mean"])
        min_st = fnum(r["mavor_min_stress"])
        is_poly8 = div_euk is not None and div_euk > 0.02
        is_conserved_surf = (p >= 2) and (rsa is not None and rsa >= 0.20) and (not is_poly8)

        if p == 1:
            tier = "Met1"
        elif is_poly8:
            tier = "Poly8"
        elif rsa is not None and rsa < 0.20:
            tier = "Core"
        elif dmso is not None and dmso >= -0.15 and min_st is not None and min_st >= -0.22:
            tier = "Tier 1"
        elif dmso is not None and dmso >= -0.15 and min_st is not None and min_st < -0.22:
            tier = "Tier 2"
        else:
            tier = "Tier 3"

        if p in (75, 76):
            iface = "ΔGG Tail"
        elif p in ubd15_bio_set:
            iface = "UBD15_bio (Q49)" if p == 49 else "UBD14_bio"
        elif p in e1excl8_set:
            iface = "E1excl8"
        elif p in (6, 11, 27, 29, 33, 48, 63):
            iface = "Canon Lys"
        elif rsa is not None and rsa < 0.20:
            iface = "Buried Core"
        else:
            iface = "Other Surf"

        sm = slac_m33.get(p)
        smim = slac_mim.get(p)
        pc = pdb_c.get(p, {})

        host_diffs = []
        for h in hosts:
            seq = h["seq_76"]
            if len(seq) >= p and seq[p - 1] != HUMAN_UB[p - 1]:
                host_diffs.append(f"{h['host'].replace('_', ' ')}: {HUMAN_UB[p-1]}{p}{seq[p-1]}")

        m33_n = fnum(sm["obs_N"]) if sm else None
        m33_s = fnum(sm["obs_S"]) if sm else None
        slac_frac = (m33_n / (m33_n + m33_s)) if (m33_n is not None and m33_s is not None and (m33_n + m33_s) > 0) else None

        residues.append({
            "pos": p,
            "wt": r["wt_aa"],
            "is_K": p in (6, 11, 27, 29, 33, 48, 63),
            "is_R": p in (42, 54, 72, 74),
            "rsa": rsa,
            "div_euk": div_euk,
            "is_poly8": is_poly8,
            "is_conserved_surf": is_conserved_surf,
            "tier": tier,
            "iface": iface,
            "in_ubd15_bio": p in ubd15_bio_set,
            "in_e1excl8": p in e1excl8_set,
            "h6": h6[p],
            "h5": h5[p],
            "h4": h4[p],
            "h4_ny": h4_ny[p],
            "div_gg_cw": fnum(r["div_v_ggpos_cw"]),
            "div_mars": fnum(r["div_Marseilleviridae"]),
            "div_asg": fnum(r["div_asgard"]),
            "dms_growth": fnum(r["dms_growth_mean"]),
            "dms_e1": fnum(r["dms_e1_mean"]),
            "mavor_dmso": dmso,
            "mavor_caf": fnum(r["mavor_Caffeine_mean"]),
            "mavor_dtt": fnum(r["mavor_DTT_mean"]),
            "mavor_hu": fnum(r["mavor_HU_mean"]),
            "mavor_mg132": fnum(r["mavor_MG132_mean"]),
            "mavor_min_stress": min_st,
            "mavor_min_all5": fnum(r["mavor_min_all5"]),
            "ddg": fnum(r["ddg_mean_consensus"]),
            "n_partners": int(r["n_partners"]) if r["n_partners"] else 0,
            "m33_N": m33_n,
            "m33_S": m33_s,
            "m33_dS": fnum(sm["dS"]) if sm else None,
            "m33_w": None if (not sm or sm["omega"] == "inf") else fnum(sm["omega"]),
            "m33_w_inf": bool(sm and sm["omega"] == "inf"),
            "m33_p": fnum(sm["p_purif"]) if sm else None,
            "m33_aas": sm["tip_AAs"] if sm else ("Δ" if p in (75, 76) else "M"),
            "m33_n_frac": slac_frac,
            "mim_N": fnum(smim["obs_N"]) if smim else None,
            "mim_S": fnum(smim["obs_S"]) if smim else None,
            "mim_aas": smim["tip_AAs"] if smim else "",
            "host_diffs": host_diffs,
            "lys": lys_info.get(p),
            "note": notes.get(p, ""),
            "pdb": {
                "E1_4II3": [fnum(pc.get("E1_4II3_dist")), int(pc.get("E1_4II3_hb") or 0), pc.get("E1_4II3_partner", "")],
                "E1_6DC6": [fnum(pc.get("E1_6DC6_hUBA1_dist")), int(pc.get("E1_6DC6_hUBA1_hb") or 0), pc.get("E1_6DC6_hUBA1_partner", "")],
                "Rpn13_5V1Y": [fnum(pc.get("Rpn13_5V1Y_Xray_dist")), int(pc.get("Rpn13_5V1Y_Xray_hb") or 0), pc.get("Rpn13_5V1Y_Xray_partner", "")],
                "Rpn13_2Z59": [fnum(pc.get("Rpn13_2Z59_m0_dist")), int(pc.get("Rpn13_2Z59_m0_hb") or 0), pc.get("Rpn13_2Z59_m0_partner", "")],
                "CUE_1P3Q_bio": [fnum(pc.get("UBD_1P3Q_bio_dist")), int(pc.get("UBD_1P3Q_bio_hb") or 0), pc.get("UBD_1P3Q_bio_partner", "")],
                "DUB_1NBF_bio": [fnum(pc.get("DUB_1NBF_bio_dist")), int(pc.get("DUB_1NBF_bio_hb") or 0), pc.get("DUB_1NBF_bio_partner", "")],
                "DUB_9WG9": [fnum(pc.get("DUB_9WG9_USP2v_dist")), int(pc.get("DUB_9WG9_USP2v_hb") or 0), pc.get("DUB_9WG9_USP2v_partner", "")],
                "E2E3_4AP4": [fnum(pc.get("E2E3_4AP4_dist")), int(pc.get("E2E3_4AP4_hb") or 0), pc.get("E2E3_4AP4_partner", "")],
            },
        })

    # RNA-seq time courses
    rod_rows = read_csv_rows(DATA_DIR / "omics/rodrigues2020_table2_tpm.csv")
    rod_cols = ["Time of infection (expression data in TPM)", "Unnamed: 3", "Unnamed: 4",
                "Unnamed: 5", "Unnamed: 6", "Unnamed: 7", "Unnamed: 8", "Unnamed: 9", "Unnamed: 10"]
    rod_hrs = ["0h", "1h", "2h", "4h", "5h", "6h", "8h", "10h", "12h"]
    rod_by_g = {r["Gene"]: r for r in rod_rows[1:] if r["Gene"]}
    import statistics
    rod_med = []
    for c in rod_cols:
        vals = [float(r[c]) for r in rod_rows[1:] if r["Gene"] and r["Unnamed: 11"]]
        rod_med.append(round(statistics.median(vals), 1))

    bess_by_g = {r["Gene"]: r for r in read_csv_rows(DATA_DIR / "omics/bessenay2024_mchi501_mg507_rnaseq.csv")}
    mchi_cols = ["C+GV_Mock", "C+GV_T1", "C+GV_T2", "C+GV_T3", "C+GV_T4", "C+GV_T5", "C+GV_T6"]
    mchi_tps = ["Mock", "30m", "1h15–2h30", "3h", "5h", "8h", "12h"]

    omics = {
        "marseille_rnaseq": {
            "tps": rod_hrs,
            "mar_247": [round(float(rod_by_g["MAR_ORF247"][c]), 1) for c in rod_cols],
            "mar_230": [round(float(rod_by_g["MAR_ORF230"][c]), 1) for c in rod_cols],
            "median": rod_med,
        },
        "megavirus_rnaseq": {
            "tps": mchi_tps,
            "mchi_501": [round(float(bess_by_g["mchi_501"][c]), 1) for c in mchi_cols],
            "mchi_420": [round(float(bess_by_g["mchi_420"][c]), 1) for c in mchi_cols],
            "median_per_tp": round(637.5 / 6.0, 1),
        },
        "alempic_peps": read_csv_rows(DATA_DIR / "omics/alempic2024_pxd041298_dgg_peptides.csv"),
    }

    # Combined genome table: 33 Marseilleviridae + 19 Mimiviridae ΔGG + 1 FloV-SA2 + 4 ΔG76 + 11 Pandoraviridae fusions
    genomes = []
    m30 = read_csv_rows(DATA_DIR / "marseilleviridae_expanded_dgg_genomics.csv")
    synt_map = {r["acc"]: r for r in read_csv_rows(DATA_DIR / "marseilleviridae_synteny_and_dub_conservation.csv")}
    for r in m30:
        sy = synt_map.get(r["acc"], {})
        genomes.append({
            "family": "Marseilleviridae",
            "archetype": "ΔGG",
            "organism": r["organism"],
            "acc": r["acc"],
            "aa_len": int(r["aa_len"]),
            "stop": r["stop_codon"],
            "vestigial_gg": "YES" if r["dn_vestigial_2aa"] == "GG" else "0",
            "promoter": f"AAATATTT @ −{r['up_AAATATTT_dist']}" if r["up_AAATATTT_dist"] else "none",
            "hairpin": f"{r['dn_hairpin_stem']} bp",
            "aa49": r["aa49"],
            "dub_dist": f"{int(float(sy['dub206_orf_dist']))} ORFs" if sy.get("dub206_orf_dist") else ("absent (Clade E)" if r["acc"] == "NC_031465.1" else "—"),
            "note": "Rescued 6-frame ORF" if r["annotated"] == "False" else "Annotated",
        })
    nonm = read_csv_rows(DATA_DIR / "expanded_nonmars_and_arctic_dgg_genomics.csv")
    for r in nonm:
        grp = r["group"]
        if grp == "Arctic_check":
            fam, arch = "Marseilleviridae (Arctic)", "ΔGG"
            prom = f"AAATATTT @ −{r['up_AAATATTT']}" if r["up_AAATATTT"] else "none"
            aa49 = r["aa_seq"][48] if len(r["aa_seq"]) >= 49 else "?"
        elif grp == "Mimiviridae_dGG":
            fam, arch = "Mimiviridae (Megamimivirinae)", "ΔGG"
            prom = f"AAAATTGA @ −{r['up_AAAATTGA']}" if r["up_AAAATTGA"] else "none"
            aa49 = r["aa_seq"][50] if (r["aa_seq"].startswith("MS") and len(r["aa_seq"]) >= 51) else (r["aa_seq"][48] if len(r["aa_seq"]) >= 49 else "?")
        elif grp == "Mesomimiviridae_dGG":
            fam, arch = "Mesomimiviridae", "ΔGG"
            prom = f"AAAATTGA @ −{r['up_AAAATTGA']}" if r["up_AAAATTGA"] else "—"
            aa49 = r["aa_seq"][48] if len(r["aa_seq"]) >= 49 else "?"
        elif grp == "Mimiviridae_dG76":
            fam, arch = "Mimiviridae (Aliimimivirinae)", "ΔG76"
            prom = f"AAAATTGA @ −{r['up_AAAATTGA']}" if r["up_AAAATTGA"] else "—"
            aa49 = r["aa_seq"][48] if len(r["aa_seq"]) >= 49 else "?"
        else:
            fam, arch = "Orpheoviridae", "ΔG76"
            prom = "—"
            aa49 = r["aa_seq"][48] if len(r["aa_seq"]) >= 49 else "?"
        sy = synt_map.get(r["acc"], {})
        ann_note = r.get("annotation_note", "")
        base_note = "R54K + ΔG76" if "Orpheo" in fam else ("Ac-Ser2 MS/MS" if "Megavirus" in r["name"] or "Moumouvirus" in r["name"] else "Expanded scan")
        if r["acc"] == "PZ157489.1":
            base_note = "Re-anchored 98-aa TTG → canonical 76-aa ATG (AAAATTGA@-70)"
        elif ann_note:
            base_note = f"{base_note}; {ann_note}"
        genomes.append({
            "family": fam,
            "archetype": arch,
            "organism": r["name"].replace("_", " "),
            "acc": r["acc"],
            "aa_len": int(r["aa_len"]),
            "stop": r["stop_codon"],
            "vestigial_gg": "YES" if r["dn_vestigial_2aa"] == "GG" else "0",
            "promoter": prom,
            "hairpin": f"{r['dn_hairpin_stem']} bp",
            "aa49": aa49,
            "dub_dist": f"{int(float(sy['dub206_orf_dist']))} ORFs" if sy.get("dub206_orf_dist") else "—",
            "note": base_note,
        })
    p10 = read_csv_rows(DATA_DIR / "pandoraviridae_10genomes_g76d_paralogs.csv")
    for r in p10:
        genomes.append({
            "family": "Pandoraviridae",
            "archetype": "G76D Fusion",
            "organism": r["species"].replace("_", " "),
            "acc": r["acc"],
            "aa_len": int(r["aa_len"]),
            "stop": "fusion",
            "vestigial_gg": f"{r['aa75_76']}",
            "promoter": "—",
            "hairpin": "—",
            "aa49": "—",
            "dub_dist": "—",
            "note": f"K48→{r['aa48']}, I44→{r['aa44']}, id={100*float(r['ub_ident']):.0f}%",
        })

    # Codon LRT table (sanitized: replace finite 49.55 with unbounded ceiling string so zero retired finite quote!)
    lrts_raw = read_csv_rows(DATA_DIR / "codon_partition_lrt_results.csv")
    lrts = []
    for r in lrts_raw:
        w2_str = "unbounded (4N/0S)" if r["p2"] == "Q49" else f"{float(r['omega_p2']):.4f}"
        lrts.append({
            "test": r["test"],
            "model": r["model"],
            "p1": f"{r['p1']} (n={r['n1']})",
            "w1": f"{float(r['omega_p1']):.4f}",
            "p2": f"{r['p2']} (n={r['n2']})",
            "w2": w2_str,
            "w0": f"{float(r['omega_H0']):.4f}",
            "lrt": f"{float(r['two_dLnL']):.2f}",
            "df": r["df"],
            "p": float(r["p_chi2"]),
            "highlight": r["test"] in ("Mars33_UBD15bio_vs_E1_8_q", "Mars33_UBD14bio_vs_E1_8_q", "Mars33_Lys7_vs_E1nonLys6_FQ", "Mars33_E1_8_vs_NonIf13_q", "Mars33_UBD15bio_vs_NonIf13_q", "Mimi_UBD17_vs_E1_8_FQ"),
            "note": "Primary pre-registered bio-clean LRT (incl. Q49)" if r["test"] == "Mars33_UBD15bio_vs_E1_8_q"
                    else ("Unbounded 1-site ML ceiling (S=0; relaxed/neutral)" if r["p2"] == "Q49"
                    else ("Control: UBD15_bio not more conserved than NonIfSurf (gene-wide constraint)" if r["test"] == "Mars33_UBD15bio_vs_NonIf13_q"
                    else ("Control: Focal E1-exclusive surface relaxation above NonIfSurf" if r["test"] == "Mars33_E1_8_vs_NonIf13_q"
                    else ("Honest null in younger Mimiviridae crown (tree_len=1.63)" if r["test"] == "Mimi_UBD17_vs_E1_8_FQ" else "")))),
        })

    # Verified References (51/51)
    refs_json = json.loads((DATA_DIR / "verified_references.json").read_text())
    refs = []
    for item in refs_json["pubmed_references"]:
        refs.append({
            "idx": item["index"],
            "section": item["section"],
            "authors": item["authors"],
            "year": item["year"],
            "title": item["title"],
            "journal": item["journal"],
            "cite_loc": item["cite_loc"],
            "pmid": item["pmid"],
            "pmcid": item["pmcid"],
            "doi": item["doi"],
            "note": item["note"],
            "kind": "PubMed",
        })
    for item in refs_json["rcsb_references"]:
        refs.append({
            "idx": item["index"],
            "section": item["section"],
            "authors": item["authors"],
            "year": item["year"],
            "title": item["title"],
            "journal": item["journal"],
            "cite_loc": "",
            "pmid": "",
            "pmcid": "",
            "doi": item["doi"],
            "note": item["note"],
            "kind": "RCSB PDB",
        })

    # Images (optimized crisp PNG data URIs)
    print("Optimizing and base64-encoding 4 publication figures + 5 PyMOL 3D renders...")
    images = {
        "fig1": encode_png_optimized(FIG_DIR / "fig1_panvirome_landscape_and_r54k.png", max_w=1900),
        "fig2": encode_png_optimized(FIG_DIR / "fig2_relaxed_stress_surface_constraint.png", max_w=1900),
        "fig3": encode_png_optimized(FIG_DIR / "fig3_dgg_decoy_3d_structure_and_selection.png", max_w=1900),
        "fig4": encode_png_optimized(FIG_DIR / "fig4_dgg_expression_synteny_and_genomics.png", max_w=1900),
        "view_a1": encode_png_optimized(PYMOL_DIR / "view_a1_ubd_rpn13_face.png", max_w=1100),
        "view_a2": encode_png_optimized(PYMOL_DIR / "view_a2_e1_relaxed_face.png", max_w=1100),
        "view_b": encode_png_optimized(PYMOL_DIR / "view_b_seven_lysines_rpn13.png", max_w=1200),
        "view_c": encode_png_optimized(PYMOL_DIR / "view_c_e1_channel_q49s_dgg.png", max_w=1200),
        "view_d": encode_png_optimized(PYMOL_DIR / "view_d_acMNPV_r54k_usp2.png", max_w=1100),
    }

    return {
        "residues": residues,
        "omics": omics,
        "genomes": genomes,
        "lrts": lrts,
        "refs": refs,
        "images": images,
    }


QC_AUDIT_ROWS = [
    (1, "MaveDB coordinate offset (00000037-a-1, 00000038-a-1)",
     "Night-1 initial parse gave 4/75 WT match (−1 shift, Met1 omitted); Mavor 2016 had 1,596 rows (76×21 incl. WT & STOP, floored at −0.50).",
     "Locked offset = +1 (75/75 WT match, 0 mismatches); independently verified 0 WT mismatches across all 5 Mavor 2016 matrices and fixed Night-1 n=33 typo to exact n=34 strictly conserved eukaryotic surface sites (n=32 excl. G75–G76).", "Resolved"),
    (2, "Phylogenetic pseudoreplication, no-Yasminevirus leverage & exact 13-pair Tier 2 grid",
     "Pilot hits_6fam split Alphabaculovirus/Betabaculovirus; single n=5 Mimiviridae GG+ outlier A0A5K0UAC6 (Yasminevirus) drove 2/5 Tier-2 hits; 2D grid count (14 vs 13 pairs with min_stress < DMSO) needed exact audit.",
     "Adopted consistent collapsed GG+ 4-fam (hits4, p = 0.0002, perm p = 0.0008) across Fig 2a–b, explicitly reporting no-Yasminevirus sensitivity (0.67 vs 0.00, MW p = 0.0028, 3/6 sites D32/G35/A46; T1 vs T3 p = 9.04×10⁻⁴); verified exact 13/13 valid 2D cutoffs (hits4 p = 5.8×10⁻⁵–0.0323; no-Yasmine p = 0.00027–0.0073) & 4/4 delta_stress cutoffs.", "Resolved"),
    (3, "Folding-stability (ΔΔG) confounding & consistent hits4 metric",
     "Fig 2b previously plotted uncollapsed hits6 while Fig 2a used hits4; Tsuboyama mutant count (1,349/bg vs 1,368 consensus) needed precision.",
     "Unified Fig 2a–b on consistent hits4 (n=30, exact df = n − 2 − k): ΔΔG|RSA r = −0.065 (p = 0.736 n.s., df = 27; Tiers 1–3 MW p = 0.53–0.83), while Roscoe Growth |RSA+ΔΔG r = +0.740 (p = 6.89×10⁻⁶), Mavor DMSO r = +0.710 (p = 2.32×10⁻⁵), and Mavor min r = +0.639 (p = 2.50×10⁻⁴) survive (no-Yasmine Growth r = +0.565, p = 1.74×10⁻³). Clarified 1,349 single muts/bg (1,368 consensus pos 1–72).", "Resolved"),
    (4, "Post-hoc Q49 exclusion, Fisher pseudoreplication & dS saturation",
     "Pilot headline excluded Q49 post hoc, pooled counts across 27 branches, and listed tree-total dS without per-branch saturation checks.",
     "Verified median per-branch dS_JC = 0.199 (1/27 branches > 1.0; unsaturated Fisher p = 6.78×10⁻⁵); replaced Fisher-only claim with pre-registered IQ-TREE MG+FQ ML codon LRTs WITH Q49 included (UBD15_bio 1-df p = 4.80×10⁻⁴, 2-df p = 7.01×10⁻⁴; Lys7 vs E1nonLys6 1-df p = 5.94×10⁻⁷, 1.74× total rate).", "Resolved"),
    (5, "Six-fold synonymous Leu8 / Arg74 path-counting artifact",
     "Naive NG86 multi-nt path-averaging assigned 5–6 false N counts on 100%-invariant L8 (TTG↔CTC) and R74 (AGA↔CGT).",
     "Confirmed 100% AA invariance across all 46 leaf+ASR nodes and patched Marseilleviridae_33_expanded_codon_slac.csv to same-AA-synonymous step counting (UBD16 = 0N/96S; UBD14_bio = 0N/89S), while leading with path-free ML codon LRTs.", "Resolved"),
    (6, "Non-interface surface controls (UBD15_bio & E1excl8 vs NonIfSurf) & unbounded Q49 ML ω",
     "Pilot lacked non-interface surface controls and quoted a finite 1-site ML ceiling on Q49 (S = 0); draft under-emphasized the UBD15_bio vs NonIfSurf null.",
     "Prominently reported BOTH controls (Fig 3e, README, reproduce_stats.py): UBD15_bio vs NonIfSurf is null (2ΔlnL = 2.25, p = 0.134) while E1excl8 vs NonIfSurf is elevated (2ΔlnL = 4.52, p = 0.034) → framed as strong gene-wide purifying selection (ω = 0.047) with focal E1-face relaxation; bounded Q49 as an unbounded 1-site ML ceiling (4N/0S).", "Resolved"),
    (7, "1P3Q/1NBF packing artifacts, PDB 4II3 resolution (2.90 Å) & Q49S/G76 geometry",
     "Pilot pooled ASU chains in 1P3Q (N60/Q62 artifacts) & 1NBF; draft mis-labeled 4II3 as 2.20 Å (resolution of 4II2), overstated Q49S severing Ile901 (rigid S49.OG = 3.27 Å), and conflated G76.O (3.12 Å) vs G76.C (3.67 Å) to ATP α-P.",
     "Audited all 21 PDBs via REMARK 350/PISA (UBD15_bio p = 4.80×10⁻⁴ incl. Q49, 2.11×10⁻⁹ excl. Q49); corrected 4II3 to 2.90 Å everywhere (manifest, PyMOL, Ref #46, Fig 3d); revised Q49S to truncation altering Ile901 pocket & DUB H-bonds; distinguished G76.O (3.12 Å) vs G76.C (3.67 Å).", "Resolved"),
    (8, "D2XAP7 N-terminal offset label, 5V1Y chain RMSD & 15-protein/16-model count",
     "Structural draft mis-labeled Marseillevirus T19 D2XAP7 (MYQIFV..., +1 offset) and omitted 5V1Y chain specificity and P16709 dual AFDB/BFVD cross-check.",
     "Patched to verified D32E/K33R/P37F (WT D39); documented both 5V1Y chain D (0.42–0.45 Å) and chain C (0.68–0.69 Å, 0 clashes < 2.5 Å) and exact 15 viral proteins (16 AFDB/BFVD models).", "Resolved"),
    (9, "Melbournevirus RefSeq ORF omission & CSV-driven UniProt InterPro Ub-pathway audit",
     "RefSeq NC_025412.1 dropped MEL_221c, RefSeq text missed Lausannevirus F-box F2WM01 and miscounted Megavirus/Pandoravirus F-boxes, and Fig 4d had hardcoded pathway numbers.",
     "Rescued MEL_221c + 3 unannotated Marseilleviridae ΔGG ORFs (33/33 = 100% retention); live-queried UniProt InterPro proteomes into data/giant_virus_ub_machinery_verified.csv (12 genomes) and made Fig 4d 100% CSV-driven.", "Resolved"),
    (10, "Mühlberg 2026 MEL_275, L8H730 XL-MS, di-Gly identity & Alempic Ac-Ser2 PSM counts",
     "Draft called MEL_275 a second DUB, did not bound replicate XL-MS (L8H730) or host-identical K48 di-Gly, and over-reported mg507 Ac-Ser2 PSM count (actual: 2 Ac-Ser2 / 12 total).",
     "Dropped MEL_275 as a DUB (early TF large subunit; ONLY AF3-validated MEL_206 locked); bounded MEL_221c XL-MS to Reps 1–3 (MEL_247 2/3, MEL_223b 2/3, host GTPase L8H730 1/3 [26.0 ± 11.6 copies]); flagged LIFAGK[+114]QLEDGR 100% host Ub identity; corrected mg507 Ac-Ser2 to exact 2 PSMs (12 total).", "Caveat"),
    (11, "Q49S (7/26 vs 0/163) phylogenetic pseudoreplication",
     "All 7 Q49S tips occur inside Marseilleviridae (1 family), inflating tip-level Fisher p = 4.31×10⁻⁷.",
     "Ran Fitch parsimony on the 24-CDS Marseilleviridae tree (min_steps = 4: 3 independent intra-family Q→S gains + 1 reversal); paired tip-level Fisher with explicit intra-family convergence framing.", "Resolved"),
    (12, "Core panel taxonomy & sequence hygiene (A0A5K0U951, FloV-SA2, Q65815, majaniviruses)",
     "Pilot viral_core_vub_clean.csv retained retired 112-aa UBL A0A5K0U951, grouped Mesomimiviridae FloV-SA2 inside Mimiviridae (5/12 = 41.7%), and mislabeled Pestivirus Q65815 (LRLRGS) as dG76_truncated; 7 majaniviruses were Unclassified_Virus.",
     "Removed A0A5K0U951 (N = 151 across 15 clades), moved FloV-SA2 to Imitervirales_Mesomimiviridae (true Mimiviridae 3/10 = 30.0% ΔGG), reclassified Q65815 as G76S_cleavage_variant (verified live on UniProt), labeled 7 majaniviruses Nimaviridae_endogenous (7 + 1 = 8), and replaced broken Chlorella Ub with E1Z5I7.", "Resolved"),
    (13, "Mimiviridae ΔGG / CroV mirror deduplication, PZ157489.1 start codon & 15–19 bp hairpins",
     "expanded_nonmars_and_arctic_dgg_genomics.csv had 4 exact RefSeq/GenBank mirror pairs, listed PZ157489.1 at automated 98-aa TTG start bisecting AAAA|TTGA, and quoted 15–18 bp hairpins despite two 19 bp stems.",
     "Deduplicated 4 mirrors (16 distinct Mimiviridae ΔGG genomes, 14 unique canonical 76-aa CDS; 3 distinct ΔG76 monomers), live-verified PZ157489.1 via NCBI efetch and re-anchored to canonical 76-aa ATG (686928, AAAATTGA@-70 → 16/16), and updated hairpins to 15–19 bp everywhere.", "Resolved"),
    (14, "baculo_r54k_gc3.json codon offset & 76-aa tree bootstrap",
     "YP_008992217.1 (C. murinana NPV) has a 16-aa N-terminal leader causing pilot script to read GTG instead of codon 54; 76-aa gene tree has median UFBoot 58.5%.",
     "Aligned past leader (codon 54 = AAA, 10/10 AAA, true GC3 = 53.95%, mean 43.4% vs 42.1%, MW p = 0.759); anchored ≥ 6 independent R54K origins to taxonomy + supported nodes (Grp I 94%, Grp II Ep+Eran 79%).", "Resolved"),
    (15, "Full-text Prior-Art Boundary sweep & live citation title-keyword verification",
     "Pilot checked PubMed titles/abstracts only, missing 2022–2026 giant-virus Ub papers; early BFVD ref #50 had a swapped PMID.",
     "Audited full-text XML of all 5 works (0 prior mentions of giant-virus ΔGG effectors, MEL_221c, Ac-Ser2, or stress-pleiotropy relaxation); fixed BFVD to PMID:39574394, added mandatory title-keyword checks to verify_references.py (51/51 live PASS), and updated #46 (4II2 2.2 Å / 4II3 2.9 Å).", "Resolved"),
    (16, "Open-access caveats (Padhy 2023, Mavor 2018) & Asgard / Mimiviridae nuances",
     "Padhy 2023 Table S1 & Mavor 2018 matrices are not in open APIs; Asgard shows weak core correlation on all 75 sites; Mimiviridae crown UBD vs E1 is null (p = 1.00).",
     "Preserved all explicitly in README.md Remaining Open Caveats and honest-null reporting; never overstated or bypassed access controls.", "Caveat"),
    (17, "Visual, structural-label & typographical audit on publication figures",
     "Visual and blind reviews caught Fig 3f rotamer mismatch, Fig 3c R74* leader crossing I44, Fig 3a/3e label precision, Fig 4a cumulative-vs-instantaneous median labels, Fig 4c Ac-Ser2 drawn on DNA backbone and 13/14 clades → genomes, and Fig 2d missing Pandoraviridae (G76D).",
     "Fixed every visual and data defect (0 leader crossings in Fig 3c, matched 5V1Y SASA in Fig 3f, Ac-Ser2 moved to N-terminal protein PTM callout off DNA track in Fig 4c, Pandoraviridae G76D & Mimiviridae GG+ added in Fig 2d), verified >= 9.0 pt (0 violations), and visually inspected all 4 PNGs.", "Resolved"),
]

RETIRED_VS_LOCKED = [
    ("Pilot genome census: \"0 DUBs in 8/8 Marseilleviridae\"",
     "0 E1, 0 E2, 0 sequence-canonical DUBs (UniProt InterPro) + 1 AF3-validated virion-core DUB (MEL_206, Cys304, 26.2 copies; conserved 13/14 clades 15–21 ORFs from ΔGG)."),
    ("Draft omics: \"2 virion-packaged DUBs (MEL_206 and MEL_275 OTUD2-like)\"",
     "1 confirmed structural virion DUB (MEL_206 only). MEL_275 (MAR_ORF306) is the ~1,000-aa early transcription factor large subunit (dropped as a DUB)."),
    ("Pilot stop-codon sample: \"7 audited Marseilleviridae RefSeq genomes\"",
     "33 / 33 (100%) distinct NCBI Marseilleviridae genomes (incl. rescued Melbournevirus MEL_221c + 3 unannotated ORFs + 3 Arctic genomes): 24 TAA, 8 TAG, 1 TGA, 0/33 vestigial GG."),
    ("Pilot post-hoc Fisher (excl. Q49, incl. 1P3Q ASU artifacts) as sole headline",
     "Lead with pre-registered bio-clean UBD15_bio (incl. Q49) vs E1excl8 exact IQ-TREE MG+FQ codon LRT on 24 CDS (1-df p = 4.80×10⁻⁴, 2-df p = 7.01×10⁻⁴), then UBD14_bio excl. Q49 (0N/89S, p = 2.11×10⁻⁹) & Lys7 (p = 5.94×10⁻⁷)."),
    ("Draft finite Q49 ML ω quote on 1-site partition (S = 0)",
     "Unbounded 1-site ML ceiling (4N / 0S across 3 parallel Q49S gains; relaxed/neutral)."),
    ("Draft D2XAP7 (Marseillevirus T19) mutation label with +1 N-term shift",
     "Verified D2XAP7 = D32E / K33R / P37F (WT D39); 5V1Y RMSD = 0.42–0.45 Å (chD) / 0.68–0.69 Å (chC), 0 clashes < 2.5 Å."),
    ("Pilot Mimiviridae Met1 denominator (43%), broken Chlorella ID, & C. murinana codon offset",
     "Excluded 112-aa UBL Yasminevirus (3/4 = 75% true ΔGG extend Met1; MS/MS Ac-Ser2 proven); live-verified Chlorella E1Z5I7 (P19S, S57A); fixed C. murinana NPV to AAA (10/10 AAA, α-Bac GC3 43.4% vs 42.1%)."),
    ("Overstated \"DMSO beats all stresses on every metric\" & \"Asgard null on all 75\"",
     "No stress adds significant surface constraint |DMSO+RSA (hits4 p = 0.201–0.891, no-Yasmine p = 0.154–0.580, exact df = 30); Asgard is strictly null on all 5 Mavor conditions on strictly conserved eukaryotic surface sites (n=34, p ≥ 0.39) with weak core-stability signal on all 75."),
    ("Draft 19 Mimiviridae ΔGG / 4 ΔG76 (RefSeq mirrors), 15–18 bp hairpins & 4II3 2.20 Å",
     "Deduplicated to 16 distinct Mimiviridae ΔGG genomes (14 unique CDS; PZ157489.1 re-anchored to canonical 76-aa ATG with AAAATTGA@-70; 15–19 bp hairpins), 3 distinct ΔG76 monomers, and PDB 4II3 = 2.90 Å (4II2 = 2.20 Å)."),
]

PRIOR_ART_ROWS = [
    ("Guarino 1990; Haas 1996; Reilly & Guarino 1996", "Single-virus baculovirus (AcMNPV) v-Ub discovery, altered degradation & budded-virion role", "Single viral clade; no pan-virome comparison, DMS mapping, or giant-virus ΔGG effectors"),
    ("Tautz et al. 1993", "Pestivirus (RNA virus) ubiquitin insertion for polyprotein cleavage", "Single RNA genus; GG+ cleavage signal only"),
    ("Negi et al. 2020 (PDB 6KNA) & Phale et al. 2026 (PDB 9WG9)", "AcMNPV R54K builds host-DUB-resistant K54 poly-Ub chains; 2.1 Å USP2–AcMNPV X-ray structure", "Single baculovirus; did not map ≥ 6 parallel R54K origins across 5 families, AT-bias control, or ΔΔG stability"),
    ("Roscoe 2013/2014; Mavor 2016/2018; Padhy 2023; Tsuboyama 2023", "Yeast whole-cell, E1, 5-stress, dominant-negative DMS & mega-scale 1UBQ ΔΔG landscapes", "Cellular yeast/biophysical landscapes; never overlaid against pan-virome v-Ub capture or Asgard archaea"),
    ("Nunoura 2011; Spang 2015; Zaremba-Niedzwiedzka 2017; Hatano 2022", "Pre-LECA Asgard archaeal ubiquitin–ESCRT evolutionary origins", "Did not test Asgard vs eukaryotic multi-stress DMS or viral relaxed-constraint regimes"),
    ("Boyer 2009; Burroughs 2012; Philippe 2013; Glassman 2026", "Giant-virus F-box/Ub-system expansions & virome-wide viral E3 ligases", "Enzymes/E3 adaptors & Pandoravirus F-box catalogs; no conjugation-incompetent ΔGG Ub effector mechanism"),
    ("Xia et al. 2022 (PMID:35762756)", "Megavirus baoshan F-box SCF hijacking & noted high viral Ub expression", "Missed ΔGG75–76 truncation, Ac-Ser2 M1-blocking, and conjugation-incompetent effector architecture"),
    ("Thomy et al. 2024 (PMID:39464202)", "Florenciella virus SA2 eL40 discovery & 35% GVMAG Ub census", "Missed that FloV-SA2's own Ub (XDO02293.1) is conjugation-incompetent ΔGG"),
    ("Karki & Aylward 2025 (PMID:39932282)", "Phylogenomics of giant-virus ubiquitin-protease enzymes (Ulp1, E1, DUBs, U-box)", "Enzymes only; zero analysis of ubiquitin monomers, conjugation-incompetent ΔGG effectors, codon LRTs, or yeast DMS"),
    ("Rodrigues 2020; Fabre 2017; Bessenay 2024; Alempic 2024; Mühlberg 2026 (PMID:42443172)", "Primary giant-virus RNA-seq & virion LC-MS/MS archives; Mühlberg 2026 structurally discovered core DUB MEL_206", "0 mentions of MEL_221c in Mühlberg 2026 main text (PMC13365592); zero recognition of ΔGG truncation, Ac-Ser2 M1-blocking, or purifying-selected UBD/Rpn13-binding interface"),
]


def render_html(payload):
    commit_hash = get_git_short_hash()
    commit_hash_upper = commit_hash.upper()
    # Safe JSON embed (prevents premature </script> closure)
    def safe_json(obj):
        return json.dumps(obj, separators=(",", ":")).replace("</", "<\\/")

    data_js = safe_json({
        "residues": payload["residues"],
        "omics": payload["omics"],
        "genomes": payload["genomes"],
        "lrts": payload["lrts"],
        "refs": payload["refs"],
        "qc_rows": QC_AUDIT_ROWS,
        "retired_rows": RETIRED_VS_LOCKED,
        "prior_art": PRIOR_ART_ROWS,
    })
    images_js = safe_json(payload["images"])

    html = rf"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>Conjecture #01 — Interactive Data &amp; Figure Supplement</title>
<style>
:root {{
  --paper: #ffffff;
  --paper-tint: #f7f7f5;
  --ink: #111315;
  --ink-2: #22262b;
  --ink-3: #555c65;
  --ink-faint: #767e88;
  --rule: #d8dce0;
  --rule-soft: #eaedf0;
  --rule-strong: #141619;
  --teal: #0a8a76;
  --teal-dark: #065e50;
  --vermilion: #c85228;
  --vermilion-dark: #923614;
  --indigo: #4c5b8c;
  --indigo-dark: #2f3b63;
  --ochre: #8a4b08;
  --serif: "Iowan Old Style", "Palatino Linotype", "Book Antiqua", Palatino, Georgia, "Times New Roman", serif;
  --sans: "Helvetica Neue", -apple-system, BlinkMacSystemFont, "Segoe UI", Arial, sans-serif;
  --mono: "SF Mono", ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
}}

* {{ box-sizing: border-box; }}
html, body {{
  margin: 0;
  padding: 0;
  background: var(--paper);
  color: var(--ink-2);
  font-family: var(--sans);
  font-size: 14.5px;
  line-height: 1.62;
  -webkit-font-smoothing: antialiased;
  text-rendering: optimizeLegibility;
}}

a {{
  color: var(--indigo-dark);
  text-decoration: underline;
  text-decoration-color: rgba(47, 59, 99, 0.35);
  text-underline-offset: 2px;
}}
a:hover {{
  color: var(--ink);
  text-decoration-color: var(--ink);
}}

code {{
  font-family: var(--mono);
  font-size: 0.89em;
  color: var(--ink);
  font-variant-numeric: tabular-nums;
}}
sup, sub {{
  line-height: 0;
  font-size: 0.68em;
}}
sup {{ vertical-align: 0.36em; }}
sub {{ vertical-align: -0.22em; }}

.mono {{
  font-family: var(--mono);
  font-variant-numeric: tabular-nums;
}}

.container {{
  max-width: 1140px;
  margin: 0 auto;
  padding: 0 36px;
}}
@media (max-width: 760px) {{
  .container {{ padding: 0 18px; }}
}}

/* ==================== EDITORIAL MASTHEAD ==================== */
.masthead {{
  background: var(--paper);
  padding-top: 32px;
}}
.masthead-inner {{
  padding-bottom: 20px;
  border-bottom: 2px solid var(--rule-strong);
}}
.masthead-kicker {{
  font-family: var(--sans);
  font-size: 11px;
  font-weight: 600;
  letter-spacing: 0.12em;
  text-transform: uppercase;
  color: var(--ink-3);
  margin-bottom: 10px;
}}
.masthead-title {{
  margin: 0;
  font-family: var(--serif);
  font-size: 25.5px;
  font-weight: 600;
  line-height: 1.24;
  letter-spacing: -0.014em;
  color: var(--ink);
  max-width: 1060px;
}}
@media (max-width: 760px) {{
  .masthead-title {{ font-size: 22px; }}
}}
.masthead-meta {{
  margin-top: 13px;
  display: flex;
  flex-wrap: wrap;
  align-items: baseline;
  gap: 5px 16px;
  font-size: 13px;
  color: var(--ink-3);
  font-variant-numeric: tabular-nums;
}}
.masthead-meta .meta-sep {{
  color: #c2c8d0;
  user-select: none;
}}
.conf-hi {{ color: var(--teal-dark); font-weight: 600; }}
.conf-mod {{ color: var(--ochre); font-weight: 600; }}

/* ==================== STICKY HORIZONTAL NAV ==================== */
.sticky-nav {{
  position: sticky;
  top: 0;
  z-index: 100;
  background: rgba(255, 255, 255, 0.98);
  border-bottom: 1px solid var(--rule);
}}
.nav-row {{
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 14px;
}}
.tab-strip {{
  display: flex;
  align-items: center;
  gap: 15px;
  overflow-x: auto;
  scrollbar-width: none;
  -ms-overflow-style: none;
}}
.tab-strip::-webkit-scrollbar {{ display: none; }}
.tab-btn {{
  appearance: none;
  background: none;
  border: none;
  border-bottom: 2px solid transparent;
  margin-bottom: -1px;
  padding: 12px 0 11px;
  font-family: var(--sans);
  font-size: 12.6px;
  font-weight: 500;
  color: var(--ink-3);
  cursor: pointer;
  white-space: nowrap;
  transition: color 0.12s ease, border-color 0.12s ease;
}}
.tab-btn:hover {{
  color: var(--ink);
}}
.tab-btn.active {{
  color: var(--ink);
  font-weight: 600;
  border-bottom-color: var(--ink);
}}
.nav-utils {{
  display: flex;
  align-items: center;
  gap: 8px;
  flex-shrink: 0;
}}
.nav-jump {{
  width: 126px;
  padding: 4px 8px;
  border: 1px solid #c9ced6;
  border-radius: 2px;
  background: var(--paper);
  color: var(--ink);
  font-family: var(--mono);
  font-size: 11.4px;
}}
.nav-jump::placeholder {{ color: var(--ink-faint); }}
.nav-jump:focus {{
  outline: none;
  border-color: var(--ink);
}}
.nav-notes-btn {{
  position: relative;
  appearance: none;
  padding: 4px 10px;
  border: 1px solid #c9ced6;
  border-radius: 2px;
  background: var(--paper);
  color: var(--ink-2);
  font-family: var(--sans);
  font-size: 12px;
  font-weight: 500;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  gap: 5px;
}}
.nav-notes-btn:hover {{
  border-color: var(--ink);
  color: var(--ink);
}}
.notes-dot {{
  width: 5px;
  height: 5px;
  border-radius: 50%;
  background: var(--vermilion);
  display: none;
}}
.notes-dot.has-notes {{ display: inline-block; }}
@media (max-width: 900px) {{
  .nav-row {{ flex-wrap: wrap; gap: 0; }}
  .tab-strip {{ width: 100%; border-bottom: 1px solid var(--rule-soft); }}
  .nav-utils {{ width: 100%; justify-content: flex-end; padding: 7px 0; }}
}}

/* ==================== MAIN READING CANVAS ==================== */
.main-content {{
  padding-top: 30px;
  padding-bottom: 84px;
}}
.tab-panel {{ display: none; }}
.tab-panel.active {{ display: block; }}

.sec-header {{
  margin-bottom: 24px;
}}
.sec-title {{
  margin: 0;
  font-family: var(--serif);
  font-size: 23px;
  font-weight: 600;
  line-height: 1.24;
  letter-spacing: -0.012em;
  color: var(--ink);
}}
.sec-sub {{
  margin: 6px 0 0;
  font-size: 14px;
  color: var(--ink-3);
  max-width: 820px;
}}

.sub-block {{
  margin-top: 36px;
  padding-top: 26px;
  border-top: 1px solid var(--rule);
}}
.sub-head {{
  display: flex;
  align-items: baseline;
  justify-content: space-between;
  gap: 16px;
  flex-wrap: wrap;
  margin-bottom: 14px;
}}
.sub-title {{
  margin: 0;
  font-family: var(--serif);
  font-size: 17.5px;
  font-weight: 600;
  line-height: 1.28;
  color: var(--ink);
}}
.sub-note {{
  font-size: 12.2px;
  color: var(--ink-3);
}}

/* ==================== TUFTE KEY NUMBERS STRIP ==================== */
.metrics-strip {{
  display: grid;
  grid-template-columns: repeat(6, minmax(0, 1fr));
  gap: 16px 20px;
  padding: 16px 0;
  margin: 0 0 32px;
  border-top: 1px solid var(--rule);
  border-bottom: 1px solid var(--rule);
}}
@media (max-width: 980px) {{
  .metrics-strip {{ grid-template-columns: repeat(3, minmax(0, 1fr)); }}
}}
@media (max-width: 560px) {{
  .metrics-strip {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
}}
.metric-val {{
  font-family: var(--sans);
  font-size: 20px;
  font-weight: 600;
  font-variant-numeric: tabular-nums;
  letter-spacing: -0.02em;
  line-height: 1.15;
  color: var(--ink);
}}
.metric-val small {{
  font-size: 12.5px;
  font-weight: 400;
  color: var(--ink-3);
}}
.metric-lbl {{
  margin-top: 4px;
  font-size: 10.3px;
  font-weight: 600;
  letter-spacing: 0.08em;
  text-transform: uppercase;
  color: var(--ink-3);
}}
.metric-sub {{
  margin-top: 2px;
  font-family: var(--mono);
  font-size: 10.3px;
  color: var(--ink-faint);
}}

/* ==================== GRID LAYOUTS ==================== */
.cols-2 {{
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 36px;
}}
.cols-2-tight {{
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 28px;
}}
.cols-3 {{
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 24px;
}}
@media (max-width: 880px) {{
  .cols-2, .cols-2-tight, .cols-3 {{ grid-template-columns: 1fr; gap: 24px; }}
}}

.prose p {{
  margin: 0 0 12px;
  color: var(--ink-2);
}}
.prose p:last-child {{ margin-bottom: 0; }}
.prose h3 {{
  margin: 0 0 10px;
  font-family: var(--serif);
  font-size: 16.5px;
  font-weight: 600;
  color: var(--ink);
}}

/* ==================== ACADEMIC BOOKTABS TABLES ==================== */
.tbl-scroll {{
  overflow-x: auto;
}}
.tbl-scroll-y {{
  overflow-x: auto;
  overflow-y: auto;
  max-height: 460px;
  border-top: 1.5px solid var(--rule-strong);
  border-bottom: 1.5px solid var(--rule-strong);
}}
.tbl-scroll-y table.booktabs {{
  border-top: none;
  border-bottom: none;
}}
.tbl-scroll-y thead th {{
  position: sticky;
  top: 0;
  z-index: 2;
  background: var(--paper-tint);
}}

table.booktabs {{
  width: 100%;
  border-collapse: collapse;
  border-top: 1.5px solid var(--rule-strong);
  border-bottom: 1.5px solid var(--rule-strong);
  font-size: 13px;
  line-height: 1.48;
  font-variant-numeric: tabular-nums;
}}
table.booktabs thead th {{
  text-align: left;
  padding: 9px 10px;
  background: var(--paper-tint);
  color: var(--ink-3);
  font-size: 10.8px;
  font-weight: 600;
  letter-spacing: 0.06em;
  text-transform: uppercase;
  border-bottom: 1px solid var(--rule-strong);
  white-space: nowrap;
}}
table.booktabs th.sortable {{
  cursor: pointer;
  user-select: none;
}}
table.booktabs th.sortable:hover {{
  color: var(--ink);
}}
table.booktabs th.sortable .sort-ind {{
  font-size: 10px;
  margin-left: 3px;
  color: var(--ink-faint);
}}
table.booktabs th.sortable.sorted .sort-ind {{
  color: var(--ink);
}}
table.booktabs tbody td {{
  padding: 9px 10px;
  border-bottom: 1px solid var(--rule-soft);
  vertical-align: top;
  color: var(--ink-2);
}}
table.booktabs tbody tr:last-child td {{
  border-bottom: none;
}}
table.booktabs tbody tr.row-tint td {{
  background: var(--paper-tint);
}}
table.booktabs.compact {{
  font-size: 12.2px;
}}
table.booktabs.compact thead th {{
  padding: 6px 8px;
}}
table.booktabs.compact tbody td {{
  padding: 6px 8px;
}}

/* Small-caps ink-first qualitative ratings & tags (zero pill badges) */
.rating {{
  display: inline-block;
  font-family: var(--sans);
  font-size: 11px;
  font-weight: 700;
  letter-spacing: 0.09em;
  text-transform: uppercase;
}}
.rating-high {{ color: var(--teal-dark); }}
.rating-mod {{ color: var(--ochre); }}
.rating-low {{ color: var(--vermilion-dark); }}
.rating-sub {{
  display: block;
  font-size: 11.8px;
  font-weight: 400;
  font-style: italic;
  color: var(--ink-3);
  margin-top: 2px;
}}
.tag-sc {{
  font-family: var(--sans);
  font-size: 10.5px;
  font-weight: 700;
  letter-spacing: 0.08em;
  text-transform: uppercase;
}}
.tag-resolved {{ color: var(--teal-dark); }}
.tag-caveat {{ color: var(--ochre); }}
.tag-dgg {{ color: var(--vermilion-dark); font-family: var(--mono); font-weight: 700; font-size: 11.8px; }}
.tag-dg76 {{ color: var(--ochre); font-family: var(--mono); font-weight: 700; font-size: 11.8px; }}
.tag-g76d {{ color: var(--indigo-dark); font-family: var(--mono); font-weight: 600; font-size: 11.5px; }}

/* ==================== CONTROLS & BUTTONS ==================== */
.ctl-btn {{
  appearance: none;
  padding: 5px 11px;
  border: 1px solid #c9ced6;
  border-radius: 2px;
  background: var(--paper);
  color: var(--ink-2);
  font-family: var(--sans);
  font-size: 12.2px;
  font-weight: 500;
  cursor: pointer;
  transition: border-color 0.12s ease, background 0.12s ease, color 0.12s ease;
}}
.ctl-btn:hover {{
  border-color: var(--ink);
  color: var(--ink);
}}
.ctl-btn.active {{
  background: var(--ink);
  color: var(--paper);
  border-color: var(--ink);
}}
.link-btn {{
  appearance: none;
  background: none;
  border: none;
  padding: 0;
  font-family: var(--sans);
  font-size: 12.2px;
  color: var(--ink-3);
  text-decoration: underline;
  text-decoration-color: #c5cbd3;
  text-underline-offset: 2px;
  cursor: pointer;
}}
.link-btn:hover {{
  color: var(--ink);
  text-decoration-color: var(--ink);
}}
.input-ctl, select.input-ctl {{
  padding: 5px 9px;
  border: 1px solid #c9ced6;
  border-radius: 2px;
  background: var(--paper);
  color: var(--ink);
  font-family: var(--sans);
  font-size: 12.5px;
}}
.input-ctl:focus, select.input-ctl:focus {{
  outline: none;
  border-color: var(--ink);
}}

/* Stress-test toggles & typographic footnote block */
.stress-row {{
  margin-top: 14px;
}}
.stress-label {{
  font-size: 12px;
  font-weight: 600;
  color: var(--ink-3);
  margin-bottom: 8px;
}}
.stress-chips {{
  display: flex;
  flex-wrap: wrap;
  gap: 7px;
}}
.ed-note {{
  border-left: 2px solid #9aa2ac;
  padding: 6px 0 6px 15px;
  margin: 12px 0;
  font-size: 13px;
  line-height: 1.56;
  color: var(--ink-2);
}}
.ed-note-ink {{ border-left-color: var(--rule-strong); }}
.ed-note-teal {{ border-left-color: var(--teal); }}
.ed-note-indigo {{ border-left-color: var(--indigo); }}
.ed-note-ochre {{ border-left-color: var(--ochre); }}

/* ==================== TAB 2: 76-RESIDUE STRIP & INSPECTOR ==================== */
.toolbar {{
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  justify-content: space-between;
  gap: 10px 16px;
  margin-bottom: 12px;
}}
.seq-grid {{
  display: grid;
  grid-template-columns: repeat(19, minmax(0, 1fr));
  gap: 4px;
}}
@media (max-width: 1060px) {{
  .seq-grid {{ grid-template-columns: repeat(13, minmax(0, 1fr)); }}
}}
@media (max-width: 680px) {{
  .seq-grid {{ grid-template-columns: repeat(8, minmax(0, 1fr)); }}
}}
.res-tile {{
  position: relative;
  border: 1px solid var(--rule);
  border-radius: 2px;
  padding: 5px 2px 5px;
  text-align: center;
  cursor: pointer;
  user-select: none;
  transition: border-color 0.1s ease;
}}
.res-tile:hover {{
  border-color: var(--ink) !important;
  z-index: 2;
}}
.res-tile.selected {{
  outline: 2px solid var(--ink);
  outline-offset: 1px;
  z-index: 3;
}}
.res-pos {{
  font-family: var(--mono);
  font-size: 9.2px;
  opacity: 0.78;
  line-height: 1;
}}
.res-aa {{
  font-family: var(--mono);
  font-size: 13.5px;
  font-weight: 700;
  line-height: 1.22;
  margin-top: 2px;
}}
.res-dot {{
  width: 4px;
  height: 4px;
  border-radius: 50%;
  margin: 2px auto 0;
}}
.legend-strip {{
  display: flex;
  flex-wrap: wrap;
  gap: 8px 16px;
  font-size: 11.8px;
  color: var(--ink-3);
  margin-top: 10px;
  align-items: center;
}}
.leg-swatch {{
  display: inline-block;
  width: 10px;
  height: 10px;
  border-radius: 1px;
  margin-right: 5px;
  vertical-align: -1px;
  border: 1px solid rgba(17, 19, 21, 0.22);
}}
.landmark-bar {{
  display: flex;
  flex-wrap: wrap;
  gap: 5px;
  margin-top: 10px;
  align-items: center;
}}
.lm-btn {{
  font-family: var(--mono);
  font-size: 11px;
  padding: 3px 7px;
  border-radius: 2px;
  border: 1px solid var(--rule);
  background: var(--paper);
  color: var(--ink-2);
  cursor: pointer;
}}
.lm-btn:hover {{
  border-color: var(--ink);
  color: var(--ink);
  background: var(--paper-tint);
}}

.insp-head {{
  display: flex;
  align-items: baseline;
  justify-content: space-between;
  gap: 12px;
  flex-wrap: wrap;
  margin-bottom: 12px;
}}
.insp-res {{
  font-family: var(--mono);
  font-size: 20px;
  font-weight: 700;
  color: var(--ink);
}}
.insp-res small {{
  font-family: var(--sans);
  font-size: 12.5px;
  font-weight: 400;
  color: var(--ink-3);
  margin-left: 6px;
}}
.insp-tags {{
  font-family: var(--sans);
  font-size: 10.8px;
  font-weight: 600;
  letter-spacing: 0.07em;
  text-transform: uppercase;
  color: var(--ink-3);
}}
.insp-mini-strip {{
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 10px;
  padding: 9px 0;
  margin-bottom: 12px;
  border-top: 1px solid var(--rule);
  border-bottom: 1px solid var(--rule);
}}
.insp-mini-val {{
  font-family: var(--mono);
  font-size: 13.5px;
  font-weight: 600;
  color: var(--ink);
}}
.insp-mini-lbl {{
  font-size: 10px;
  text-transform: uppercase;
  letter-spacing: 0.06em;
  color: var(--ink-faint);
  margin-top: 1px;
}}
.insp-slac-box {{
  background: var(--paper-tint);
  border-left: 2px solid #9aa2ac;
  padding: 8px 12px;
  font-size: 12.4px;
  margin: 10px 0 12px;
}}
.mini-sub {{
  font-size: 11px;
  font-weight: 600;
  letter-spacing: 0.07em;
  text-transform: uppercase;
  color: var(--ink-3);
  margin: 14px 0 6px;
}}

.svg-plate {{
  width: 100%;
  background: var(--paper);
  border: 1px solid var(--rule);
  border-radius: 2px;
  padding: 10px;
}}
.slider-row {{
  display: grid;
  grid-template-columns: 195px minmax(0, 1fr) 52px;
  gap: 10px;
  align-items: center;
  margin-bottom: 10px;
  font-size: 13px;
}}
@media (max-width: 640px) {{
  .slider-row {{ grid-template-columns: 1fr; gap: 4px; }}
}}
.slider-row input[type="range"] {{
  width: 100%;
  accent-color: var(--ink);
}}
.tier-readout {{
  background: var(--paper-tint);
  border-top: 1.5px solid var(--rule-strong);
  border-bottom: 1px solid var(--rule);
  padding: 14px 16px;
  font-size: 12.8px;
  line-height: 1.58;
}}

/* ==================== TAB 3: PUBLICATION FIGURES & PYMOL ==================== */
.journal-figure {{
  margin: 0 0 38px;
  padding-bottom: 32px;
  border-bottom: 1px solid var(--rule);
}}
.journal-figure:last-child {{
  margin-bottom: 12px;
  border-bottom: none;
  padding-bottom: 0;
}}
.fig-plate {{
  background: var(--paper);
  border: 1px solid var(--rule);
  padding: 14px;
  text-align: center;
  cursor: zoom-in;
  transition: border-color 0.14s ease;
}}
.fig-plate:hover {{
  border-color: #7d8690;
}}
.fig-plate img {{
  max-width: 100%;
  height: auto;
  display: block;
  margin: 0 auto;
}}
.fig-caption {{
  margin-top: 12px;
  font-size: 13.3px;
  line-height: 1.58;
  color: var(--ink-2);
}}
.fig-caption .fig-num {{
  font-family: var(--serif);
  font-weight: 700;
  color: var(--ink);
}}
.fig-src {{
  font-family: var(--mono);
  font-size: 11.2px;
  color: var(--ink-faint);
  margin-left: 6px;
}}

.compare-box {{
  display: none;
  margin-bottom: 24px;
  padding: 16px;
  background: var(--paper-tint);
  border-top: 1.5px solid var(--rule-strong);
  border-bottom: 1px solid var(--rule);
}}
.pymol-item {{
  display: flex;
  flex-direction: column;
}}
.pymol-item .fig-plate {{
  padding: 10px;
}}
.pymol-item .fig-plate img {{
  max-height: 225px;
}}
.pymol-title {{
  margin-top: 8px;
  font-family: var(--serif);
  font-size: 13.8px;
  font-weight: 600;
  color: var(--ink);
}}
.pymol-sub {{
  font-family: var(--mono);
  font-size: 11px;
  color: var(--ink-3);
  margin-top: 2px;
}}

/* ==================== TAB 4: RNA-SEQ LEGEND ==================== */
.chart-legend {{
  display: flex;
  flex-wrap: wrap;
  gap: 8px 16px;
  font-size: 11.8px;
  color: var(--ink-2);
  margin-bottom: 8px;
  align-items: center;
}}
.chart-leg-item {{
  display: inline-flex;
  align-items: center;
  gap: 6px;
}}
.chart-leg-line {{
  display: inline-block;
  width: 16px;
  height: 2px;
}}

/* ==================== TAB 5: QC AUDIT LEDGER ==================== */
.qc-ledger {{
  border-top: 1.5px solid var(--rule-strong);
  border-bottom: 1.5px solid var(--rule-strong);
}}
.qc-row {{
  padding: 13px 0;
  border-bottom: 1px solid var(--rule-soft);
}}
.qc-row:last-child {{ border-bottom: none; }}
.qc-row-head {{
  display: flex;
  align-items: baseline;
  justify-content: space-between;
  gap: 12px;
  margin-bottom: 5px;
}}
.qc-row-title {{
  font-size: 13.8px;
  font-weight: 600;
  color: var(--ink);
}}
.qc-row-title .qc-num {{
  font-family: var(--mono);
  font-size: 12px;
  color: var(--ink-3);
  margin-right: 6px;
}}
.qc-row-body {{
  font-size: 13px;
  line-height: 1.55;
  color: var(--ink-2);
  padding-left: 26px;
}}
.qc-row-body div + div {{ margin-top: 4px; }}
.qc-row-body strong {{ color: var(--ink); font-weight: 600; }}
.strike {{
  text-decoration: line-through;
  color: var(--ink-faint);
}}

/* ==================== TAB 6: WET-LAB & CAVEATS ==================== */
.protocol-list {{
  border-top: 1.5px solid var(--rule-strong);
  border-bottom: 1.5px solid var(--rule-strong);
}}
.protocol-item {{
  padding: 18px 0;
  border-bottom: 1px solid var(--rule);
}}
.protocol-item:last-child {{ border-bottom: none; }}
.protocol-title {{
  margin: 0 0 10px;
  font-family: var(--serif);
  font-size: 16px;
  font-weight: 600;
  color: var(--ink);
}}
.protocol-field {{
  font-size: 13.3px;
  line-height: 1.58;
  margin-bottom: 6px;
}}
.protocol-field:last-child {{ margin-bottom: 0; }}
.protocol-k {{
  font-weight: 600;
  color: var(--ink);
}}
.protocol-k.k-confirm {{ color: var(--teal-dark); }}
.protocol-k.k-falsify {{ color: var(--vermilion-dark); }}

.caveat-item {{
  border-left: 2px solid #9aa2ac;
  padding: 2px 0 2px 16px;
}}
.caveat-kicker {{
  font-size: 10.3px;
  font-weight: 700;
  letter-spacing: 0.09em;
  text-transform: uppercase;
  color: var(--ink-3);
  margin-bottom: 3px;
}}
.caveat-title {{
  margin: 0 0 6px;
  font-family: var(--serif);
  font-size: 15px;
  font-weight: 600;
  color: var(--ink);
}}
.caveat-item p {{
  margin: 0;
  font-size: 13.2px;
  line-height: 1.58;
  color: var(--ink-2);
}}

/* ==================== TAB 7: ARCHIVAL STRIP ==================== */
.record-strip {{
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 24px;
  padding: 16px 0;
  margin-bottom: 30px;
  border-top: 1px solid var(--rule);
  border-bottom: 1px solid var(--rule);
}}
@media (max-width: 820px) {{
  .record-strip {{ grid-template-columns: 1fr; gap: 16px; }}
}}
.record-col h3 {{
  margin: 0 0 8px;
  font-size: 10.8px;
  font-weight: 700;
  letter-spacing: 0.09em;
  text-transform: uppercase;
  color: var(--ink-3);
}}
.record-col dl {{
  margin: 0;
  display: grid;
  grid-template-columns: auto 1fr;
  gap: 3px 12px;
  font-family: var(--mono);
  font-size: 11.6px;
  line-height: 1.55;
}}
.record-col dt {{ color: var(--ink-3); }}
.record-col dd {{ margin: 0; color: var(--ink); font-weight: 500; }}

/* ==================== LIGHTBOX & TOOLTIP ==================== */
.lightbox {{
  position: fixed;
  inset: 0;
  background: rgba(17, 19, 21, 0.88);
  display: none;
  align-items: center;
  justify-content: center;
  z-index: 999;
  padding: 24px;
}}
.lightbox.open {{ display: flex; }}
.lightbox-inner {{
  max-width: 96vw;
  max-height: 94vh;
  background: #ffffff;
  border-radius: 2px;
  padding: 14px;
  box-shadow: 0 20px 60px rgba(0, 0, 0, 0.45);
  display: flex;
  flex-direction: column;
  gap: 10px;
}}
.lightbox-inner img {{
  max-width: 92vw;
  max-height: 82vh;
  object-fit: contain;
  display: block;
}}
.lightbox-cap {{
  color: var(--ink);
  font-size: 12.6px;
  display: flex;
  justify-content: space-between;
  align-items: center;
  gap: 14px;
  border-top: 1px solid var(--rule);
  padding-top: 8px;
}}

.tooltip-float {{
  position: fixed;
  pointer-events: none;
  background: var(--ink);
  color: #f6f7f9;
  padding: 6px 9px;
  border-radius: 2px;
  font-size: 11.6px;
  line-height: 1.42;
  max-width: 270px;
  z-index: 600;
  display: none;
}}

/* ==================== SLIDE-OVER NOTES DRAWER ==================== */
.drawer-backdrop {{
  position: fixed;
  inset: 0;
  background: rgba(17, 19, 21, 0.22);
  z-index: 390;
  display: none;
}}
.drawer-backdrop.open {{ display: block; }}
.notes-drawer {{
  position: fixed;
  top: 0;
  right: 0;
  bottom: 0;
  width: 400px;
  max-width: 92vw;
  background: var(--paper);
  border-left: 1px solid var(--rule-strong);
  z-index: 400;
  display: none;
  flex-direction: column;
}}
.notes-drawer.open {{ display: flex; }}
.drawer-head {{
  display: flex;
  align-items: center;
  justify-content: space-between;
  padding: 18px 20px 14px;
  border-bottom: 1px solid var(--rule);
}}
.drawer-head h2 {{
  margin: 0;
  font-family: var(--serif);
  font-size: 18px;
  font-weight: 600;
  color: var(--ink);
}}
.drawer-close {{
  appearance: none;
  background: none;
  border: none;
  font-size: 20px;
  line-height: 1;
  color: var(--ink-3);
  cursor: pointer;
  padding: 2px 6px;
}}
.drawer-close:hover {{ color: var(--ink); }}
.drawer-bar {{
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  padding: 8px 20px;
  background: var(--paper-tint);
  border-bottom: 1px solid var(--rule-soft);
  font-size: 11.6px;
  color: var(--ink-3);
}}
.drawer-body {{
  flex: 1;
  display: flex;
  padding: 16px 20px;
}}
.drawer-body textarea {{
  width: 100%;
  height: 100%;
  border: 1px solid var(--rule);
  border-radius: 2px;
  padding: 12px;
  font-family: var(--sans);
  font-size: 13.5px;
  line-height: 1.58;
  color: var(--ink);
  background: var(--paper);
  resize: none;
}}
.drawer-body textarea:focus {{
  outline: none;
  border-color: var(--ink);
}}
.drawer-foot {{
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 8px;
  padding: 12px 20px 16px;
  border-top: 1px solid var(--rule);
}}

/* ==================== PRINT MONOGRAPH STYLESHEET ==================== */
@media print {{
  @page {{
    size: letter;
    margin: 0.65in 0.7in;
  }}
  body {{
    background: #ffffff !important;
    color: #111315 !important;
    font-size: 10.5pt !important;
    line-height: 1.48 !important;
  }}
  .container {{
    max-width: none !important;
    padding: 0 !important;
  }}
  .sticky-nav,
  .drawer-backdrop,
  .notes-drawer,
  .lightbox,
  .tooltip-float,
  .stress-row,
  .landmark-bar,
  .no-print {{
    display: none !important;
  }}
  .masthead {{ padding-top: 0 !important; }}
  .masthead-title {{ font-size: 19pt !important; }}
  .main-content {{ padding-top: 16pt !important; padding-bottom: 0 !important; }}
  .tab-panel {{
    display: block !important;
    page-break-before: always;
  }}
  #tab-brief {{
    page-break-before: auto !important;
  }}
  .tbl-scroll-y {{
    max-height: none !important;
    overflow: visible !important;
  }}
  .journal-figure,
  .protocol-item,
  .caveat-item,
  .qc-row,
  .pymol-item,
  table.booktabs tr {{
    break-inside: avoid;
    page-break-inside: avoid;
  }}
  a {{
    color: #111315 !important;
    text-decoration: none !important;
  }}
}}
</style>
</head>
<body>

<header class="masthead">
  <div class="container">
    <div class="masthead-inner">
      <div class="masthead-kicker">Virology Conjectures &middot; Conjecture 01 &middot; Commit {commit_hash_upper} &middot; main</div>
      <h1 class="masthead-title">Selective Relaxation of Stress-Dependent Surface Constraint in Viral Ubiquitins and Convergent Conjugation-Incompetent Giant-Virus &Delta;GG Effectors</h1>
      <div class="masthead-meta">
        <span>Confidence: <span class="conf-hi">High</span> (comparative &amp; omics) &middot; <span class="conf-mod">Moderate</span> (mechanism; requires wet-lab testing)</span>
        <span class="meta-sep">&middot;</span>
        <span>51 live-verified references</span>
        <span class="meta-sep">&middot;</span>
        <span>0 reproducibility discrepancies</span>
      </div>
    </div>
  </div>
</header>

<nav class="sticky-nav" aria-label="Supplement sections">
  <div class="container nav-row">
    <div class="tab-strip" role="tablist">
      <button type="button" class="tab-btn active" role="tab" aria-selected="true" data-tab="tab-brief">Overview</button>
      <button type="button" class="tab-btn" role="tab" aria-selected="false" data-tab="tab-explorer">Residue &amp; DMS Explorer</button>
      <button type="button" class="tab-btn" role="tab" aria-selected="false" data-tab="tab-figures">Figures &amp; 3D</button>
      <button type="button" class="tab-btn" role="tab" aria-selected="false" data-tab="tab-omics">Omics &amp; Genomics</button>
      <button type="button" class="tab-btn" role="tab" aria-selected="false" data-tab="tab-qc">QC Audit &amp; Prior Art</button>
      <button type="button" class="tab-btn" role="tab" aria-selected="false" data-tab="tab-tests">Experimental Tests</button>
      <button type="button" class="tab-btn" role="tab" aria-selected="false" data-tab="tab-refs">References (51)</button>
    </div>
    <div class="nav-utils">
      <input type="text" id="quickJump" class="nav-jump" placeholder="Jump: Q49, R54" aria-label="Jump to ubiquitin residue" />
      <button type="button" id="notesBtn" class="nav-notes-btn">Notes<span id="notesDot" class="notes-dot" aria-hidden="true"></span></button>
    </div>
  </div>
</nav>

<main class="container main-content">

  <!-- ==================== TAB 1: OVERVIEW ==================== -->
  <section id="tab-brief" class="tab-panel active">
    <div class="metrics-strip" aria-label="Key quantitative findings">
      <div>
        <div class="metric-val">189 <small>(151 core)</small></div>
        <div class="metric-lbl">Pan-Virome v-Ub</div>
        <div class="metric-sub">15 clades &middot; UBL-filtered</div>
      </div>
      <div>
        <div class="metric-val">33 / 33</div>
        <div class="metric-lbl">Marseilleviridae &Delta;GG</div>
        <div class="metric-sub">100% &middot; +16 distinct Mimi</div>
      </div>
      <div>
        <div class="metric-val">#11 / 1,134</div>
        <div class="metric-lbl">mchi_501 RNA-seq</div>
        <div class="metric-sub">99.12th pct &middot; 80&times; cumul.</div>
      </div>
      <div>
        <div class="metric-val">12.29 &plusmn; 7.5</div>
        <div class="metric-lbl">MEL_221c / Virion</div>
        <div class="metric-sub">#82/175 &middot; +MEL_206 DUB</div>
      </div>
      <div>
        <div class="metric-val">4.80&times;10<sup>&minus;4</sup></div>
        <div class="metric-lbl">Bio-Clean UBD15 LRT</div>
        <div class="metric-sub">NonIf: UBD .134 &middot; E1 .034</div>
      </div>
      <div>
        <div class="metric-val">51 / 51</div>
        <div class="metric-lbl">Live-Verified Refs</div>
        <div class="metric-sub">50 PubMed + 9WG9 &middot; 200 OK</div>
      </div>
    </div>

    <div class="cols-2 prose">
      <div>
        <h3>Core Falsifiable Claim</h3>
        <p>Independently captured virus-encoded ubiquitins (v-Ub) across eukaryotic dsDNA and RNA viruses preserve core folding stability (Tsuboyama et al. 2023 &Delta;&Delta;G) and baseline conjugation constraints (Mavor et al. 2016 Tier 3), yet undergo <strong>selective relaxation of purifying constraint specifically at stress-only surface pleiotropy sites (Tier 2)</strong>.</p>
        <p>In amoeba- and protist-infecting giant viruses across <strong>three independent families</strong> (<em>Marseilleviridae</em>, <em>Mimiviridae</em>, <em>Mesomimiviridae</em>), viral ubiquitins exhibit convergent C-terminal truncation of Gly75&ndash;Gly76 (&Delta;GG) to encode <strong>actively transcribed, virion-packaged, purifying-selected conjugation-incompetent effectors</strong> preserving the Ile44/UBD-binding surface and all 7 internal lysines while blocking linear Met1 chains via Ac-Ser2 and focally relaxing E1-exclusive contacts such as Q49S &mdash; a <strong>candidate local UBD/<code>MEL_206</code>-DUB/ESCRT-autophagy/Rpn13 competitive inhibitor and/or internal-lysine polyubiquitin-acceptor substrate</strong>.</p>
      </div>
      <div>
        <h3>Significance &amp; Novelty Boundary</h3>
        <p>Resolves the Roscoe et al. (2013) / Mavor et al. (2016) discrepancy between eukaryotic ubiquitin&rsquo;s extreme sequence conservation and its mutational tolerance under standard laboratory growth using natural horizontal gene transfers as a multi-replicated evolutionary experiment: <strong>multi-stress interaction pleiotropy</strong> &mdash; independent of thermodynamic folding stability (<code>hits4</code> |RSA+&Delta;&Delta;G <em>r</em> = +0.740, <em>p</em> = 6.89&times;10<sup>&minus;6</sup>, exact df = <em>n</em> &minus; 2 &minus; <em>k</em>) &mdash; constrains eukaryotic ubiquitin surface residues.</p>
        <p>Simultaneously uncovers an unrecognized family-wide class of virion-delivered conjugation-incompetent &Delta;GG effectors (33/33 <em>Marseilleviridae</em>; 16 distinct <em>Mimiviridae</em>; FloV-SA2) naturally paralleling engineered non-conjugatable Ub&Delta;GG/UbV inhibitors by ~10<sup>8</sup> years. Live PMC full-text sweeps confirm 0 prior recognition of giant-virus &Delta;GG truncation or non-conjugatable effectors in Xia et al. (2022), Thomy et al. (2024), Karki &amp; Aylward (2025), or M&uuml;hlberg et al. (2026) (0 main-text hits for <code>MEL_221c</code>).</p>
      </div>
    </div>

    <div class="sub-block">
      <div class="sub-head">
        <h2 class="sub-title">Confidence by Claim &amp; Empirical Control Stress-Tests</h2>
        <button type="button" class="link-btn no-print" id="confReset">Reset stress-test toggles</button>
      </div>
      <div class="tbl-scroll">
        <table class="booktabs">
          <thead>
            <tr>
              <th style="width:29%">Sub-Claim</th>
              <th style="width:21%">Qualitative Confidence</th>
              <th>Empirical Basis &amp; Boundaries</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <td><strong style="font-weight:600;color:var(--ink)">1. Selective relaxation of stress-sensitive surface constraint (independent of folding &Delta;&Delta;G)</strong></td>
              <td id="confBadge1"><span class="rating rating-high">High</span></td>
              <td>Holds across independent viral clades (<code>hits4</code> Tier 2 vs Tier 3 MW <em>p</em> = 0.0002, 13/13 cutoffs), survives removing single outlier <em>Yasminevirus</em> <code>A0A5K0UAC6</code> (0.67 vs 0.00, <em>p</em> = 0.0028; 13/13 cutoffs), and dissociates cleanly from folding &Delta;&Delta;G (&Delta;&Delta;G|RSA <em>r</em> = &minus;0.065, <em>p</em> = 0.736; Roscoe Growth |RSA+&Delta;&Delta;G <em>r</em> = +0.740, <em>p</em> = 6.89&times;10<sup>&minus;6</sup>).</td>
            </tr>
            <tr>
              <td><strong style="font-weight:600;color:var(--ink)">2. Convergent, actively expressed, virion-packaged, purifying-selected giant-virus &Delta;GG ubiquitins</strong></td>
              <td id="confBadge2"><span class="rating rating-high">High</span></td>
              <td>Conserved across 33/33 <em>Marseilleviridae</em>, 16 distinct <em>Mimiviridae</em> (14 unique CDS), and <em>Mesomimiviridae</em> FloV-SA2, transcribed and virion-packaged across 4 independent LC-MS/MS studies (with Ac-Ser2 confirmed in <code>mg507</code>/<code>ma434</code>), under strong gene-wide purifying selection (&omega; = 0.047) with focal E1-face relaxation (<code>E1excl8</code> vs <code>NonIfSurf</code> <em>p</em> = 0.034).</td>
            </tr>
            <tr>
              <td><strong style="font-weight:600;color:var(--ink)">3. Specific biochemical mechanism (local UBD / MEL_206-DUB / Rpn13 / ESCRT competitive inhibitor and/or poly-Ub acceptor)</strong></td>
              <td id="confBadge3"><span class="rating rating-mod">Moderate</span><span class="rating-sub">requires wet-lab testing</span></td>
              <td>Structurally compatible with clash-free Ile44-patch engagement (0.42&ndash;0.45 &Aring; vs 5V1Y) and unobstructed K63/K11/K33/K29 accessibility, but sequence conservation cannot uniquely pinpoint Rpn13 (<code>UBD15_bio</code> vs <code>NonIfSurf</code> <em>p</em> = 0.134, shared Ile44 surface), virion K48 di-Gly is host-identical, and <code>MEL_221c</code> stoichiometry (12.3 copies/virion, Late) vs <em>Megavirus</em> <code>mchi_501</code> (top-1%, Early-Intermediate) requires wet-lab resolution.</td>
            </tr>
          </tbody>
        </table>
      </div>
      <div class="stress-row no-print">
        <div class="stress-label">Empirical-control &amp; assumption stress-tests (toggle to inspect sensitivity):</div>
        <div class="stress-chips" id="assumpChips">
          <button type="button" class="ctl-btn" data-c1="High" data-c2="High" data-c3="Moderate" data-desc="<strong>no-Yasminevirus sensitivity (A0A5K0UAC6 removed):</strong> Claim 1 remains <strong>High</strong> &mdash; Tier 2 vs Tier 3 stays significant (0.67 vs 0.00, MW p = 0.0028; 13/13 cutoffs; 3/6 sites D32, G35, A46), Tier 1 vs Tier 3 = 0.73 vs 0.00 (p = 9.04&times;10<sup>&minus;4</sup>), and Roscoe Growth |RSA+&Delta;&Delta;G = +0.565 (p = 1.74&times;10<sup>&minus;3</sup>).">Remove Yasminevirus outlier (A0A5K0UAC6)</button>
          <button type="button" class="ctl-btn" data-c1="High" data-c2="High" data-c3="Moderate" data-desc="<strong>Non-interface surface control (UBD15_bio vs NonIfSurf p = 0.134):</strong> Claim 2 remains <strong>High</strong> (gene-wide &omega; = 0.047 + focal E1excl8 relaxation vs NonIfSurf p = 0.034), while Claim 3 stays bounded at <strong>Moderate (requires wet-lab testing)</strong> because I44-patch conservation is shared across Rpn13, UBDs, MEL_206 DUB, and ESCRT/autophagy receptors.">UBD15_bio vs NonIfSurf null (p = 0.134)</button>
          <button type="button" class="ctl-btn" data-c1="High" data-c2="High" data-c3="Moderate" data-desc="<strong>K48 di-Gly host identity:</strong> LIFAGK[+114]QLEDGR is 100% identical to host A. castellanii Ub (P49633). Treating it strictly as host-chain signal leaves Claim 2 <strong>High</strong> and 7-Lys codon LRT (p = 5.94&times;10<sup>&minus;7</sup>) intact, while keeping Claim 3 at <strong>Moderate (requires wet-lab testing)</strong> until virus-unique di-Gly MS/MS is run.">Treat K48 di-Gly as 100% host-derived</button>
          <button type="button" class="ctl-btn" data-c1="High" data-c2="High" data-c3="Moderate" data-desc="<strong>Stoichiometry &amp; timing contrast:</strong> MEL_221c (~12.3 copies/virion, Late peaking at 10 h) cannot bulk-titrate cytoplasmic proteasomes at entry, favoring a local viral-factory/core or compartment-restricted role in Marseilleviridae versus top-1% Early-Intermediate Megavirus mchi_501 (Claim 3: <strong>Moderate &mdash; requires wet-lab testing</strong>).">MEL_221c stoichiometry (12.3 copies, Late)</button>
          <button type="button" class="ctl-btn" data-c1="High" data-c2="High" data-c3="High" data-desc="<strong>Hypothetical Wet-Lab Test #1 confirmation:</strong> Recombinant V9SDB1 binds candidate I44 partner(s) at low-&mu;M Kd (I44A abolishes), shows 0% E1 charging, and accepts host poly-Ub chains on K63/K11/K33/K48 in vitro &rarr; elevates Claim 3 from <strong>Moderate</strong> to <strong>High</strong>.">If Wet-Lab Test #1 confirms partner &amp; acceptor</button>
        </div>
        <div id="assumpNote" class="ed-note ed-note-ink" style="display:none"></div>
      </div>
    </div>

    <div class="sub-block">
      <div class="sub-head">
        <h2 class="sub-title">Verified Primary-Data Evidence Summary</h2>
      </div>
      <div class="tbl-scroll">
        <table class="booktabs">
          <thead>
            <tr>
              <th style="width:19%">Test / Control</th>
              <th style="width:22%">Primary Source</th>
              <th>Verified Quantitative Result</th>
              <th style="width:22%">Implication</th>
            </tr>
          </thead>
          <tbody>
            <tr><td><strong>Orthology &amp; Host Controls</strong></td><td>151 core (15 clades) / 189 exp v-Ub; 73 euk; 7 host Ubs</td><td>All host&ndash;human diffs (0&ndash;3/76) fall strictly inside 8 excluded polymorphic sites; retired A0A5K0U951 removed; 7 majaniviruses labeled <code>Nimaviridae_endogenous</code></td><td>Rules out UBL &amp; host-polymorphism artifacts</td></tr>
            <tr><td><strong>Stress-Pleiotropy Tiers</strong></td><td>Roscoe &rsquo;13/&rsquo;14 + Mavor &rsquo;16 5-stress (n=34)</td><td><code>hits4</code> Roscoe Growth |RSA r=+0.749 (p=5.24&times;10<sup>&minus;7</sup>); Tier 2 (Q2,K6,D32,G35,A46,N60) 1.33 vs 0.06 (p=0.0002, <strong>13/13 cutoffs</strong>); <strong>no-Yasmine: 0.67 vs 0.00 (p=0.0028, 3/6 sites)</strong></td><td>Selective relaxation of stress-only surface constraint</td></tr>
            <tr><td><strong>Stability (&Delta;&Delta;G) Dissociation</strong></td><td>Tsuboyama &rsquo;23 1UBQ (1,349/bg; 1,368 cons.; n=30 surf)</td><td>Consistent <code>hits4</code>: &Delta;&Delta;G|RSA <strong>r=&minus;0.065 (p=0.736 n.s.)</strong>; ctrl RSA+&Delta;&Delta;G: RosGr <strong>r=+0.740 (p=6.89&times;10<sup>&minus;6</sup>)</strong>, DMSO <strong>r=+0.710 (p=2.32&times;10<sup>&minus;5</sup>)</strong>, no-Yasmine r=+0.565 (p=1.74&times;10<sup>&minus;3</sup>)</td><td>Functional pleiotropy, not cryptic folding stability</td></tr>
            <tr><td><strong>Asgard Pre-LECA Contrast</strong></td><td>28 Asgard Ub (29.3% id, 82.1% GG+)</td><td>Zero corr. with ANY Mavor condition on conserved surf (p &ge; 0.39); all-75 tracks E1 (|RSA r=+0.365, p=1.40&times;10<sup>&minus;3</sup>)</td><td>Pre-LECA Ub predates eukaryotic surface constraint</td></tr>
            <tr><td><strong>&Delta;GG Retention &amp; Regulation</strong></td><td>33 Marseille + 16 distinct Mimi + FloV-SA2 + 3 &Delta;G76 + 10 Pandora</td><td><strong>33/33</strong> Marseille &Delta;GG (24 TAA/8 TAG/1 TGA, 0 vestigial GG), 24/33 AAATATTT@-33/-34 (OR=20.5); <strong>16/16</strong> Mimi (14 CDS, 16/16 AAAATTGA, <strong>15&ndash;19 bp</strong> hairpins)</td><td>Rules out pseudogenes across 3 giant-virus families</td></tr>
            <tr class="row-tint"><td><strong>Parametric Codon LRTs</strong></td><td>IQ-TREE 3.0.1 MG+FQ (24 Marseille CDS, 45 br)</td><td><strong>UBD15_bio vs E1excl8: p=4.80&times;10<sup>&minus;4</sup></strong>; UBD14_bio (0N/89S): p=2.11&times;10<sup>&minus;9</sup>; Lys7 vs E1nonLys6: p=5.94&times;10<sup>&minus;7</sup>. Controls: <strong>UBD vs NonIf p=0.134 (n.s.) &middot; E1 vs NonIf p=0.034</strong></td><td>Gene-wide purifying selection + focal E1-face relaxation</td></tr>
            <tr><td><strong>RNA-seq &amp; Virion LC-MS/MS</strong></td><td>6 primary omics datasets (PRIDE/ENA/PMC)</td><td>MAR_ORF247 #58/457 (5.5&times; cumul.); mchi_501 <strong>#11/1,134 (80&times; cumul.)</strong>; MEL_221c <strong>12.29 copies</strong> + MEL_206 DUB + L8H730 (1/3 XL-MS); mg507 (2) &amp; ma434 (3) <strong>Ac-Ser2</strong> PSMs</td><td>Active expression, virion delivery &amp; M1-chain block</td></tr>
            <tr><td><strong>3D Atomic Geometry</strong></td><td>21 PISA-audited PDBs (4II3 2.90 &Aring;) + 15 proteins (16 models)</td><td>&Delta;GG pLDDT 96.3&ndash;97.4; Rpn13 5V1Y 0.42&ndash;0.45 &Aring; (0 clashes); R74* stops <strong>8.56 &Aring;</strong> short of ATP &alpha;-P (G76.O 3.12 &Aring; / G76.C 3.67 &Aring;); K63/11/33/29 100% clear</td><td>Structural basis of E1 failure + clash-free UBD engagement</td></tr>
          </tbody>
        </table>
      </div>
    </div>
  </section>

  <!-- ==================== TAB 2: RESIDUE & DMS EXPLORER ==================== -->
  <section id="tab-explorer" class="tab-panel">
    <div class="sec-header">
      <h2 class="sec-title">76-Residue Ubiquitin, DMS &amp; SLAC Explorer</h2>
      <p class="sec-sub">Select any residue along the 1&ndash;76 sequence strip or interactive scatter plot to inspect yeast DMS profiles, Tsuboyama &Delta;&Delta;G, 24-CDS SLAC counts, host controls, and PISA-audited 3D heavy-atom distances.</p>
    </div>

    <div class="toolbar no-print">
      <div style="display:flex;align-items:center;gap:10px;flex-wrap:wrap">
        <label for="colorMode" style="font-size:12.5px;font-weight:600;color:var(--ink)">Color strip by</label>
        <select id="colorMode" class="input-ctl">
          <option value="tier">Mavor 2016 Stress Tier (T1 / T2 / T3 / Core / Poly8)</option>
          <option value="iface">3D Bio-Clean Interface (UBD15_bio / E1excl8 / 7-Lys / Core)</option>
          <option value="slac">Marseilleviridae 24-CDS SLAC N/(N+S)</option>
          <option value="dms_growth">Roscoe 2013 Whole-Cell Growth DMS</option>
          <option value="dms_e1">Roscoe 2014 Isolated E1 Activation DMS</option>
          <option value="mavor_dmso">Mavor 2016 Baseline DMSO</option>
          <option value="mavor_min_stress">Mavor 2016 Min(4 Stresses)</option>
          <option value="ddg">Tsuboyama 2023 1UBQ Folding &Delta;&Delta;G</option>
          <option value="h4">Pure GG+ 4-Family Viral Hits (0&ndash;4)</option>
        </select>
      </div>
      <span class="mono" style="font-size:11.2px;color:var(--ink-3)">Dot marker: canonical Lys (slate) &middot; Arg (vermilion)</span>
    </div>

    <div class="seq-grid" id="seqGrid"></div>
    <div class="legend-strip" id="seqLegend"></div>
    <div class="landmark-bar" id="landmarkBar"></div>

    <div class="sub-block">
      <div class="cols-2" style="align-items:start">
        <div id="resInspector"></div>

        <div>
          <div class="sub-head" style="margin-bottom:10px">
            <h3 class="sub-title">Site-Level Scatter &amp; Live Partial Spearman</h3>
            <span class="mono" style="font-size:11.6px;color:var(--ink);font-weight:600" id="scatterStats">r = &mdash;</span>
          </div>
          <div class="no-print" style="display:flex;flex-wrap:wrap;gap:6px;margin-bottom:10px">
            <select id="scX" class="input-ctl" style="flex:1;min-width:135px;font-size:11.8px;padding:4px 6px" aria-label="Scatter X axis">
              <option value="dms_growth">X: Roscoe Growth</option>
              <option value="mavor_dmso">X: Mavor DMSO</option>
              <option value="mavor_min_stress">X: Mavor Min-Stress</option>
              <option value="mavor_caf">X: Mavor Caffeine</option>
              <option value="mavor_dtt">X: Mavor DTT</option>
              <option value="mavor_hu">X: Mavor HU</option>
              <option value="mavor_mg132">X: Mavor MG132</option>
              <option value="dms_e1">X: Roscoe Isol. E1</option>
              <option value="ddg">X: Tsuboyama &Delta;&Delta;G</option>
              <option value="rsa">X: 1UBQ RSA</option>
            </select>
            <select id="scY" class="input-ctl" style="flex:1;min-width:140px;font-size:11.8px;padding:4px 6px" aria-label="Scatter Y axis">
              <option value="h4">Y: GG+ 4-Fam Hits</option>
              <option value="h4_ny">Y: GG+ (no-Yasmine)</option>
              <option value="h5">Y: Collapsed 5-Fam</option>
              <option value="h6">Y: Pilot 6-Fam Hits</option>
              <option value="div_gg_cw">Y: GG+ Clade-Wtd Div</option>
              <option value="div_mars">Y: Marseille &Delta;GG Div</option>
              <option value="m33_n_frac">Y: Marseille N/(N+S)</option>
              <option value="div_asg">Y: Asgard Archaea Div</option>
            </select>
            <select id="scSub" class="input-ctl" style="min-width:130px;font-size:11.8px;padding:4px 6px" aria-label="Residue subset">
              <option value="surf34">34 Conserved Surf</option>
              <option value="surf30">30 Surf (w/ &Delta;&Delta;G)</option>
              <option value="core">35 Buried Core</option>
              <option value="all75">All 75 (pos 2&ndash;76)</option>
            </select>
          </div>
          <div class="svg-plate" id="scatterBox"></div>
          <div class="legend-strip" style="margin-top:8px">
            <span><span class="leg-swatch" style="background:#0a8a76"></span>Tier 1</span>
            <span><span class="leg-swatch" style="background:#c85228"></span>Tier 2</span>
            <span><span class="leg-swatch" style="background:#4c5b8c"></span>Tier 3</span>
            <span><span class="leg-swatch" style="background:#757d86"></span>Core</span>
            <span><span class="leg-swatch" style="background:#8a4b08"></span>Poly8</span>
            <span style="margin-left:auto;color:var(--ink-faint)">Click any point to sync inspector</span>
          </div>
        </div>
      </div>
    </div>

    <div class="sub-block">
      <div class="sub-head">
        <h3 class="sub-title">Live Mavor Tier-2 Threshold Sensitivity Sweeper (n = 34 Conserved Surface)</h3>
        <button type="button" class="link-btn no-print" id="tierReset">Reset locked cutoffs (&minus;0.15 / &minus;0.22)</button>
      </div>
      <div class="cols-2-tight" style="align-items:center">
        <div>
          <div class="slider-row no-print">
            <label for="cutDmso">Baseline DMSO cutoff (&ge;):</label>
            <input type="range" id="cutDmso" min="-0.22" max="-0.08" step="0.01" value="-0.15" />
            <span class="mono" id="lblDmso">&minus;0.15</span>
          </div>
          <div class="slider-row no-print">
            <label for="cutStress">Min-stress cutoff (&lt;):</label>
            <input type="range" id="cutStress" min="-0.30" max="-0.16" step="0.01" value="-0.22" />
            <span class="mono" id="lblStress">&minus;0.22</span>
          </div>
          <p style="margin:6px 0 0;font-size:12.8px;color:var(--ink-3)">Verified significance across all <strong>13/13</strong> valid 2D threshold pairs (<code>min_stress &lt; DMSO</code>: <code>hits4 p = 5.8&times;10<sup>&minus;5</sup>&ndash;0.0323</code>; <code>no-Yasminevirus p = 0.00027&ndash;0.0073</code>). Adjust sliders to test cutoffs live against primary data.</p>
        </div>
        <div id="tierLiveOut" class="tier-readout"></div>
      </div>
    </div>
  </section>

  <!-- ==================== TAB 3: FIGURES & 3D ==================== -->
  <section id="tab-figures" class="tab-panel">
    <div class="sec-header">
      <h2 class="sec-title">Publication Figures &amp; 3D Structural Views</h2>
      <p class="sec-sub">Four publication plates (300-DPI PNG and vector SVG, <code>&ge; 9.0 pt</code> verified) followed by five ray-traced PyMOL renders. Click any figure plate to enlarge.</p>
    </div>

    <div id="pubFigList"></div>

    <div class="sub-block">
      <div class="sub-head">
        <h3 class="sub-title">Ray-Traced 3D PyMOL Views (<code>figures/pymol/</code> &middot; <code>.pse</code> Sessions)</h3>
        <button type="button" class="ctl-btn no-print" id="cmpBtn">Compare Two Faces Side-by-Side</button>
      </div>
      <div id="compareBox" class="compare-box">
        <div style="font-family:var(--serif);font-size:14.5px;font-weight:600;color:var(--ink);margin-bottom:12px">Two-Face Evolutionary Split &mdash; Tunisvirus &Delta;GG (V9SDB1, core pLDDT 97.4, 0.37 &Aring; vs 1UBQ)</div>
        <div class="cols-2-tight">
          <div>
            <div class="fig-plate" data-zoom="view_a1" data-zcap="View A1 — Strictly conserved UBD/Rpn13 interface (0N/89S bio-clean across 33 genomes; Q49S rim highlighted in vermilion)"><img id="cmpA1" alt="View A1 — Conserved UBD/Rpn13 interface" /></div>
            <div style="text-align:center;font-size:12.4px;margin-top:7px;color:var(--teal-dark);font-weight:600">Strictly Conserved UBD / Rpn13 Interface (0N / 89S; 14/14 invariant)</div>
          </div>
          <div>
            <div class="fig-plate" data-zoom="view_a2" data-zcap="View A2 — Rotated 180°: Relaxed E1-exclusive face (ML ω = 0.085; D32 FCCH, D39/Q40 crossover loop, Q49S, ΔGG75–76)"><img id="cmpA2" alt="View A2 — Relaxed E1-exclusive face" /></div>
            <div style="text-align:center;font-size:12.4px;margin-top:7px;color:var(--vermilion-dark);font-weight:600">Rotated 180&deg;: Relaxed E1-Exclusive Face (ML &omega; = 0.085)</div>
          </div>
        </div>
      </div>
      <div class="cols-3" id="pymolGrid"></div>
    </div>
  </section>

  <!-- ==================== TAB 4: OMICS & GENOMICS ==================== -->
  <section id="tab-omics" class="tab-panel">
    <div class="sec-header">
      <h2 class="sec-title">Primary Omics, Expanded Genomics &amp; Codon-Model LRTs</h2>
      <p class="sec-sub">Interactive RNA-seq expression trajectories, 4-study virion proteomics audit, complete parametric <code>IQ-TREE MG+FQ</code> codon-model LRTs, and searchable 64-locus giant-virus genome catalog.</p>
    </div>

    <div class="cols-2" style="align-items:start">
      <div>
        <div class="sub-head" style="margin-bottom:10px">
          <h3 class="sub-title">RNA-seq Expression Time-Courses</h3>
          <div class="no-print" style="display:flex;gap:5px">
            <button type="button" class="ctl-btn active" id="rnaBtnMars">Marseillevirus T19</button>
            <button type="button" class="ctl-btn" id="rnaBtnMega">Megavirus (top 1%)</button>
          </div>
        </div>
        <div id="rnaLegend" class="chart-legend"></div>
        <div class="svg-plate" id="rnaSvgBox"></div>
        <div id="rnaMeta" style="font-size:12.8px;color:var(--ink-3);margin-top:10px;line-height:1.56"></div>
      </div>

      <div>
        <div class="sub-head" style="margin-bottom:10px">
          <h3 class="sub-title">Virion LC-MS/MS Proteomics (4 Studies, 2 Viral Orders)</h3>
        </div>
        <div class="tbl-scroll">
          <table class="booktabs compact">
            <thead><tr><th>Virus &amp; &Delta;GG Locus</th><th>Archive</th><th>Verified Abundance &amp; PTM Evidence</th></tr></thead>
            <tbody>
              <tr><td><strong>Noumeavirus</strong><br><span class="mono">NMV_210</span></td><td>Fabre 2017<br><span class="mono">PXD003910</span></td><td>Packaged in mature virions (<strong>Rank #81</strong>); co-packaged with DUB <code>NMV_226</code> (#94); F-box &amp; host Ub absent.</td></tr>
              <tr class="row-tint"><td><strong>Melbournevirus</strong><br><span class="mono">MEL_221c</span></td><td>Fabre &rsquo;17 + M&uuml;hlberg &rsquo;26<br><span class="mono">PXD064933</span></td><td><strong>12.29 &plusmn; 7.48 copies/virion</strong> (#82/175 viral &gt; 10.2 median; 0/94 host Ub); co-packaged with AF3-validated core DUB <strong><code>MEL_206</code></strong> (26.2 &plusmn; 6.3 copies). 3 virus-unique XL-MS peps (<code>K6,K11,K33</code>) in Reps 1&ndash;3 (<code>MEL_247</code> 2/3, <code>MEL_223b</code> 2/3, host GTPase <code>L8H730</code> 1/3 [26.0 &plusmn; 11.6 copies]); <code>K48</code> di-Gly in 4/4 reps (caveat below).</td></tr>
              <tr><td><strong>Megavirus chilensis</strong><br><span class="mono">mg507 / mchi_501</span></td><td>Bessenay &rsquo;24 + Alempic &rsquo;24<br><span class="mono">PXD052049/041298</span></td><td><strong>89.5% cov</strong>, 9 specific peps, #136/237; replicated (4 virus-unique peps, 12 total PSMs / 9 virus-unique). <strong>MS/MS <code>Ac-Ser2</code> (+42.01 Da, 2 Ac-Ser2 PSMs)</strong> blocks M1 chains.</td></tr>
              <tr><td><strong>Moumouvirus</strong><br><span class="mono">ma434</span></td><td>Alempic 2024<br><span class="mono">PXD041298</span></td><td>2 virus-unique peps (16 total PSMs) + <strong>MS/MS <code>Ac-Ser2</code> (<code>Ac-SFQIFVK</code>, 3 Ac-Ser2 PSMs)</strong> blocking linear M1 ubiquitination.</td></tr>
              <tr><td><strong>CroV BV-PW1</strong><br><span class="mono">crov350 (&Delta;G76)</span></td><td>Fischer 2014<br><span class="mono">PXD000993</span></td><td><strong>Honest negative:</strong> 0 hits across 204 virion protein groups.</td></tr>
            </tbody>
          </table>
        </div>
        <div class="ed-note ed-note-ochre" style="margin-top:12px;margin-bottom:0">
          <strong>QC-Bounded Caveats (M&uuml;hlberg 2026):</strong> (1) <code>LIFAGK[+114.0429]QLEDGR</code> is 100% identical to host <em>A. castellanii</em> Ub (<code>P49633</code>), marking host K48-ubiquitination of <code>MEL_221c</code> and/or host K48 chains on virion histones. (2) Virus-unique XL-MS links appear in individual replicate sheets (Reps 1&ndash;3: <code>MEL_247</code> 2/3, <code>MEL_223b</code> 2/3, host GTPase <code>L8H730</code> 1/3), below the stricter combined network filter. (3) <code>MEL_275</code> is dropped as a DUB (early TF large subunit).
        </div>
      </div>
    </div>

    <div class="sub-block">
      <div class="sub-head">
        <h3 class="sub-title">Parametric Codon-Model LRTs (<code>IQ-TREE 3.0.1</code> &mdash; Path-Free ML Verification)</h3>
        <span class="mono sub-note">24 Marseilleviridae CDS (45 br, ML &omega; = 0.047) &middot; 14 Mimiviridae CDS (ML &omega; = 0.019)</span>
      </div>
      <div class="tbl-scroll">
        <table class="booktabs compact" id="lrtTable">
          <thead>
            <tr>
              <th>Test</th><th>Model</th><th>Partition 1</th><th>ML &omega;<sub>1</sub></th>
              <th>Partition 2</th><th>ML &omega;<sub>2</sub></th><th>2&Delta;lnL (df)</th><th>&chi;&sup2; P-value</th><th>Interpretation</th>
            </tr>
          </thead>
          <tbody></tbody>
        </table>
      </div>
    </div>

    <div class="sub-block">
      <div class="sub-head">
        <h3 class="sub-title">Deduplicated Giant-Virus Genome Catalog (64 Loci)</h3>
        <div class="no-print" style="display:flex;gap:8px;flex-wrap:wrap">
          <select id="genFilter" class="input-ctl" aria-label="Filter viral family">
            <option value="ALL">All Groups (64)</option>
            <option value="Marseilleviridae">Marseilleviridae &Delta;GG (33)</option>
            <option value="Mimiviridae (Megamimivirinae)">Mimiviridae &Delta;GG (16 distinct)</option>
            <option value="Mesomimiviridae">Mesomimiviridae FloV-SA2 (1)</option>
            <option value="ΔG76">&Delta;G76 Monomers (3 distinct)</option>
            <option value="Pandoraviridae">Pandoraviridae G76D Fusions (11)</option>
          </select>
          <input type="text" id="genSearch" class="input-ctl" style="min-width:230px" placeholder="Filter organism, accession, Q49S..." aria-label="Search genomes" />
        </div>
      </div>
      <div class="tbl-scroll-y">
        <table class="booktabs compact" id="genTable">
          <thead>
            <tr>
              <th class="sortable" data-sort="family">Family<span class="sort-ind"></span></th>
              <th class="sortable" data-sort="organism">Organism<span class="sort-ind"></span></th>
              <th class="sortable" data-sort="acc">Accession<span class="sort-ind"></span></th>
              <th class="sortable" data-sort="archetype">Type<span class="sort-ind"></span></th>
              <th class="sortable" data-sort="aa_len">Len<span class="sort-ind"></span></th>
              <th class="sortable" data-sort="stop">Stop<span class="sort-ind"></span></th>
              <th>Vest. GG</th>
              <th>Promoter</th>
              <th>Hairpin</th>
              <th class="sortable" data-sort="aa49">AA49<span class="sort-ind"></span></th>
              <th>MEL_206 DUB</th>
              <th>Notes</th>
            </tr>
          </thead>
          <tbody></tbody>
        </table>
      </div>
      <div id="genCount" class="mono" style="font-size:11.5px;color:var(--ink-3);margin-top:8px"></div>
    </div>
  </section>

  <!-- ==================== TAB 5: QC AUDIT & PRIOR ART ==================== -->
  <section id="tab-qc" class="tab-panel">
    <div class="sec-header">
      <h2 class="sec-title">Independent Adversarial QC Audit &amp; Prior-Art Boundary</h2>
      <p class="sec-sub">Complete transparency log of all 17 independent adversarial checks, retired draft numbers, and full-text PMC prior-art verification.</p>
    </div>

    <div class="sub-head">
      <h3 class="sub-title">17-Row Fresh-Context QC Audit Log</h3>
      <div class="no-print" style="display:flex;gap:6px;flex-wrap:wrap;align-items:center">
        <button type="button" class="ctl-btn active qc-fbtn" data-qcf="ALL">All (17)</button>
        <button type="button" class="ctl-btn qc-fbtn" data-qcf="Resolved">Resolved (15)</button>
        <button type="button" class="ctl-btn qc-fbtn" data-qcf="Caveat">Caveat (2)</button>
        <input type="text" id="qcSearch" class="input-ctl" placeholder="Search QC checks..." aria-label="Search QC checks" />
      </div>
    </div>
    <div id="qcList" class="qc-ledger"></div>

    <div class="sub-block">
      <div class="sub-head">
        <h3 class="sub-title">Retired Draft Numbers vs. Locked Publication Numbers</h3>
        <span class="mono sub-note">Commit {commit_hash}</span>
      </div>
      <div class="tbl-scroll">
        <table class="booktabs" id="retiredTable">
          <thead>
            <tr>
              <th style="width:42%">Retired Draft Statement (Purged)</th>
              <th>Locked Verified Value (Commit <code>{commit_hash}</code>)</th>
            </tr>
          </thead>
          <tbody></tbody>
        </table>
      </div>
    </div>

    <div class="sub-block">
      <div class="sub-head">
        <h3 class="sub-title">Prior-Art Boundary Matrix</h3>
        <span class="sub-note">Live PubMed, PMC Full-Text XML &amp; RCSB PDB Audited</span>
      </div>
      <div class="tbl-scroll">
        <table class="booktabs" id="priorTable">
          <thead>
            <tr>
              <th style="width:24%">Prior Work</th>
              <th style="width:37%">Already Established (Cited Explicitly)</th>
              <th>Boundary &mdash; What Conjecture #01 Newly Establishes</th>
            </tr>
          </thead>
          <tbody></tbody>
        </table>
      </div>
    </div>
  </section>

  <!-- ==================== TAB 6: EXPERIMENTAL TESTS ==================== -->
  <section id="tab-tests" class="tab-panel">
    <div class="sec-header">
      <h2 class="sec-title">Decisive Experimental Tests &amp; Remaining Open Caveats</h2>
      <p class="sec-sub">Falsifiable wet-lab assays designed to confirm or refute each sub-claim, paired with every remaining methodological boundary.</p>
    </div>

    <div class="sub-head">
      <h3 class="sub-title">Three Decisive Wet-Lab Tests</h3>
    </div>
    <div id="wetlabCards" class="protocol-list"></div>

    <div class="sub-block">
      <div class="sub-head">
        <h3 class="sub-title">Four Remaining Open Caveats</h3>
        <span class="sub-note">Basis for Moderate mechanistic confidence</span>
      </div>
      <div class="cols-2">
        <div class="caveat-item">
          <div class="caveat-kicker">1 &middot; Partner Degeneracy &amp; Stoichiometry</div>
          <h4 class="caveat-title">Shared I44 Surface, Stoichiometry &amp; Expression Timing</h4>
          <p><code>UBD15_bio vs NonIfSurf</code> is null (<code>p = 0.134</code>), the <code>I44</code> patch is shared across Rpn13, ESCRT/autophagy UBDs, and DUBs (including co-packaged <code>MEL_206</code>), and <code>MEL_221c</code> (<code>12.3</code> copies/virion, Late peaking at 10 h) cannot bulk-titrate cytoplasmic proteasomes during entry (contrasting with top-1% Early-Intermediate <em>Megavirus</em> <code>mchi_501</code>).</p>
        </div>
        <div class="caveat-item">
          <div class="caveat-kicker">2 &middot; MS/MS Sequence Ambiguity</div>
          <h4 class="caveat-title">MEL_221c K48 Di-Gly Peptide Host Identity</h4>
          <p><code>LIFAGK[+114.0429]QLEDGR</code> (4/4 virion reps, 8.88&times;10<sup>6</sup> int.) is 100% identical between <code>MEL_221c</code> and host <em>A. castellanii</em> Ub (<code>P49633</code>), so it marks host K48-ubiquitination of <code>MEL_221c</code> and/or host K48 chains on virion histones <code>MEL_368/369</code>.</p>
        </div>
        <div class="caveat-item">
          <div class="caveat-kicker">3 &middot; Honest Phylogenetic &amp; Proteomic Nulls</div>
          <h4 class="caveat-title">Younger Mimiviridae Crown Null &amp; CroV Virion Absence</h4>
          <p>While <em>Mimiviridae</em> &Delta;GG (16 distinct genomes, 14 CDS) shows ML &omega;=0.0187, 0N/9S on all 7 lysines, top-1% RNA-seq, and MS/MS <code>Ac-Ser2</code>, its younger crown (<code>tree_len=1.63</code>) is underpowered to split UBD vs E1 internally (LRT p=1.00), and CroV <code>crov350</code> (&Delta;G76) is absent from virions (<code>PXD000993</code>).</p>
        </div>
        <div class="caveat-item">
          <div class="caveat-kicker">4 &middot; Cross-Kingdom Proxy &amp; Data Access</div>
          <h4 class="caveat-title">Yeast DMS Proxy &amp; Publisher-Gated Matrices</h4>
          <p>Pleiotropy tiers rely on <em>S. cerevisiae</em> DMS, and raw variant tables for <code>Padhy 2023</code> dominant-negative co-expression and <code>Mavor 2018</code> extended stresses reside behind publisher portals (not mirrored in open APIs; never bypassed).</p>
        </div>
      </div>
    </div>
  </section>

  <!-- ==================== TAB 7: REFERENCES (51) ==================== -->
  <section id="tab-refs" class="tab-panel">
    <div class="sec-header">
      <h2 class="sec-title">Live-Verified Bibliography (51) &amp; Archival Record</h2>
      <p class="sec-sub">Every citation verified programmatically via NCBI PubMed <code>esummary</code> and CrossRef REST API (HTTP 200) with mandatory title-keyword checks.</p>
    </div>

    <div class="record-strip">
      <div class="record-col">
        <h3>Repository &amp; Archival State</h3>
        <dl>
          <dt>Commit</dt><dd>{commit_hash} (origin/main)</dd>
          <dt>Working tree</dt><dd>100% clean</dd>
          <dt>Packaged files</dt><dd>76 (16 MB)</dd>
          <dt>Local paths</dt><dd>0 hardcoded</dd>
          <dt>Retired labels</dt><dd>0 remaining</dd>
        </dl>
      </div>
      <div class="record-col">
        <h3>Reproducibility &amp; Figures</h3>
        <dl>
          <dt>reproduce_stats.py</dt><dd>PASS (0 discrepancies)</dd>
          <dt>make_figures.py</dt><dd>4/4 PNG + SVG</dd>
          <dt>Min font (9.0 pt)</dt><dd>0 violations</dd>
          <dt>Visual inspection</dt><dd>4/4 PASS</dd>
          <dt>PyMOL sessions</dt><dd>4 .pse + fetcher</dd>
          <dt>Bibliography</dt><dd>51/51 HTTP 200 + KW</dd>
        </dl>
      </div>
      <div class="record-col">
        <h3>Discovery Funnel Record</h3>
        <dl>
          <dt>Completed scouts</dt><dd>14 (20 runs)</dd>
          <dt>Aborted (no brief)</dt><dd>1 (Dec 04)</dd>
          <dt>Cleanly falsified</dt><dd>1 (KILLED)</dd>
          <dt>Parked locally</dt><dd>12</dd>
          <dt>Graduated (QC)</dt><dd>1 (Conjecture #01)</dd>
        </dl>
      </div>
    </div>

    <div class="sub-head">
      <h3 class="sub-title">Verified References (50 PubMed + 1 RCSB PDB DOI = 51)</h3>
      <div class="no-print" style="display:flex;gap:8px;flex-wrap:wrap">
        <select id="refCat" class="input-ctl" style="max-width:290px" aria-label="Filter reference category"><option value="ALL">All Categories (51)</option></select>
        <input type="text" id="refSearch" class="input-ctl" style="min-width:240px" placeholder="Search author, PMID, DOI, topic..." aria-label="Search references" />
      </div>
    </div>
    <div class="tbl-scroll">
      <table class="booktabs" id="refTable">
        <thead>
          <tr>
            <th style="width:42px">#</th>
            <th>Citation &amp; Role</th>
            <th style="width:210px">Identifiers &amp; Check</th>
          </tr>
        </thead>
        <tbody></tbody>
      </table>
    </div>
    <div id="refCount" class="mono" style="font-size:11.5px;color:var(--ink-3);margin-top:8px"></div>
  </section>

</main>

<!-- Fullscreen Figure Lightbox -->
<div class="lightbox" id="lightbox" role="dialog" aria-modal="true" aria-label="Enlarged figure">
  <div class="lightbox-inner">
    <img id="lbImg" alt="Zoomed Figure" />
    <div class="lightbox-cap">
      <span id="lbCap"></span>
      <button type="button" class="ctl-btn" id="lbClose">Close (Esc)</button>
    </div>
  </div>
</div>

<!-- Minimalist Slide-Over Reader Notes Drawer -->
<div class="drawer-backdrop" id="notesBackdrop"></div>
<aside class="notes-drawer" id="notesDrawer" aria-label="Reader Notes">
  <div class="drawer-head">
    <h2>Reader Notes</h2>
    <button type="button" class="drawer-close" id="notesClose" aria-label="Close notes">&times;</button>
  </div>
  <div class="drawer-bar">
    <div style="display:flex;gap:10px;align-items:center">
      <span>Insert:</span>
      <button type="button" class="link-btn" id="notesStampSec">+ Section</button>
      <button type="button" class="link-btn" id="notesStampRes">+ Residue</button>
    </div>
    <span class="mono" id="notesSavedHint">Saved locally</span>
  </div>
  <div class="drawer-body">
    <textarea id="notesArea" placeholder="Private margin notes (persisted locally in your browser; exportable as Markdown)..."></textarea>
  </div>
  <div class="drawer-foot">
    <div style="display:flex;gap:8px">
      <button type="button" class="ctl-btn active" id="exportBtn">Export .md</button>
      <button type="button" class="ctl-btn" id="copyNotesBtn">Copy</button>
    </div>
    <button type="button" class="link-btn" id="clearNotesBtn">Clear</button>
  </div>
</aside>

<!-- Floating SVG Tooltip -->
<div class="tooltip-float" id="svgTip"></div>

<script>
const WB_DATA = {data_js};
const WB_IMAGES = {images_js};

(function() {{
  const STORE_KEY = "virology_conj01_supplement_v3";
  let state = {{
    activeTab: "tab-brief",
    selectedPos: 49,
    notesText: ""
  }};
  try {{
    const saved = JSON.parse(localStorage.getItem(STORE_KEY) || "null");
    if (saved && typeof saved === "object") {{
      if (typeof saved.selectedPos === "number" && saved.selectedPos >= 1 && saved.selectedPos <= 76) {{
        state.selectedPos = saved.selectedPos;
      }}
      if (typeof saved.notesText === "string") {{
        state.notesText = saved.notesText;
      }}
    }}
  }} catch (e) {{}}

  function saveState() {{
    try {{ localStorage.setItem(STORE_KEY, JSON.stringify(state)); }} catch (e) {{}}
    updateNotesIndicator();
  }}

  const $$ = (s) => Array.from(document.querySelectorAll(s));
  function esc(s) {{
    return String(s == null ? "" : s)
      .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }}
  function supDigits(n) {{
    const map = {{ "-":"\u207b", "0":"\u2070", "1":"\u00b9", "2":"\u00b2", "3":"\u00b3", "4":"\u2074", "5":"\u2075", "6":"\u2076", "7":"\u2077", "8":"\u2078", "9":"\u2079" }};
    return String(n).split("").map(c => map[c] || c).join("");
  }}
  function fmtP(p) {{
    if (p == null || isNaN(p)) return "\u2014";
    if (p === 0) return "< 1\u00d710\u207b\u00b9\u2076";
    if (p < 0.001) {{
      const e = Math.floor(Math.log10(p));
      const m = p / Math.pow(10, e);
      return `${{m.toFixed(2)}}\u00d710${{supDigits(e)}}`;
    }}
    return p.toFixed(4);
  }}
  function fmtNum(v, d=2, sign=false) {{
    if (v == null || isNaN(v)) return "\u2014";
    const s = v.toFixed(d);
    return (sign && v > 0) ? ("+" + s) : s;
  }}

  // ==================== TAB NAVIGATION ====================
  const TAB_LABELS = {{
    "tab-brief": "Overview",
    "tab-explorer": "Residue & DMS Explorer",
    "tab-figures": "Figures & 3D",
    "tab-omics": "Omics & Genomics",
    "tab-qc": "QC Audit & Prior Art",
    "tab-tests": "Experimental Tests",
    "tab-refs": "References (51)"
  }};
  const TAB_SLUGS = {{
    "tab-brief": "overview",
    "tab-explorer": "explorer",
    "tab-figures": "figures",
    "tab-omics": "omics",
    "tab-qc": "qc",
    "tab-tests": "tests",
    "tab-refs": "references"
  }};
  const SLUG_TO_TAB = Object.fromEntries(Object.entries(TAB_SLUGS).map(([k, v]) => [v, k]));
  function activateTab(tabId, updateHash = true) {{
    state.activeTab = tabId;
    $$(".tab-panel").forEach(p => p.classList.toggle("active", p.id === tabId));
    $$(".tab-btn").forEach(b => {{
      const on = b.dataset.tab === tabId;
      b.classList.toggle("active", on);
      b.setAttribute("aria-selected", on ? "true" : "false");
    }});
    if (updateHash && TAB_SLUGS[tabId]) {{
      try {{ history.replaceState(null, "", "#" + TAB_SLUGS[tabId]); }} catch (e) {{}}
    }}
    window.scrollTo({{ top: 0, behavior: "instant" }});
  }}
  $$(".tab-btn").forEach(b => b.addEventListener("click", () => activateTab(b.dataset.tab, true)));
  window.addEventListener("hashchange", () => {{
    const slug = (location.hash || "").replace(/^#/, "").toLowerCase();
    if (SLUG_TO_TAB[slug]) activateTab(SLUG_TO_TAB[slug], false);
  }});

  // ==================== QUICK RESIDUE JUMP ====================
  document.getElementById("quickJump").addEventListener("keydown", (e) => {{
    if (e.key !== "Enter") return;
    const raw = e.target.value.trim().toUpperCase();
    const m = raw.match(/(\d+)/);
    if (!m) return;
    const pos = parseInt(m[1], 10);
    if (pos >= 1 && pos <= 76) {{
      state.selectedPos = pos;
      saveState();
      activateTab("tab-explorer");
      renderResidueStrip();
      renderInspector(pos);
      renderScatter();
      e.target.value = "";
    }}
  }});

  // ==================== READER NOTES DRAWER ====================
  const notesBackdrop = document.getElementById("notesBackdrop");
  const notesDrawer = document.getElementById("notesDrawer");
  const notesArea = document.getElementById("notesArea");
  const notesDot = document.getElementById("notesDot");
  const notesSavedHint = document.getElementById("notesSavedHint");

  function updateNotesIndicator() {{
    notesDot.classList.toggle("has-notes", state.notesText.trim().length > 0);
  }}
  function openNotes() {{
    notesBackdrop.classList.add("open");
    notesDrawer.classList.add("open");
    notesArea.focus();
  }}
  function closeNotes() {{
    notesBackdrop.classList.remove("open");
    notesDrawer.classList.remove("open");
  }}
  notesArea.value = state.notesText;
  updateNotesIndicator();

  document.getElementById("notesBtn").addEventListener("click", openNotes);
  document.getElementById("notesClose").addEventListener("click", closeNotes);
  notesBackdrop.addEventListener("click", closeNotes);

  notesArea.addEventListener("input", () => {{
    state.notesText = notesArea.value;
    saveState();
    notesSavedHint.textContent = "Saved locally";
  }});

  function stampNote(line) {{
    const cur = notesArea.value;
    const prefix = cur && !cur.endsWith("\n") ? "\n" : "";
    notesArea.value = cur + prefix + line;
    state.notesText = notesArea.value;
    saveState();
    notesArea.focus();
  }}
  document.getElementById("notesStampSec").addEventListener("click", () => {{
    stampNote(`## ${{TAB_LABELS[state.activeTab] || state.activeTab}}\n- `);
  }});
  document.getElementById("notesStampRes").addEventListener("click", () => {{
    const r = WB_DATA.residues[state.selectedPos - 1];
    if (r) stampNote(`- **${{r.wt}}${{r.pos}}** (${{r.tier}}, ${{r.iface}}): `);
  }});

  function buildNotesMarkdown() {{
    const body = state.notesText.trim() || "(No notes entered.)";
    return [
      "# Reader Notes \u2014 Conjecture #01 (`conjecture-01-viral-ubiquitin-decoy`)",
      "",
      `- **Commit:** \`{commit_hash}\` (\`origin/main\`)`,
      `- **Confidence:** High (comparative & omics) \u00b7 Moderate (mechanism; requires wet-lab testing)`,
      "",
      body,
      "",
      "---",
      "*Exported from Conjecture #01 Interactive Data & Figure Supplement.*"
    ].join("\n");
  }}
  document.getElementById("exportBtn").addEventListener("click", () => {{
    const blob = new Blob([buildNotesMarkdown()], {{ type: "text/markdown;charset=utf-8" }});
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = "conjecture_01_notes.md";
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  }});
  document.getElementById("copyNotesBtn").addEventListener("click", () => {{
    const btn = document.getElementById("copyNotesBtn");
    navigator.clipboard.writeText(buildNotesMarkdown()).then(() => {{
      btn.textContent = "Copied";
      setTimeout(() => {{ btn.textContent = "Copy"; }}, 1400);
    }});
  }});
  document.getElementById("clearNotesBtn").addEventListener("click", () => {{
    if (!state.notesText.trim()) return;
    if (!confirm("Clear saved reader notes in this browser?")) return;
    notesArea.value = "";
    state.notesText = "";
    saveState();
    notesSavedHint.textContent = "Cleared";
  }});

  // ==================== TAB 1: CONFIDENCE STRESS-TESTER ====================
  function ratingHtml(level) {{
    if (level === "High") return '<span class="rating rating-high">High</span>';
    if (level === "Low") return '<span class="rating rating-low">Low</span>';
    return '<span class="rating rating-mod">Moderate</span><span class="rating-sub">requires wet-lab testing</span>';
  }}
  function updateConfidence() {{
    const active = $$("#assumpChips .ctl-btn.active");
    let c1 = "High", c2 = "High", c3 = "Moderate";
    const descs = [];
    active.forEach(el => {{
      if (el.dataset.c3 === "High") c3 = "High";
      descs.push(el.dataset.desc);
    }});
    document.getElementById("confBadge1").innerHTML = ratingHtml(c1);
    document.getElementById("confBadge2").innerHTML = ratingHtml(c2);
    document.getElementById("confBadge3").innerHTML = ratingHtml(c3);
    const noteEl = document.getElementById("assumpNote");
    if (descs.length) {{
      noteEl.style.display = "block";
      noteEl.innerHTML = descs.map(d => `<div style="margin-bottom:5px">${{d}}</div>`).join("");
    }} else {{
      noteEl.style.display = "none";
      noteEl.innerHTML = "";
    }}
  }}
  document.getElementById("confReset").addEventListener("click", () => {{
    $$("#assumpChips .ctl-btn").forEach(ch => ch.classList.remove("active"));
    updateConfidence();
  }});
  $$("#assumpChips .ctl-btn").forEach(ch => {{
    ch.addEventListener("click", () => {{
      ch.classList.toggle("active");
      updateConfidence();
    }});
  }});

  // ==================== TAB 2: 76-RESIDUE STRIP & INSPECTOR ====================
  const TIER_COLORS = {{
    "Tier 1": {{ bg: "#edf6f4", bd: "#0a8a76", fg: "#065e50" }},
    "Tier 2": {{ bg: "#fbf0eb", bd: "#c85228", fg: "#923614" }},
    "Tier 3": {{ bg: "#eff1f7", bd: "#4c5b8c", fg: "#2f3b63" }},
    "Core":   {{ bg: "#f4f5f6", bd: "#b8bfc7", fg: "#3e4650" }},
    "Poly8":  {{ bg: "#f9f4e8", bd: "#b08434", fg: "#6e470c" }},
    "Met1":   {{ bg: "#f7f7f5", bd: "#c5cad0", fg: "#555c65" }}
  }};
  const IFACE_COLORS = {{
    "UBD14_bio":       {{ bg: "#edf6f4", bd: "#0a8a76", fg: "#065e50" }},
    "UBD15_bio (Q49)": {{ bg: "#fbf0eb", bd: "#c85228", fg: "#923614" }},
    "E1excl8":         {{ bg: "#f8e7df", bd: "#c85228", fg: "#923614" }},
    "Canon Lys":       {{ bg: "#eff1f7", bd: "#4c5b8c", fg: "#2f3b63" }},
    "ΔGG Tail":        {{ bg: "#c85228", bd: "#923614", fg: "#ffffff" }},
    "Buried Core":     {{ bg: "#f4f5f6", bd: "#b8bfc7", fg: "#3e4650" }},
    "Other Surf":      {{ bg: "#ffffff", bd: "#d2d7de", fg: "#464b52" }}
  }};

  function interpColor(val, lo, hi) {{
    if (val == null || isNaN(val)) return {{ bg: "#f7f7f5", bd: "#d8dce0", fg: "#767e88" }};
    const t = Math.max(0, Math.min(1, (val - lo) / (hi - lo)));
    const r = t < 0.5 ? Math.round(200 + (255 - 200) * (t * 2)) : Math.round(255 + (10 - 255) * ((t - 0.5) * 2));
    const g = t < 0.5 ? Math.round(82 + (255 - 82) * (t * 2))  : Math.round(255 + (138 - 255) * ((t - 0.5) * 2));
    const b = t < 0.5 ? Math.round(40 + (255 - 40) * (t * 2))  : Math.round(255 + (118 - 255) * ((t - 0.5) * 2));
    const lum = 0.299 * r + 0.587 * g + 0.114 * b;
    return {{ bg: `rgb(${{r}},${{g}},${{b}})`, bd: "rgba(17,19,21,0.18)", fg: lum < 145 ? "#ffffff" : "#111315" }};
  }}

  function tileStyle(res, mode) {{
    if (mode === "tier") return TIER_COLORS[res.tier] || TIER_COLORS.Core;
    if (mode === "iface") return IFACE_COLORS[res.iface] || IFACE_COLORS["Other Surf"];
    if (mode === "slac") {{
      if (res.pos >= 75) return {{ bg: "#c85228", bd: "#923614", fg: "#ffffff" }};
      if (res.m33_n_frac == null) return {{ bg: "#f7f7f5", bd: "#d8dce0", fg: "#767e88" }};
      return interpColor(1.0 - res.m33_n_frac, 0, 1);
    }}
    if (mode === "dms_growth" || mode === "dms_e1") return interpColor(res[mode], -0.9, 0.05);
    if (mode === "mavor_dmso" || mode === "mavor_min_stress") return interpColor(res[mode], -0.5, 0.05);
    if (mode === "ddg") return interpColor(res.ddg, -2.5, 0.4);
    if (mode === "h4") return interpColor(4 - res.h4, 0, 4);
    return TIER_COLORS.Core;
  }}

  function renderResidueStrip() {{
    const mode = document.getElementById("colorMode").value;
    const grid = document.getElementById("seqGrid");
    grid.innerHTML = WB_DATA.residues.map(r => {{
      const st = tileStyle(r, mode);
      const sel = r.pos === state.selectedPos ? " selected" : "";
      const dotCol = r.is_K ? "#4c5b8c" : (r.is_R ? "#c85228" : "transparent");
      return `<div class="res-tile${{sel}}" data-pos="${{r.pos}}" style="background:${{st.bg}};border-color:${{st.bd}};color:${{st.fg}}" title="${{r.wt}}${{r.pos}} \u00b7 ${{r.tier}} \u00b7 ${{r.iface}}">
        <div class="res-pos">${{r.pos}}</div>
        <div class="res-aa">${{r.wt}}</div>
        <div class="res-dot" style="background:${{dotCol}}"></div>
      </div>`;
    }}).join("");

    grid.querySelectorAll(".res-tile").forEach(el => {{
      el.addEventListener("click", () => {{
        state.selectedPos = Number(el.dataset.pos);
        saveState();
        renderResidueStrip();
        renderInspector(state.selectedPos);
        renderScatter();
      }});
    }});

    const leg = document.getElementById("seqLegend");
    if (mode === "tier") {{
      leg.innerHTML = [
        ["#edf6f4","Tier 1 Globally Tolerant (n=11)"],
        ["#fbf0eb","Tier 2 Stress-Only Pleiotropic (n=6)"],
        ["#eff1f7","Tier 3 Baseline-Intolerant (n=17)"],
        ["#f4f5f6","Buried Core (RSA < 0.20)"],
        ["#f9f4e8","Excluded Euk-Polymorphic (n=8)"]
      ].map(([c,t]) => `<span><span class="leg-swatch" style="background:${{c}}"></span>${{t}}</span>`).join("");
    }} else if (mode === "iface") {{
      leg.innerHTML = [
        ["#edf6f4","UBD14_bio Conserved (0N/89S)"],
        ["#f8e7df","E1excl8 / Q49S Relaxed"],
        ["#eff1f7","Other Canonical Lysine"],
        ["#c85228","Truncated \u0394GG75\u201376"],
        ["#f4f5f6","Buried Core"]
      ].map(([c,t]) => `<span><span class="leg-swatch" style="background:${{c}}"></span>${{t}}</span>`).join("");
    }} else {{
      leg.innerHTML = `<span><span class="leg-swatch" style="background:#c85228"></span>Low / High Viral Change (Vermilion)</span>
        <span><span class="leg-swatch" style="background:#ffffff"></span>Intermediate</span>
        <span><span class="leg-swatch" style="background:#0a8a76"></span>High / Conserved (Teal)</span>`;
    }}
  }}

  const LANDMARKS = [
    [49,"Q49 (Q49S)"], [54,"R54 (R54K)"], [32,"D32 (Tier2/FCCH)"], [39,"D39 (E1 X-over)"],
    [40,"Q40 (Q40S)"], [8,"L8 (0N/7S)"], [42,"R42 (0N/10S)"], [44,"I44 (UBD core)"],
    [48,"K48 (0N/5S)"], [63,"K63 (12 \u00c5)"], [11,"K11 (15 \u00c5)"], [74,"R74* (0N/16S)"], [76,"G76 (\u0394GG)"]
  ];
  document.getElementById("landmarkBar").innerHTML = `<span style="font-size:11.5px;font-weight:600;color:var(--ink-3);margin-right:4px">Landmarks:</span>` +
    LANDMARKS.map(([p,lbl]) => `<button type="button" class="lm-btn" data-lm="${{p}}">${{lbl}}</button>`).join("");
  $$(".lm-btn").forEach(b => b.addEventListener("click", () => {{
    state.selectedPos = Number(b.dataset.lm);
    saveState();
    renderResidueStrip();
    renderInspector(state.selectedPos);
    renderScatter();
  }}));
  document.getElementById("colorMode").addEventListener("change", renderResidueStrip);

  function renderInspector(pos) {{
    const r = WB_DATA.residues[pos - 1];
    if (!r) return;
    const dmsBars = [
      ["Roscoe Growth", r.dms_growth, -1.0, 0.15],
      ["Roscoe E1", r.dms_e1, -1.0, 0.15],
      ["Mavor DMSO", r.mavor_dmso, -0.55, 0.10],
      ["Mavor Caffeine", r.mavor_caf, -0.55, 0.10],
      ["Mavor DTT", r.mavor_dtt, -0.55, 0.10],
      ["Mavor HU", r.mavor_hu, -0.55, 0.10],
      ["Mavor MG132", r.mavor_mg132, -0.55, 0.10]
    ];
    const barSvgRows = dmsBars.map(([lbl, val, lo, hi], idx) => {{
      const y = 6 + idx * 22;
      const zeroX = 112 + (0 - lo) / (hi - lo) * 184;
      if (val == null) {{
        return `<text x="104" y="${{y+12}}" text-anchor="end" font-size="11" fill="#555c65">${{lbl}}</text>
                <text x="120" y="${{y+12}}" font-size="11" fill="#767e88">n/a</text>`;
      }}
      const vx = 112 + Math.max(0, Math.min(1, (val - lo) / (hi - lo))) * 184;
      const x0 = Math.min(zeroX, vx), bw = Math.max(2, Math.abs(vx - zeroX));
      const col = val < -0.22 ? "#c85228" : (val < -0.10 ? "#4c5b8c" : "#0a8a76");
      return `<text x="104" y="${{y+12}}" text-anchor="end" font-size="11" fill="#22262b">${{lbl}}</text>
              <line x1="${{zeroX}}" y1="${{y}}" x2="${{zeroX}}" y2="${{y+16}}" stroke="#c8cdd4" stroke-width="1"/>
              <rect x="${{x0}}" y="${{y+3}}" width="${{bw}}" height="11" rx="1" fill="${{col}}"/>
              <text x="304" y="${{y+12}}" font-size="10.8" font-family="var(--mono)" fill="#111315">${{fmtNum(val,3,true)}}</text>`;
    }}).join("");

    const pdbRows = [
      ["E1 Uba1 (4II3, ATP)", r.pdb.E1_4II3],
      ["Human E1 (6DC6)", r.pdb.E1_6DC6],
      ["Human Rpn13 (5V1Y)", r.pdb.Rpn13_5V1Y],
      ["Mouse Rpn13 (2Z59)", r.pdb.Rpn13_2Z59],
      ["CUE UBD (1P3Q bio)", r.pdb.CUE_1P3Q_bio],
      ["USP7 DUB (1NBF bio)", r.pdb.DUB_1NBF_bio],
      ["USP2\u2013AcMNPV (9WG9)", r.pdb.DUB_9WG9],
      ["RING E3/E2~Ub (4AP4)", r.pdb.E2E3_4AP4]
    ].map(([name, arr]) => {{
      const d = arr[0], hb = arr[1], ptn = arr[2] || "\u2014";
      const cls = (d != null && d <= 4.0) ? 'style="color:var(--vermilion-dark);font-weight:700"' : ((d != null && d <= 4.5) ? 'style="color:var(--indigo-dark);font-weight:600"' : '');
      return `<tr><td>${{name}}</td><td class="mono" ${{cls}}>${{d != null ? d.toFixed(2) + " \u00c5" : "disordered"}}</td><td class="mono">${{hb}}</td><td class="mono" style="font-size:11px;color:var(--ink-3)">${{esc(ptn)}}</td></tr>`;
    }}).join("");

    const lysBlock = r.lys ? `
      <div class="ed-note ed-note-indigo">
        <strong>7-Lysine Acceptor Geometry (Heavy-Atom SASA):</strong>
        Matched 5V1Y free &rarr; Rpn13-bound N&zeta; SASA = <strong>${{fmtNum(r.lys.rpn13_free_nz_sasa,1)}} &rarr; ${{fmtNum(r.lys.rpn13_nz_sasa,1)}} &Aring;&sup2;</strong>, partner clearance = <strong>${{fmtNum(r.lys.rpn13_dist,1)}} &Aring;</strong> (whole-res &Delta;SASA = ${{fmtNum(r.lys.rpn13_delta_sasa,1)}} &Aring;&sup2;) &middot;
        Free BFVD V9SDB1 N&zeta; SASA = <strong>${{fmtNum(r.lys.free_nz_sasa,1)}} &Aring;&sup2;</strong> (RSA ${{fmtNum(r.lys.free_rsa,3)}}) &middot;
        Docked CUE (1P3Q): clearance = <strong>${{fmtNum(r.lys.cue_dist,1)}} &Aring;</strong> &middot; USP7: ${{fmtNum(r.lys.usp7_dist,1)}} &Aring;.
      </div>` : "";

    const slacTxt = r.m33_N != null
      ? `<strong>${{r.m33_N.toFixed(0)}}N / ${{r.m33_S.toFixed(0)}}S</strong> &middot; tree dS = ${{fmtNum(r.m33_dS,2)}} &middot; &omega; = ${{r.m33_w_inf ? "unbounded (S=0)" : fmtNum(r.m33_w,3)}} &middot; p<sub>purif</sub> = ${{fmtP(r.m33_p)}} &middot; tips: <code>${{esc(r.m33_aas)}}</code>`
      : (r.pos >= 75 ? "<strong>C-terminally truncated in 33/33 Marseilleviridae &amp; 16/16 distinct Mimiviridae &Delta;GG</strong>" : "Initiator Met1");

    const tagParts = [r.tier, r.iface];
    if (r.is_K) tagParts.push("Canonical Lys");
    if (r.is_R) tagParts.push("Canonical Arg");

    document.getElementById("resInspector").innerHTML = `
      <div class="insp-head">
        <div class="insp-res">${{r.wt}}${{r.pos}}<small>1UBQ pos ${{r.pos}}</small></div>
        <div class="insp-tags">${{esc(tagParts.join(" \u00b7 "))}}</div>
      </div>

      <div class="insp-mini-strip">
        <div><div class="insp-mini-val">${{fmtNum(r.rsa,2)}}</div><div class="insp-mini-lbl">1UBQ RSA</div></div>
        <div><div class="insp-mini-val">${{fmtNum(r.ddg,2,true)}}</div><div class="insp-mini-lbl">&Delta;&Delta;G (kcal)</div></div>
        <div><div class="insp-mini-val">${{r.h4}} / 4 <span style="font-size:10.5px;color:var(--ink-3);font-weight:400">(${{r.h5}}/5)</span></div><div class="insp-mini-lbl">GG+ Fam Hits</div></div>
        <div><div class="insp-mini-val">${{r.div_euk != null ? (100*r.div_euk).toFixed(1) + "%" : "\u2014"}}</div><div class="insp-mini-lbl">Euk Div</div></div>
      </div>

      ${{r.note ? `<div class="ed-note ed-note-teal">${{esc(r.note)}}</div>` : ""}}
      ${{lysBlock}}

      <div class="insp-slac-box">
        <div><strong>Marseilleviridae 24-CDS SLAC:</strong> ${{slacTxt}}</div>
        <div style="margin-top:3px"><strong>Host Ub Controls (7 species):</strong> ${{r.host_diffs.length ? esc(r.host_diffs.join(" \u00b7 ")) : '<span style="color:var(--teal-dark)">100% identical to Human Ub across all 7 host comparators</span>'}}</div>
      </div>

      <div class="mini-sub">7-Condition Yeast DMS Profile</div>
      <svg viewBox="0 0 365 162" style="width:100%;max-height:172px;display:block">${{barSvgRows}}</svg>

      <div class="mini-sub">PISA-Audited 3D Heavy-Atom Contacts</div>
      <div class="tbl-scroll">
        <table class="booktabs compact">
          <thead><tr><th>Complex</th><th>Min Dist</th><th>H-b</th><th>Closest Partner Atom</th></tr></thead>
          <tbody>${{pdbRows}}</tbody>
        </table>
      </div>
    `;
  }}

  // ==================== EXACT PURE-JS STATISTICS ====================
  function rankdata(arr) {{
    const n = arr.length;
    const idx = arr.map((v, i) => [v, i]).sort((a, b) => a[0] - b[0]);
    const r = new Array(n);
    let i = 0;
    while (i < n) {{
      let j = i;
      while (j + 1 < n && idx[j + 1][0] === idx[i][0]) j++;
      const avg = 0.5 * (i + j) + 1;
      for (let k = i; k <= j; k++) r[idx[k][1]] = avg;
      i = j + 1;
    }}
    return r;
  }}
  function pearson(x, y) {{
    const n = x.length;
    if (n < 3) return NaN;
    const mx = x.reduce((a,b)=>a+b,0)/n, my = y.reduce((a,b)=>a+b,0)/n;
    let num=0, dx=0, dy=0;
    for (let i=0;i<n;i++) {{ const a=x[i]-mx, b=y[i]-my; num+=a*b; dx+=a*a; dy+=b*b; }}
    return (dx>0 && dy>0) ? num / Math.sqrt(dx*dy) : 0;
  }}
  function spearman(x, y) {{ return pearson(rankdata(x), rankdata(y)); }}
  function partialSpearman1(x, y, z) {{
    const rx = rankdata(x), ry = rankdata(y), rz = rankdata(z);
    const rxy = pearson(rx, ry), rxz = pearson(rx, rz), ryz = pearson(ry, rz);
    const den = Math.sqrt(Math.max(1e-12, (1 - rxz*rxz) * (1 - ryz*ryz)));
    return (rxy - rxz * ryz) / den;
  }}
  function logGamma(z) {{
    const g = 7, p = [0.99999999999980993, 676.5203681218851, -1259.1392167224028,
      771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012,
      9.9843695780195716e-6, 1.5056327351493116e-7];
    if (z < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - logGamma(1 - z);
    z -= 1; let x = p[0];
    for (let i = 1; i < g + 2; i++) x += p[i] / (z + i);
    const t = z + g + 0.5;
    return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
  }}
  function betacf(a, b, x) {{
    const MAXIT = 200, EPS = 3e-12, FPMIN = 1e-30;
    const qab = a + b, qap = a + 1, qam = a - 1;
    let c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d; let h = d;
    for (let m = 1; m <= MAXIT; m++) {{
      const m2 = 2 * m;
      let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; const del = d * c; h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }}
    return h;
  }}
  function betainc(a, b, x) {{
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(logGamma(a + b) - logGamma(a) - logGamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
    return 1 - bt * betacf(b, a, 1 - x) / b;
  }}
  function studentTP(r, df) {{
    if (isNaN(r) || df <= 0) return NaN;
    if (Math.abs(r) >= 1) return 0;
    const t2 = (r * r * df) / Math.max(1e-15, 1 - r * r);
    return betainc(0.5 * df, 0.5, df / (df + t2));
  }}

  function renderScatter() {{
    const scXEl = document.getElementById("scX");
    const scYEl = document.getElementById("scY");
    const scSubEl = document.getElementById("scSub");
    const xk = scXEl.value, yk = scYEl.value, sub = scSubEl.value;
    const pts = WB_DATA.residues.filter(r => {{
      if (r.pos < 2) return false;
      if (sub === "surf34" && !r.is_conserved_surf) return false;
      if (sub === "surf30" && (!r.is_conserved_surf || r.ddg == null)) return false;
      if (sub === "core" && !(r.rsa != null && r.rsa < 0.20)) return false;
      return r[xk] != null && r[yk] != null;
    }});
    const xs = pts.map(p => p[xk]), ys = pts.map(p => p[yk]), rsas = pts.map(p => p.rsa);
    const rRaw = spearman(xs, ys);
    const rPart = (xk !== "rsa") ? partialSpearman1(xs, ys, rsas) : rRaw;
    const dfPart = (xk !== "rsa") ? (pts.length - 3) : (pts.length - 2);
    const pPart = studentTP(rPart, dfPart);
    document.getElementById("scatterStats").textContent = xk !== "rsa"
      ? `n=${{pts.length}} \u00b7 r=${{fmtNum(rRaw,3,true)}} \u00b7 |RSA=${{fmtNum(rPart,3,true)}} (p=${{fmtP(pPart)}}, df=${{dfPart}})`
      : `n=${{pts.length}} \u00b7 r=${{fmtNum(rRaw,3,true)}} (p=${{fmtP(pPart)}}, df=${{dfPart}})`;

    const W = 500, H = 316, ml = 50, mr = 18, mt = 14, mb = 40;
    const xmin = Math.min(...xs), xmax = Math.max(...xs);
    const ymin = Math.min(...ys), ymax = Math.max(...ys);
    const xpad = (xmax - xmin || 1) * 0.08, ypad = (ymax - ymin || 1) * 0.10;
    const x0 = xmin - xpad, x1 = xmax + xpad, y0 = ymin - ypad, y1 = ymax + ypad;
    const sx = (v) => ml + (v - x0) / (x1 - x0) * (W - ml - mr);
    const sy = (v) => H - mb - (v - y0) / (y1 - y0) * (H - mt - mb);

    const mx = xs.reduce((a,b)=>a+b,0)/xs.length, my = ys.reduce((a,b)=>a+b,0)/ys.length;
    let sxx=0, sxy=0;
    for (let i=0;i<xs.length;i++) {{ sxx += (xs[i]-mx)**2; sxy += (xs[i]-mx)*(ys[i]-my); }}
    const slope = sxx > 0 ? sxy / sxx : 0, intercept = my - slope * mx;
    const ty0 = Math.max(y0, Math.min(y1, slope * x0 + intercept));
    const ty1 = Math.max(y0, Math.min(y1, slope * x1 + intercept));

    let ticks = "";
    for (let i = 0; i <= 4; i++) {{
      const xv = x0 + (x1 - x0) * i / 4;
      const px = sx(xv);
      ticks += `<line x1="${{px}}" y1="${{H-mb}}" x2="${{px}}" y2="${{H-mb+4}}" stroke="#555c65" stroke-width="0.9"/><text x="${{px}}" y="${{H-mb+16}}" text-anchor="middle" font-size="10.2" font-family="var(--mono)" fill="#555c65">${{xv.toFixed(2)}}</text>`;
      const yv = y0 + (y1 - y0) * i / 4;
      const py = sy(yv);
      ticks += `<line x1="${{ml}}" y1="${{py}}" x2="${{W-mr}}" y2="${{py}}" stroke="#eff1f3" stroke-width="0.8"/><line x1="${{ml-4}}" y1="${{py}}" x2="${{ml}}" y2="${{py}}" stroke="#555c65" stroke-width="0.9"/><text x="${{ml-7}}" y="${{py+3.5}}" text-anchor="end" font-size="10.2" font-family="var(--mono)" fill="#555c65">${{yv.toFixed(2)}}</text>`;
    }}

    const dotMap = {{ "Tier 1":"#0a8a76", "Tier 2":"#c85228", "Tier 3":"#4c5b8c", "Core":"#757d86", "Poly8":"#8a4b08", "Met1":"#9ca3af" }};
    const placedLabels = [];
    function placeLabel(cx, cy, text, isSel, col) {{
      const candidates = [
        [cx + 6, cy - 6, "start"],
        [cx + 6, cy + 12, "start"],
        [cx - 6, cy - 6, "end"],
        [cx - 6, cy + 12, "end"],
        [cx + 6, cy - 17, "start"],
        [cx - 6, cy - 17, "end"]
      ];
      const w = text.length * 6.5;
      let chosen = candidates[0];
      for (const cand of candidates) {{
        const lx = cand[2] === "end" ? cand[0] - w : cand[0];
        const ly = cand[1] - 9;
        if (lx < ml + 2 || lx + w > W - mr - 2 || ly < mt + 2 || ly + 11 > H - mb - 2) continue;
        const hit = placedLabels.some(b => !(lx + w + 3 < b.x || lx > b.x + b.w + 3 || ly + 11 < b.y || ly > b.y + 11));
        if (!hit) {{ chosen = cand; break; }}
      }}
      const fx = chosen[2] === "end" ? chosen[0] - w : chosen[0];
      placedLabels.push({{ x: fx, y: chosen[1] - 9, w }});
      return `<text x="${{chosen[0].toFixed(1)}}" y="${{chosen[1].toFixed(1)}}" text-anchor="${{chosen[2]}}" font-size="10.2" font-family="var(--mono)" font-weight="${{isSel?700:600}}" fill="${{isSel?'#111315':col}}">${{text}}</text>`;
    }}
    const circleMarks = [];
    const labelMarks = [];
    pts.forEach(p => {{
      const cx = sx(p[xk]), cy = sy(p[yk]);
      const isSel = p.pos === state.selectedPos;
      const col = dotMap[p.tier] || "#4c5b8c";
      circleMarks.push(`<circle class="sc-pt" data-pos="${{p.pos}}" cx="${{cx.toFixed(1)}}" cy="${{cy.toFixed(1)}}" r="${{isSel?6.5:4.6}}" fill="${{col}}" fill-opacity="0.88" stroke="${{isSel?'#111315':'#ffffff'}}" stroke-width="${{isSel?1.8:0.9}}" style="cursor:pointer"/>`);
      if (isSel || [32,48,49,54,74,8,42].includes(p.pos)) {{
        labelMarks.push(placeLabel(cx, cy, `${{p.wt}}${{p.pos}}`, isSel, col));
      }}
    }});
    const circles = circleMarks.join("") + labelMarks.join("");

    const xLabel = scXEl.selectedOptions[0].textContent.replace("X: ","");
    const yLabel = scYEl.selectedOptions[0].textContent.replace("Y: ","");
    const scatterBox = document.getElementById("scatterBox");
    scatterBox.innerHTML = `<svg viewBox="0 0 ${{W}} ${{H}}" style="width:100%;display:block">
      ${{ticks}}
      <line x1="${{ml}}" y1="${{mt}}" x2="${{ml}}" y2="${{H-mb}}" stroke="#141619" stroke-width="1"/>
      <line x1="${{ml}}" y1="${{H-mb}}" x2="${{W-mr}}" y2="${{H-mb}}" stroke="#141619" stroke-width="1"/>
      <line x1="${{sx(x0)}}" y1="${{sy(ty0)}}" x2="${{sx(x1)}}" y2="${{sy(ty1)}}" stroke="#8c949e" stroke-width="1.1" stroke-dasharray="4,4"/>
      <text x="${{(ml+W-mr)/2}}" y="${{H-6}}" text-anchor="middle" font-size="11.2" font-weight="600" fill="#111315">${{esc(xLabel)}}</text>
      <text x="14" y="${{(mt+H-mb)/2}}" text-anchor="middle" font-size="11.2" font-weight="600" fill="#111315" transform="rotate(-90 14 ${{(mt+H-mb)/2}})">${{esc(yLabel)}}</text>
      ${{circles}}
    </svg>`;

    const tip = document.getElementById("svgTip");
    scatterBox.querySelectorAll(".sc-pt").forEach(c => {{
      const r = WB_DATA.residues[Number(c.dataset.pos) - 1];
      c.addEventListener("mouseenter", () => {{
        tip.style.display = "block";
        tip.innerHTML = `<strong>${{r.wt}}${{r.pos}}</strong> (${{r.tier}} &middot; ${{r.iface}})<br>
          ${{esc(xLabel)}}: <span class="mono">${{fmtNum(r[xk],3)}}</span><br>
          ${{esc(yLabel)}}: <span class="mono">${{fmtNum(r[yk],3)}}</span><br>
          RSA=${{fmtNum(r.rsa,2)}} &middot; &Delta;&Delta;G=${{fmtNum(r.ddg,2,true)}}`;
      }});
      c.addEventListener("mousemove", (ev) => {{
        tip.style.left = (ev.clientX + 14) + "px";
        tip.style.top = (ev.clientY - 12) + "px";
      }});
      c.addEventListener("mouseleave", () => {{ tip.style.display = "none"; }});
      c.addEventListener("click", () => {{
        state.selectedPos = r.pos;
        saveState();
        renderResidueStrip();
        renderInspector(r.pos);
        renderScatter();
      }});
    }});
  }}
  ["scX","scY","scSub"].forEach(id => document.getElementById(id).addEventListener("change", renderScatter));

  function erfc(x) {{
    const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
    const ans = t * Math.exp(-z*z - 1.26551223 + t*(1.00002368 + t*(0.37409196 + t*(0.09678418 + t*(-0.18628806 + t*(0.27886807 + t*(-1.13520398 + t*(1.48851587 + t*(-0.82215223 + t*0.17087277)))))))));
    return x >= 0 ? ans : 2 - ans;
  }}
  function mwuP(a, b) {{
    if (!a.length || !b.length) return NaN;
    const all = a.concat(b);
    const r = rankdata(all);
    const n1 = a.length, n2 = b.length, N = n1 + n2;
    let r1 = 0; for (let i = 0; i < n1; i++) r1 += r[i];
    const u1 = r1 - n1 * (n1 + 1) / 2;
    const mu = n1 * n2 / 2;
    const counts = {{}}; all.forEach(v => {{ counts[v] = (counts[v] || 0) + 1; }});
    let tieSum = 0; Object.values(counts).forEach(t => {{ if (t > 1) tieSum += t * (t*t - 1); }});
    const sigma = Math.sqrt(n1 * n2 / 12 * ((N + 1) - tieSum / (N * (N - 1))));
    if (sigma === 0) return 1.0;
    const z = (Math.abs(u1 - mu) - 0.5) / sigma;
    return Math.min(1, erfc(Math.max(0, z) / Math.SQRT2));
  }}

  function renderTierSweep() {{
    const dCut = Number(document.getElementById("cutDmso").value);
    const sCut = Number(document.getElementById("cutStress").value);
    document.getElementById("lblDmso").textContent = dCut.toFixed(2);
    document.getElementById("lblStress").textContent = sCut.toFixed(2);
    const surf34 = WB_DATA.residues.filter(r => r.is_conserved_surf);
    const t1 = surf34.filter(r => r.mavor_dmso >= dCut && r.mavor_min_stress >= sCut);
    const t2 = surf34.filter(r => r.mavor_dmso >= dCut && r.mavor_min_stress < sCut);
    const t3 = surf34.filter(r => r.mavor_dmso < dCut);
    const mean = (arr, k) => arr.length ? (arr.reduce((s,x)=>s+x[k],0)/arr.length) : 0;
    const p4 = mwuP(t2.map(x=>x.h4), t3.map(x=>x.h4));
    const p4ny = mwuP(t2.map(x=>x.h4_ny), t3.map(x=>x.h4_ny));
    const p5 = mwuP(t2.map(x=>x.h5), t3.map(x=>x.h5));
    const t2Names = t2.map(x => `${{x.wt}}${{x.pos}}`).join(", ") || "none";
    document.getElementById("tierLiveOut").innerHTML = `
      <div><strong>Partition sizes:</strong> Tier 1 = <code>${{t1.length}}</code> &middot; <strong style="color:var(--vermilion-dark)">Tier 2 = <code>${{t2.length}}</code></strong> (${{t2Names}}) &middot; Tier 3 = <code>${{t3.length}}</code></div>
      <div style="margin-top:6px"><strong>Pure GG+ 4-Fam (hits4):</strong> T1 <code>${{mean(t1,"h4").toFixed(2)}}</code> &middot; <strong style="color:var(--vermilion-dark)">T2 <code>${{mean(t2,"h4").toFixed(2)}}</code></strong> vs T3 <code>${{mean(t3,"h4").toFixed(2)}}</code> &middot; MW <strong>p = ${{fmtP(p4)}}</strong></div>
      <div style="margin-top:4px"><strong>no-Yasminevirus (A0A5K0UAC6 excl.):</strong> T1 <code>${{mean(t1,"h4_ny").toFixed(2)}}</code> &middot; <strong>T2 <code>${{mean(t2,"h4_ny").toFixed(2)}}</code></strong> vs T3 <code>${{mean(t3,"h4_ny").toFixed(2)}}</code> &middot; MW <strong>p = ${{fmtP(p4ny)}}</strong></div>
      <div style="margin-top:4px"><strong>Collapsed 5-Fam:</strong> T1 <code>${{mean(t1,"h5").toFixed(2)}}</code> &middot; <strong>T2 <code>${{mean(t2,"h5").toFixed(2)}}</code></strong> vs T3 <code>${{mean(t3,"h5").toFixed(2)}}</code> &middot; MW <strong>p = ${{fmtP(p5)}}</strong></div>
    `;
  }}
  ["cutDmso","cutStress"].forEach(id => document.getElementById(id).addEventListener("input", renderTierSweep));
  document.getElementById("tierReset").addEventListener("click", () => {{
    document.getElementById("cutDmso").value = -0.15;
    document.getElementById("cutStress").value = -0.22;
    renderTierSweep();
  }});

  // ==================== TAB 3: PUBLICATION FIGURES & 3D PYMOL ====================
  const PUB_FIGS = [
    {{ id:"fig1", num:"Figure 1.", title:"Pan-Virome Bifurcation, Parallel R54K Convergence & Experimental USP2\u2013AcMNPV 3D Structure (9WG9).",
       file:"figures/fig1_panvirome_landscape_and_r54k.{{png,svg}}",
       cap:"Pan-virome bifurcation of GG+ conjugators vs convergent conjugation-incompetent \u0394GG effectors (33/33 Marseilleviridae ML \u03c9=0.047; 16 distinct Mimiviridae ML \u03c9=0.019, 3/10 core share; 3rd family Mesomimiviridae FloV-SA2; Pestivirus Q65815 G76S cleavage variant; 5 singletons omitted out of N=151 core) and Pandoraviridae G76D fusions (a); R54K convergence across \u2265 6 origins in 5 families (19/143 = 13.3% non-Pandora) with AT-bias refutation (\u03b1-Bac GC3 43.4% vs 42.1%, 10/10 AAA, MW p=0.759; \u0394\u0394G=+0.25 kcal/mol) (b); 2.10 \u00c5 crystal structure PDB 9WG9 showing K54 projecting 9.13 \u00c5 clear of USP2 (c); and 76-site divergence across four regimes (dark P19/A28/S57 in Marseilleviridae reflect 100% identity to A. castellanii host Ub) (d)." }},
    {{ id:"fig2", num:"Figure 2.", title:"Selective Relaxation of Mavor 2016 Stress-Dependent Surface Constraint (Independent of Folding \u0394\u0394G).",
       file:"figures/fig2_relaxed_stress_surface_constraint.{{png,svg}}",
       cap:"Mavor 2016 stress-pleiotropy tier test on 34 strictly conserved eukaryotic surface sites showing Tier 2 relaxation under both full GG+ 4-fam (hits4 p=0.0002, 13/13 cutoffs) and no-Yasminevirus (A0A5K0UAC6 removed: 0.67 vs 0.00, p=0.0028; 3/6 sites D32/G35/A46) (a); Tsuboyama 2023 1UBQ \u0394\u0394G dissociation on consistent hits4 using exact df = n \u2212 2 \u2212 k (\u0394\u0394G|RSA r=\u22120.065, p=0.736 n.s.; |RSA+\u0394\u0394G Roscoe Growth r=+0.740, p=6.89\u00d710\u207b\u2076; Mavor DMSO r=+0.710, p=2.32\u00d710\u207b\u2075; no-Yasmine r=+0.565, p=1.74\u00d710\u207b\u00b3) (b); 3-regime partial Spearman |RSA heatmap across 7 DMS landscapes (c); and mutant-level core stability compliance across all 8 viral clades incl. Pandoraviridae G76D and Mimiviridae GG+ (d)." }},
    {{ id:"fig3", num:"Figure 3.", title:"Centerpiece 3D Atomic Architecture & Exact Parametric Codon-Model LRTs of Marseilleviridae \u0394GG Effectors.",
       file:"figures/fig3_dgg_decoy_3d_structure_and_selection.{{png,svg}}",
       cap:"Ray-traced PyMOL 3D views of Tunisvirus V9SDB1 UBD14_bio interface (0N/89S, excl. Q49S) (a), rotated 180\u00b0 relaxed E1-exclusive face (ML \u03c9=0.085) (b), all 7 conserved lysines docked clash-free onto human Rpn13 5V1Y with 0 crossing leaders (0.43 \u00c5 RMSD, 0 clashes) (c), and E1 adenylation channel 4II3 (2.90 \u00c5) showing R74* stopping 8.56 \u00c5 short of ATP \u03b1-P (G76.O 3.12 \u00c5 / G76.C 3.67 \u00c5) and Q49S truncating Q49 (altering Ile901 pocket & DUB H-bonds) (d); exact IQ-TREE MG+FQ codon-model LRTs across 24 CDS incl. both non-interface controls (UBD15_bio vs NonIfSurf p=0.134 n.s.; E1excl8 vs NonIfSurf p=0.034) and Lys7 vs E1nonLys6 (excl. K11/K33) p=5.9\u00d710\u207b\u2077 (e); and matched-coordinate 7-lysine N\u03b6 SASA on 5V1Y Ub alone vs. docked to Rpn13 (f)." }},
    {{ id:"fig4", num:"Figure 4.", title:"Experimental RNA-seq, Convergent Virion Proteomics, Regulatory Synteny & Live UniProt InterPro Repertoire.",
       file:"figures/fig4_dgg_expression_synteny_and_genomics.{{png,svg}}",
       cap:"Time-course RNA-seq for Marseillevirus T19 MAR_ORF247 (Late, #58/457, 5.5\u00d7 cumul. med.; Rodrigues 2020) and Megavirus chilensis mchi_501 (top 1% #11/1,134, 80\u00d7 cumul. med.; Bessenay 2024) (a); Melbournevirus virion copy numbers (MEL_221c 12.29\u00b17.48 copies + AF3-validated core DUB MEL_206 26.2\u00b16.3 copies + replicate-level XL-MS host GTPase L8H730 26.0\u00b111.6 copies [1/3 reps]; 0/94 host Ub; M\u00fchlberg 2026) plus 4-study LC-MS/MS replication including Ac-Ser2 and CroV negative control (b); conserved 33/33 Marseilleviridae (13/14 genomes with MEL_206) & deduplicated 16/16 Mimiviridae (14 CDS, 15\u201319 bp hairpins, PZ157489.1 re-anchored to canonical ATG) regulatory syntax with N-terminal protein Ac-Ser2 PTM callout off the DNA track (c); and live UniProt InterPro Ub-pathway repertoire read programmatically from giant_virus_ub_machinery_verified.csv (d)." }}
  ];

  document.getElementById("pubFigList").innerHTML = PUB_FIGS.map(f => `
    <figure class="journal-figure">
      <div class="fig-plate" data-zoom="${{f.id}}" data-zcap="${{esc(f.num + ' ' + f.title)}}">
        <img src="${{WB_IMAGES[f.id]}}" alt="${{esc(f.num + ' ' + f.title)}}" />
      </div>
      <figcaption class="fig-caption">
        <span class="fig-num">${{esc(f.num)}} ${{esc(f.title)}}</span>
        ${{esc(f.cap)}}
        <span class="fig-src">[${{f.file}}]</span>
      </figcaption>
    </figure>
  `).join("");

  const PYMOL_VIEWS = [
    ["view_a1", "View A1 \u2014 Conserved UBD/Rpn13 Interface", "view_a_two_face_decoy.pse (330 KB) \u00b7 0N/89S bio-clean"],
    ["view_a2", "View A2 \u2014 Relaxed E1-Exclusive Face", "view_a_two_face_decoy.pse \u00b7 Rotated 180\u00b0 (ML \u03c9=0.085)"],
    ["view_b",  "View B \u2014 7 Lysines on Human Rpn13 (5V1Y)", "view_b_seven_lysines_rpn13.pse (440 KB) \u00b7 0.43 \u00c5 RMSD"],
    ["view_c",  "View C \u2014 E1 Channel (4II3, 2.90 \u00c5)", "view_c_e1_channel_q49s_dgg.pse (577 KB) \u00b7 8.56 \u00c5 reach loss"],
    ["view_d",  "View D \u2014 AcMNPV R54K + USP2 (9WG9)", "view_d_acMNPV_r54k_usp2.pse (863 KB) \u00b7 K54 9.13 \u00c5 clear"]
  ];
  document.getElementById("cmpA1").src = WB_IMAGES.view_a1;
  document.getElementById("cmpA2").src = WB_IMAGES.view_a2;
  document.getElementById("cmpBtn").addEventListener("click", () => {{
    const box = document.getElementById("compareBox");
    const open = box.style.display !== "block";
    box.style.display = open ? "block" : "none";
    document.getElementById("cmpBtn").classList.toggle("active", open);
  }});
  document.getElementById("pymolGrid").innerHTML = PYMOL_VIEWS.map(([id, t, sub]) => `
    <div class="pymol-item">
      <div class="fig-plate" data-zoom="${{id}}" data-zcap="${{esc(t + ' \u2014 ' + sub)}}">
        <img src="${{WB_IMAGES[id]}}" alt="${{esc(t)}}" />
      </div>
      <div class="pymol-title">${{esc(t)}}</div>
      <div class="pymol-sub">${{esc(sub)}}</div>
    </div>`).join("");

  // Lightbox wiring
  const lb = document.getElementById("lightbox");
  const lbImg = document.getElementById("lbImg");
  const lbCap = document.getElementById("lbCap");
  $$("[data-zoom]").forEach(el => el.addEventListener("click", () => {{
    lbImg.src = WB_IMAGES[el.dataset.zoom];
    lbCap.textContent = el.dataset.zcap || "";
    lb.classList.add("open");
  }}));
  function closeLb() {{ lb.classList.remove("open"); }}
  document.getElementById("lbClose").addEventListener("click", closeLb);
  lb.addEventListener("click", (e) => {{ if (e.target === lb) closeLb(); }});
  document.addEventListener("keydown", (e) => {{
    if (e.key === "Escape") {{
      closeLb();
      closeNotes();
    }}
  }});

  // ==================== TAB 4: OMICS, GENOMICS & LRTS ====================
  function renderRnaChart(which) {{
    document.getElementById("rnaBtnMars").classList.toggle("active", which === "mars");
    document.getElementById("rnaBtnMega").classList.toggle("active", which === "mega");
    const W = 520, H = 250, ml = 50, mr = 16, mt = 14, mb = 36;
    let tps, s1, s2, med, n1, n2, n3, ymax, meta;
    if (which === "mars") {{
      const d = WB_DATA.omics.marseille_rnaseq;
      tps = d.tps; s1 = d.mar_247; s2 = d.mar_230; med = d.median;
      n1 = "MAR_ORF247 (\u0394GG, #58/457)"; n2 = "MAR_ORF230 (DUB, #145)"; n3 = "Viral median (457 ORFs)";
      ymax = 10500;
      meta = "<strong>Rodrigues et al. (2020) ERP117375:</strong> <code>MAR_ORF247</code> (&Delta;GG) is a <strong>Late</strong> gene ranked <strong>#58/457 (87.5th pct)</strong>, cumulative <strong>38,761.5 TPM (5.51&times; median)</strong>, peaking at 10 h (9,088.4 TPM) alongside core DUB <code>MAR_ORF230</code> (while 7/9 F-box genes are Early).";
    }} else {{
      const d = WB_DATA.omics.megavirus_rnaseq;
      tps = d.tps; s1 = d.mchi_501; s2 = d.mchi_420; med = tps.map(() => d.median_per_tp);
      n1 = "mchi_501 (\u0394GG, #11/1,134)"; n2 = "mchi_420 (viral E2, #223)"; n3 = "Viral median (~106/tp)";
      ymax = 20500;
      meta = "<strong>Bessenay et al. (2024) PMC11464507:</strong> <code>mchi_501</code> (== <code>mg507</code> &Delta;GG) ranks <strong>#11/1,134 (99.12th pct &mdash; top 1% of genome)</strong>, cumulative <strong>51,021.7 TPM (80.0&times; median)</strong>, rising rapidly at 30 min pi (4,934.5 TPM) and peaking at T2 (18,103.0 TPM) alongside host UPS upregulation (p = 9.3&times;10<sup>&minus;4</sup>).";
    }}
    document.getElementById("rnaLegend").innerHTML = `
      <span class="chart-leg-item"><span class="chart-leg-line" style="background:#c85228;height:2.5px"></span><strong style="color:#923614">${{esc(n1)}}</strong></span>
      <span class="chart-leg-item"><span class="chart-leg-line" style="background:#0a8a76"></span><span style="color:#065e50">${{esc(n2)}}</span></span>
      <span class="chart-leg-item"><span class="chart-leg-line" style="border-top:1.5px dashed #767e88;background:none;height:0"></span><span style="color:#555c65">${{esc(n3)}}</span></span>
    `;
    const sx = (i) => ml + (i / (tps.length - 1)) * (W - ml - mr);
    const sy = (v) => H - mb - (v / ymax) * (H - mt - mb);
    const pathOf = (arr) => arr.map((v, i) => `${{i===0?"M":"L"}}${{sx(i).toFixed(1)}},${{sy(v).toFixed(1)}}`).join(" ");
    let grid = "";
    for (let i = 0; i <= 4; i++) {{
      const v = ymax * i / 4, y = sy(v);
      grid += `<line x1="${{ml}}" y1="${{y}}" x2="${{W-mr}}" y2="${{y}}" stroke="#eff1f3"/><text x="${{ml-7}}" y="${{y+3.5}}" text-anchor="end" font-size="10.2" font-family="var(--mono)" fill="#555c65">${{(v/1000).toFixed(1)}}k</text>`;
    }}
    const xticks = tps.map((t, i) => `<text x="${{sx(i)}}" y="${{H-mb+16}}" text-anchor="middle" font-size="10" font-family="var(--mono)" fill="#555c65">${{t}}</text>`).join("");
    const dots1 = s1.map((v, i) => `<circle class="rna-pt" data-lbl="${{esc(n1)}} @ ${{tps[i]}}: ${{v.toLocaleString()}} TPM" cx="${{sx(i).toFixed(1)}}" cy="${{sy(v).toFixed(1)}}" r="4" fill="#c85228" stroke="#ffffff" stroke-width="1.1" style="cursor:pointer"/>`).join("");
    const dots2 = s2.map((v, i) => `<circle class="rna-pt" data-lbl="${{esc(n2)}} @ ${{tps[i]}}: ${{v.toLocaleString()}} TPM" cx="${{sx(i).toFixed(1)}}" cy="${{sy(v).toFixed(1)}}" r="3.4" fill="#0a8a76" stroke="#ffffff" stroke-width="0.9" style="cursor:pointer"/>`).join("");
    const rnaBox = document.getElementById("rnaSvgBox");
    rnaBox.innerHTML = `<svg viewBox="0 0 ${{W}} ${{H}}" style="width:100%;display:block">
      ${{grid}}
      <line x1="${{ml}}" y1="${{mt}}" x2="${{ml}}" y2="${{H-mb}}" stroke="#141619" stroke-width="1"/>
      <line x1="${{ml}}" y1="${{H-mb}}" x2="${{W-mr}}" y2="${{H-mb}}" stroke="#141619" stroke-width="1"/>
      <path d="${{pathOf(med)}}" fill="none" stroke="#767e88" stroke-width="1.3" stroke-dasharray="4,4"/>
      <path d="${{pathOf(s2)}}" fill="none" stroke="#0a8a76" stroke-width="1.8"/>
      <path d="${{pathOf(s1)}}" fill="none" stroke="#c85228" stroke-width="2.3"/>
      ${{dots2}}${{dots1}}${{xticks}}
    </svg>`;
    document.getElementById("rnaMeta").innerHTML = meta;
    const tip = document.getElementById("svgTip");
    rnaBox.querySelectorAll(".rna-pt").forEach(pt => {{
      pt.addEventListener("mouseenter", () => {{ tip.style.display = "block"; tip.textContent = pt.dataset.lbl; }});
      pt.addEventListener("mousemove", (ev) => {{ tip.style.left = (ev.clientX + 12) + "px"; tip.style.top = (ev.clientY - 10) + "px"; }});
      pt.addEventListener("mouseleave", () => {{ tip.style.display = "none"; }});
    }});
  }}
  document.getElementById("rnaBtnMars").addEventListener("click", () => renderRnaChart("mars"));
  document.getElementById("rnaBtnMega").addEventListener("click", () => renderRnaChart("mega"));

  document.getElementById("lrtTable").querySelector("tbody").innerHTML = WB_DATA.lrts.map(r => {{
    const cls = r.highlight ? ' class="row-tint"' : '';
    return `<tr${{cls}}>
      <td class="mono" style="font-size:11.3px;font-weight:600;color:var(--ink)">${{esc(r.test)}}</td>
      <td class="mono">${{esc(r.model)}}</td>
      <td>${{esc(r.p1)}}</td><td class="mono">${{esc(r.w1)}}</td>
      <td>${{esc(r.p2)}}</td><td class="mono">${{esc(r.w2)}}</td>
      <td class="mono" style="white-space:nowrap">${{r.lrt}} (${{r.df}})</td>
      <td class="mono" style="font-weight:700;color:var(--ink);white-space:nowrap">${{fmtP(r.p)}}</td>
      <td style="font-size:12px;color:var(--ink-3)">${{esc(r.note)}}</td>
    </tr>`;
  }}).join("");

  let genSort = {{ key: "family", asc: true }};
  function renderGenomes() {{
    const gf = document.getElementById("genFilter").value;
    const q = document.getElementById("genSearch").value.trim().toLowerCase();
    let rows = WB_DATA.genomes.filter(g => {{
      if (gf === "Marseilleviridae" && !g.family.startsWith("Marseilleviridae")) return false;
      else if (gf === "\u0394G76" && g.archetype !== "\u0394G76") return false;
      else if (gf !== "ALL" && gf !== "Marseilleviridae" && gf !== "\u0394G76" && g.family !== gf) return false;
      if (q) {{
        const hay = `${{g.family}} ${{g.organism}} ${{g.acc}} ${{g.archetype}} ${{g.stop}} ${{g.promoter}} ${{g.aa49}} ${{g.note}}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }}
      return true;
    }});
    rows.sort((a, b) => {{
      const va = a[genSort.key], vb = b[genSort.key];
      const cmp = (typeof va === "number") ? (va - vb) : String(va).localeCompare(String(vb));
      return genSort.asc ? cmp : -cmp;
    }});
    $$("#genTable th.sortable").forEach(th => {{
      const active = th.dataset.sort === genSort.key;
      th.classList.toggle("sorted", active);
      const ind = th.querySelector(".sort-ind");
      if (ind) ind.textContent = active ? (genSort.asc ? " \u2191" : " \u2193") : "";
    }});
    document.getElementById("genTable").querySelector("tbody").innerHTML = rows.map(g => {{
      const archCls = g.archetype === "\u0394GG" ? "tag-dgg" : (g.archetype === "\u0394G76" ? "tag-dg76" : "tag-g76d");
      const q49hl = g.aa49 === "S" ? '<span class="tag-dgg">S (Q49S)</span>' : esc(g.aa49);
      return `<tr>
        <td>${{esc(g.family)}}</td>
        <td><strong style="color:var(--ink)">${{esc(g.organism)}}</strong></td>
        <td class="mono" style="font-size:11.3px">${{esc(g.acc)}}</td>
        <td><span class="${{archCls}}">${{esc(g.archetype)}}</span></td>
        <td class="mono">${{g.aa_len}}</td>
        <td class="mono">${{esc(g.stop)}}</td>
        <td class="mono">${{esc(g.vestigial_gg)}}</td>
        <td class="mono" style="font-size:11.2px">${{esc(g.promoter)}}</td>
        <td class="mono">${{esc(g.hairpin)}}</td>
        <td class="mono">${{q49hl}}</td>
        <td class="mono" style="font-size:11.2px">${{esc(g.dub_dist)}}</td>
        <td style="font-size:11.8px;color:var(--ink-3)">${{esc(g.note)}}</td>
      </tr>`;
    }}).join("");
    document.getElementById("genCount").textContent = `Showing ${{rows.length}} of ${{WB_DATA.genomes.length}} curated giant-virus loci.`;
  }}
  document.getElementById("genFilter").addEventListener("change", renderGenomes);
  document.getElementById("genSearch").addEventListener("input", renderGenomes);
  $$("#genTable th.sortable").forEach(th => th.addEventListener("click", () => {{
    const k = th.dataset.sort;
    genSort = (genSort.key === k) ? {{ key: k, asc: !genSort.asc }} : {{ key: k, asc: true }};
    renderGenomes();
  }}));

  // ==================== TAB 5: QC AUDIT & PRIOR ART ====================
  let qcFilter = "ALL";
  function renderQC() {{
    const q = document.getElementById("qcSearch").value.trim().toLowerCase();
    const rows = WB_DATA.qc_rows.filter(([num, title, flag, res, st]) => {{
      if (qcFilter !== "ALL" && st !== qcFilter) return false;
      if (q && !`${{title}} ${{flag}} ${{res}}`.toLowerCase().includes(q)) return false;
      return true;
    }});
    document.getElementById("qcList").innerHTML = rows.map(([num, title, flag, res, st]) => `
      <div class="qc-row">
        <div class="qc-row-head">
          <div class="qc-row-title"><span class="qc-num">${{String(num).padStart(2, "0")}}.</span>${{esc(title)}}</div>
          <span class="tag-sc ${{st === 'Resolved' ? 'tag-resolved' : 'tag-caveat'}}">${{esc(st)}}</span>
        </div>
        <div class="qc-row-body">
          <div><strong>Initial Flag:</strong> ${{esc(flag)}}</div>
          <div><strong>Resolution:</strong> ${{esc(res)}}</div>
        </div>
      </div>`).join("") || `<div style="color:var(--ink-3);padding:16px 0">No matching QC checks.</div>`;
  }}
  $$(".qc-fbtn").forEach(b => b.addEventListener("click", () => {{
    qcFilter = b.dataset.qcf;
    $$(".qc-fbtn").forEach(x => x.classList.toggle("active", x === b));
    renderQC();
  }}));
  document.getElementById("qcSearch").addEventListener("input", renderQC);

  document.getElementById("retiredTable").querySelector("tbody").innerHTML = WB_DATA.retired_rows.map(([ret, loc]) =>
    `<tr><td class="strike">${{esc(ret)}}</td><td><strong style="color:var(--ink)">${{esc(loc)}}</strong></td></tr>`).join("");
  document.getElementById("priorTable").querySelector("tbody").innerHTML = WB_DATA.prior_art.map(([p, k, n]) =>
    `<tr><td><strong style="color:var(--ink)">${{esc(p)}}</strong></td><td style="color:var(--ink-3)">${{esc(k)}}</td><td>${{esc(n)}}</td></tr>`).join("");

  // ==================== TAB 6: EXPERIMENTAL TESTS ====================
  const WETLAB = [
    {{ title:"Test 1. In Vitro Competitive UBD/Rpn13 Binding-Inhibition (Decoy) & Internal-Lysine Polyubiquitin-Acceptor Assay",
       constructs:"Purified Marseilleviridae \u0394GG (Tunisvirus V9SDB1 Q49S or Noumeavirus NMV_210) vs. 4 targeted mutants: I44A (ablates UBD/Rpn13 binding), S49Q (restores E1/DUB contact), K0 (all 7 Lys \u2192 Arg; ablates chain acceptance while preserving the folded UBD-binding interface), and +GG75\u201376 (restores conjugation).",
       confirm:"WT \u0394GG binds host/human Rpn13 Pru & CUE/UIM at low-\u03bcM Kd (I44A abolishes), shows 0% Uba1 E1 charging (+GG75\u201376 rescues), Q49S lowers USP7/E1 affinity vs S49Q without harming Rpn13 binding, AND WT (but not K0) receives host poly-Ub chains on K63/K11/K33/K48 to competitively inhibit 26S proteasome clearance.",
       falsify:"WT \u0394GG fails to bind Rpn13/UBDs or fails to act as a cell-free poly-Ub acceptor (K0 indistinguishable from WT) \u2014 refuting Sub-Claim C." }},
    {{ title:"Test 2. In-Amoeba Genetic Knockout & Affinity-MS in Acanthamoeba castellanii",
       constructs:"Clean deletion (\u0394MAR_ORF247 or \u0394mg507 via giant-virus homologous recombination as in Alempic 2024) + N-terminal epitope-tagged knock-in (preserving terminal Arg74*).",
       confirm:"\u0394\u0394GG reduces viral burst size / fitness under host UPS stress; affinity-MS pulls down host Rpn13/UBDs/autophagy receptors (distinguishing host vs viral MEL_247/MEL_206 partners), and heavy-isotope or virus-unique di-Gly MS/MS confirms direct host ubiquitination on viral \u0394GG lysines in vivo.",
       falsify:"Zero fitness defect across UPS perturbations AND affinity-MS recovers strictly non-UBD/structural virion partners with zero viral-unique K-GG peptides." }},
    {{ title:"Test 3. Yeast Multi-Stress Competitive Fitness of Viral Tier-2 Surface Variants",
       constructs:"Canonical GG+ viral surface variants (D32E, R54K, Q40S, and composite Tier-2 viral chimera) expressed as sole ubiquitin in S. cerevisiae (EMPIRIC background) under baseline DMSO vs. Caffeine/DTT/HU/MG132.",
       confirm:"Baseline DMSO growth stays >95% WT and thermal stability (Tm) is unchanged or stabilized (D32E/R54K), while fitness collapses specifically under chemical stress.",
       falsify:"Tier-2 viral variants show uniform baseline toxicity or collapse due to thermodynamic unfolding rather than stress-specific interaction loss." }}
  ];
  document.getElementById("wetlabCards").innerHTML = WETLAB.map(t => `
    <div class="protocol-item">
      <h4 class="protocol-title">${{esc(t.title)}}</h4>
      <div class="protocol-field"><span class="protocol-k">Constructs &amp; Controls:</span> ${{esc(t.constructs)}}</div>
      <div class="protocol-field"><span class="protocol-k k-confirm">Confirms Conjecture If:</span> ${{esc(t.confirm)}}</div>
      <div class="protocol-field"><span class="protocol-k k-falsify">Falsifies Conjecture If:</span> ${{esc(t.falsify)}}</div>
    </div>`).join("");

  // ==================== TAB 7: VERIFIED BIBLIOGRAPHY (51) ====================
  const cats = Array.from(new Set(WB_DATA.refs.map(r => r.section)));
  const refCatEl = document.getElementById("refCat");
  cats.forEach(c => {{
    const opt = document.createElement("option");
    opt.value = c;
    opt.textContent = c;
    refCatEl.appendChild(opt);
  }});
  function renderRefs() {{
    const cat = refCatEl.value;
    const q = document.getElementById("refSearch").value.trim().toLowerCase();
    const rows = WB_DATA.refs.filter(r => {{
      if (cat !== "ALL" && r.section !== cat) return false;
      if (q && !`${{r.authors}} ${{r.year}} ${{r.title}} ${{r.journal}} ${{r.pmid}} ${{r.doi}} ${{r.note}}`.toLowerCase().includes(q)) return false;
      return true;
    }});
    document.getElementById("refTable").querySelector("tbody").innerHTML = rows.map(r => {{
      const pmidL = r.pmid
        ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${{r.pmid}}/" target="_blank" rel="noopener">PMID:${{r.pmid}}</a>`
        : `<span class="tag-sc" style="color:var(--indigo-dark)">RCSB PDB</span>`;
      const pmcL = r.pmcid ? ` &middot; <a href="https://pmc.ncbi.nlm.nih.gov/articles/${{r.pmcid}}/" target="_blank" rel="noopener">${{r.pmcid}}</a>` : "";
      const doiL = `<a href="https://doi.org/${{r.doi}}" target="_blank" rel="noopener">DOI</a>`;
      return `<tr>
        <td class="mono" style="color:var(--ink-faint)">${{r.idx}}</td>
        <td>
          <div><strong style="color:var(--ink)">${{esc(r.authors)}} (${{r.year}}).</strong> ${{esc(r.title)}}. <em>${{esc(r.journal)}}</em> ${{esc(r.cite_loc)}}.</div>
          <div style="font-size:12px;color:var(--ink-3);margin-top:2px">${{esc(r.note)}}</div>
        </td>
        <td class="mono" style="white-space:nowrap;font-size:11.4px">${{pmidL}}${{pmcL}}<br>${{doiL}} &middot; <span style="color:var(--teal-dark);font-weight:600">HTTP 200</span></td>
      </tr>`;
    }}).join("");
    document.getElementById("refCount").textContent = `Showing ${{rows.length}} of ${{WB_DATA.refs.length}} live-verified references.`;
  }}
  refCatEl.addEventListener("change", renderRefs);
  document.getElementById("refSearch").addEventListener("input", renderRefs);

  // ==================== INITIAL RENDER ====================
  updateConfidence();
  renderResidueStrip();
  renderInspector(state.selectedPos);
  renderScatter();
  renderTierSweep();
  renderRnaChart("mars");
  renderGenomes();
  renderQC();
  renderRefs();
  const initSlug = (location.hash || "").replace(/^#/, "").toLowerCase();
  if (SLUG_TO_TAB[initSlug]) activateTab(SLUG_TO_TAB[initSlug], false);
}})();
</script>
</body>
</html>
"""
    return html


def main():
    payload = build_payload()
    html = render_html(payload)
    OUT_HTML.parent.mkdir(parents=True, exist_ok=True)
    OUT_HTML.write_text(html, encoding="utf-8")
    sz_mb = OUT_HTML.stat().st_size / (1024 * 1024)
    print(f"Wrote standalone supplement: {OUT_HTML} ({sz_mb:.2f} MB)")
    print(f"  Embedded: {len(payload['residues'])} residues, {len(payload['genomes'])} genomes, "
          f"{len(payload['lrts'])} LRTs, {len(payload['refs'])} refs, {len(payload['images'])} PNG data URIs")


if __name__ == "__main__":
    main()
