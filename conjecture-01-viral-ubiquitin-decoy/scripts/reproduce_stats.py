#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "numpy",
#     "scipy",
# ]
# ///
"""End-to-end reproducible statistical verification for Conjecture #01.

Reads strictly from curated primary tables in `../data/` (zero hardcoded paths)
and independently recomputes and verifies every locked headline statistic in
`README.md` and `METHODS.md`.

Run via:
  uv run --with numpy --with scipy python3 conjecture-01-viral-ubiquitin-decoy/scripts/reproduce_stats.py
"""
import csv
import json
import math
from pathlib import Path
import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"


def partial_spearman(x, y, covs):
    """Exact rank-based partial Spearman correlation controlling for covariates (OLS residuals on ranks)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    rc = np.column_stack([np.ones(len(x))] + [stats.rankdata(np.asarray(c, dtype=float)) for c in covs])
    bx, *_ = np.linalg.lstsq(rc, rx, rcond=None)
    by, *_ = np.linalg.lstsq(rc, ry, rcond=None)
    ex = rx - rc @ bx
    ey = ry - rc @ by
    r, _ = stats.pearsonr(ex, ey)
    # Exact df = n - 2 - k
    df = len(x) - 2 - len(covs)
    t = r * math.sqrt(df / max(1e-15, 1.0 - r * r))
    p = 2.0 * stats.t.sf(abs(t), df)
    return float(r), float(p)


def read_csv_rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main():
    print("=" * 78)
    print("CONJECTURE #01 — END-TO-END REPRODUCIBILITY & LOCKED NUMBERS AUDIT")
    print("=" * 78)

    # 1. Core & expanded pan-virome panels + comparators
    core_v = read_csv_rows(DATA / "viral_core_vub_clean.csv")
    exp_v = read_csv_rows(DATA / "panvirome_breadth_expanded.csv")
    euk = read_csv_rows(DATA / "eukaryote_ub_nr.csv")
    asg = read_csv_rows(DATA / "asgard_ub_nr.csv")
    hosts = read_csv_rows(DATA / "host_ubiquitin_panel.csv")

    n_core = len(core_v)
    n_clades = len({r["family"] for r in core_v})
    n_pand = sum(1 for r in core_v if r["family"] == "Pandoraviridae")
    n_nonpand = n_core - n_pand
    n_exp = len(exp_v)
    euk_id = np.mean([float(r["ub_ident"]) for r in euk]) * 100.0
    asg_id = np.mean([float(r["ub_ident"]) for r in asg]) * 100.0
    asg_gg = sum(1 for r in asg if r.get("cterm_gg", "").strip() == "GG" or r.get("mapped_76", "")[-2:] == "GG")

    # Verify curated taxonomy/classification integrity
    assert all(r["accession"] != "A0A5K0U951" for r in core_v), "Retired 112-aa UBL A0A5K0U951 must be excluded"
    flov = next(r for r in core_v if r["accession"] == "XDO02293.1")
    assert flov["family"] == "Imitervirales_Mesomimiviridae"
    q65 = next(r for r in core_v if r["accession"] == "Q65815")
    assert q65["cterm_status"] == "G76S_cleavage_variant"
    mimi_core = [r for r in core_v if r["family"] == "Imitervirales_Mimiviridae"]
    mimi_dgg_share = sum(1 for r in mimi_core if r["cterm_status"] == "dGG_truncated")
    n_nim_endog = sum(1 for r in exp_v if r["family"] == "Nimaviridae_endogenous")
    n_nim_other = sum(1 for r in exp_v if r["family"] == "Nimaviridae")

    print(f"\n[1] Sequence Panels & Host Controls")
    print(f"  Core curated v-Ub: N = {n_core} across {n_clades} clades ({n_nonpand} non-Pandora, {n_pand} Pandora)")
    print(f"  True Mimiviridae core panel: {len(mimi_core)} ({mimi_dgg_share}/{len(mimi_core)} = {100*mimi_dgg_share/len(mimi_core):.1f}% ΔGG; FloV-SA2 separate in Mesomimiviridae)")
    print(f"  Expanded pan-virome: N = {n_exp} unique UBL-filtered v-Ub (incl. {n_nim_endog} Nimaviridae_endogenous majaniviruses + {n_nim_other} endogenous nimavirus = {n_nim_endog + n_nim_other})")
    print(f"  Crown Eukaryotes: N = {len(euk)}, mean id = {euk_id:.2f}%")
    print(f"  Asgard Archaea: N = {len(asg)}, mean id = {asg_id:.2f}%, GG+ = {asg_gg}/{len(asg)} ({100*asg_gg/len(asg):.1f}%)")
    assert n_core == 151 and n_clades == 15 and n_nonpand == 143 and n_pand == 8
    assert len(mimi_core) == 10 and mimi_dgg_share == 3
    assert n_exp == 189 and n_nim_endog == 7 and n_nim_other == 1
    assert len(euk) == 73 and len(asg) == 28 and asg_gg == 23

    # Host Ub control: all diffs strictly inside 8 eukaryote-polymorphic sites
    site_rows = read_csv_rows(DATA / "site_76_mavor_tsuboyama_merged.csv")
    poly8 = {int(r["pos"]) for r in site_rows if float(r["div_euk"]) > 0.02}
    print(f"  Eukaryote >2% polymorphic sites (n={len(poly8)}): {sorted(poly8)}")
    assert poly8 == {14, 16, 19, 22, 24, 28, 52, 57}
    for h in hosts:
        if h["diffs"]:
            diff_pos = {int(d[1:-1]) for d in h["diffs"].split(";")}
            assert diff_pos.issubset(poly8), f"Host {h['host']} diff outside poly8: {diff_pos}"
    print(f"  Host controls ({len(hosts)} species): 100% of host diffs fall inside excluded poly8 set. PASS")

    # 2. Q49S exclusivity & R54K convergence + GC3 control
    dgg_exp = [r for r in exp_v if r["cterm"] == "dGG"]
    nondgg_exp = [r for r in exp_v if r["cterm"] != "dGG"]
    q49s_dgg = sum(1 for r in dgg_exp if r["aa49"] == "S")
    q49s_non = sum(1 for r in nondgg_exp if r["aa49"] == "S")
    _, p_q49s = stats.fisher_exact([[q49s_dgg, len(dgg_exp) - q49s_dgg], [q49s_non, len(nondgg_exp) - q49s_non]])
    r54k_core_nonpand = sum(1 for r in core_v if r["family"] != "Pandoraviridae" and r["mapped_76"][53] == "K")
    r42_72_74_k = sum(
        1 for r in core_v if r["family"] != "Pandoraviridae"
        and (r["mapped_76"][41] == "K" or r["mapped_76"][71] == "K" or r["mapped_76"][73] == "K")
    )
    r54k_exp = sum(1 for r in exp_v if r["aa54"] == "K")
    gc3_d = json.loads((DATA / "baculo_r54k_gc3.json").read_text())
    gc3_k = [x["gc3"] for x in gc3_d["R54K"]]
    gc3_r = [x["gc3"] for x in gc3_d["R54R"]]
    _, p_gc3 = stats.mannwhitneyu(gc3_k, gc3_r, alternative="two-sided")
    assert all(x["c54"] == "AAA" for x in gc3_d["R54K"])

    print(f"\n[2] Q49S Exclusivity & R54K Convergence")
    print(f"  Q49S: {q49s_dgg}/{len(dgg_exp)} ({100*q49s_dgg/len(dgg_exp):.1f}%) ΔGG vs {q49s_non}/{len(nondgg_exp)} non-ΔGG (Fisher p = {p_q49s:.2e})")
    print(f"  R54K: {r54k_core_nonpand}/{n_nonpand} ({100*r54k_core_nonpand/n_nonpand:.1f}%) core non-Pandora ({r54k_exp}/{n_exp} expanded) vs {r42_72_74_k}/{n_nonpand} R->K at R42/R72/R74")
    print(f"  α-Bac GC3 control: R54K (n={len(gc3_k)}, 10/10 AAA) = {100*np.mean(gc3_k):.1f}% vs R54R (n={len(gc3_r)}) = {100*np.mean(gc3_r):.1f}% (MW p = {p_gc3:.3f})")
    assert q49s_dgg == 7 and len(dgg_exp) == 26 and q49s_non == 0 and r54k_core_nonpand == 19 and r42_72_74_k == 0

    # 3. DMS, Stress-Pleiotropy Tier Test (4-fam GG+ primary, no-Yasminevirus sensitivity, 5-fam, 6-fam), 13-pair grid & Tsuboyama ΔΔG
    HUMAN_UB = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"
    v_mon = [r for r in core_v if r["family"] != "Pandoraviridae"]
    v_gg = [r for r in v_mon if r["gg_competent"] == "True"]
    v_gg_noyas = [r for r in v_gg if r["accession"] != "A0A5K0UAC6"]
    v_mon_noyas = [r for r in v_mon if r["accession"] != "A0A5K0UAC6"]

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
                mf = sum(1 for r in sub if r["mapped_76"][p - 1] != HUMAN_UB[p - 1] and r["mapped_76"][p - 1] != "-") / len(sub)
                if mf >= thresh:
                    h += 1
            out[p] = h
        return out

    hits4_map = compute_hits(v_gg, ["Baculoviridae", "Poxviridae_Entomopox", "Phycodnaviridae", "Imitervirales_Mimiviridae"], merge_bac=True)
    hits4_ny_map = compute_hits(v_gg_noyas, ["Baculoviridae", "Poxviridae_Entomopox", "Phycodnaviridae", "Imitervirales_Mimiviridae"], merge_bac=True)
    hits5_map = compute_hits(v_mon, ["Baculoviridae", "Poxviridae_Entomopox", "Phycodnaviridae", "Marseilleviridae", "Imitervirales_Mimiviridae"], merge_bac=True)
    hits5_ny_map = compute_hits(v_mon_noyas, ["Baculoviridae", "Poxviridae_Entomopox", "Phycodnaviridae", "Marseilleviridae", "Imitervirales_Mimiviridae"], merge_bac=True)
    hits6_map = compute_hits(v_mon, ["Baculoviridae_Alpha", "Baculoviridae_Beta", "Poxviridae_Entomopox", "Phycodnaviridae", "Marseilleviridae", "Imitervirales_Mimiviridae"], merge_bac=False)

    s75 = [r for r in site_rows if int(r["pos"]) >= 2]
    surf34 = [r for r in s75 if float(r["rsa_1ubq"]) >= 0.20 and float(r["div_euk"]) <= 0.02]
    assert len(surf34) == 34

    rsa34 = [float(r["rsa_1ubq"]) for r in surf34]
    ros34 = [float(r["dms_growth_mean"]) for r in surf34]
    dmso34 = [float(r["mavor_DMSO_mean"]) for r in surf34]
    h4_34 = [hits4_map[int(r["pos"])] for r in surf34]
    h4ny_34 = [hits4_ny_map[int(r["pos"])] for r in surf34]
    h5_34 = [hits5_map[int(r["pos"])] for r in surf34]
    h6_34 = [hits6_map[int(r["pos"])] for r in surf34]

    r_ros4, p_ros4 = partial_spearman(h4_34, ros34, [rsa34])
    r_dmso4, p_dmso4 = partial_spearman(h4_34, dmso34, [rsa34])
    r_ros4ny, p_ros4ny = partial_spearman(h4ny_34, ros34, [rsa34])
    r_dmso4ny, p_dmso4ny = partial_spearman(h4ny_34, dmso34, [rsa34])
    r_ros5, p_ros5 = partial_spearman(h5_34, ros34, [rsa34])
    r_ros6, p_ros6 = partial_spearman(h6_34, ros34, [rsa34])

    t1 = [r for r in surf34 if float(r["mavor_DMSO_mean"]) >= -0.15 and float(r["mavor_min_stress"]) >= -0.22]
    t2 = [r for r in surf34 if float(r["mavor_DMSO_mean"]) >= -0.15 and float(r["mavor_min_stress"]) < -0.22]
    t3 = [r for r in surf34 if float(r["mavor_DMSO_mean"]) < -0.15]
    assert len(t1) == 11 and len(t2) == 6 and len(t3) == 17
    t2_sites = [f"{r['wt_aa']}{r['pos']}" for r in t2]
    assert t2_sites == ["Q2", "K6", "D32", "G35", "A46", "N60"]

    _, p_t12_4 = stats.mannwhitneyu([hits4_map[int(r["pos"])] for r in t1], [hits4_map[int(r["pos"])] for r in t2])
    _, p_t13_4 = stats.mannwhitneyu([hits4_map[int(r["pos"])] for r in t1], [hits4_map[int(r["pos"])] for r in t3])
    _, p_t23_4 = stats.mannwhitneyu([hits4_map[int(r["pos"])] for r in t2], [hits4_map[int(r["pos"])] for r in t3])

    _, p_t12_4ny = stats.mannwhitneyu([hits4_ny_map[int(r["pos"])] for r in t1], [hits4_ny_map[int(r["pos"])] for r in t2])
    _, p_t13_4ny = stats.mannwhitneyu([hits4_ny_map[int(r["pos"])] for r in t1], [hits4_ny_map[int(r["pos"])] for r in t3])
    _, p_t23_4ny = stats.mannwhitneyu([hits4_ny_map[int(r["pos"])] for r in t2], [hits4_ny_map[int(r["pos"])] for r in t3])
    t2_ny_hits = [f"{r['wt_aa']}{r['pos']}" for r in t2 if hits4_ny_map[int(r["pos"])] > 0]

    _, p_t23_5 = stats.mannwhitneyu([hits5_map[int(r["pos"])] for r in t2], [hits5_map[int(r["pos"])] for r in t3])
    _, p_t23_5ny = stats.mannwhitneyu([hits5_ny_map[int(r["pos"])] for r in t2], [hits5_ny_map[int(r["pos"])] for r in t3])
    _, p_t23_6 = stats.mannwhitneyu([hits6_map[int(r["pos"])] for r in t2], [hits6_map[int(r["pos"])] for r in t3])

    # Exact 13-pair 2D Tier-2 cutoff grid (DMSO in [-0.12,-0.15,-0.18,-0.20] x min_stress in [-0.18,-0.20,-0.22,-0.25], min_stress < DMSO)
    grid_pairs = []
    for dc in (-0.12, -0.15, -0.18, -0.20):
        for sc in (-0.18, -0.20, -0.22, -0.25):
            if sc < dc:
                t2_g = [r for r in surf34 if float(r["mavor_DMSO_mean"]) >= dc and float(r["mavor_min_stress"]) < sc]
                t3_g = [r for r in surf34 if float(r["mavor_DMSO_mean"]) < dc]
                _, pg4 = stats.mannwhitneyu([hits4_map[int(r["pos"])] for r in t2_g], [hits4_map[int(r["pos"])] for r in t3_g])
                _, pg4ny = stats.mannwhitneyu([hits4_ny_map[int(r["pos"])] for r in t2_g], [hits4_ny_map[int(r["pos"])] for r in t3_g])
                grid_pairs.append((dc, sc, len(t2_g), pg4, pg4ny))
    assert len(grid_pairs) == 13
    assert all(x[3] < 0.05 and x[4] < 0.05 for x in grid_pairs)

    # Controlling for DMSO + RSA across 4 individual chemical stresses (exact df = n - 2 - k = 30)
    stress_add_ps_4 = []
    stress_add_ps_4ny = []
    stress_add_ps_6 = []
    for cond in ["mavor_Caffeine_mean", "mavor_DTT_mean", "mavor_HU_mean", "mavor_MG132_mean"]:
        sv = [float(r[cond]) for r in surf34]
        stress_add_ps_4.append(partial_spearman(h4_34, sv, [rsa34, dmso34])[1])
        stress_add_ps_4ny.append(partial_spearman(h4ny_34, sv, [rsa34, dmso34])[1])
        stress_add_ps_6.append(partial_spearman(h6_34, sv, [rsa34, dmso34])[1])

    # Tsuboyama ΔΔG dissociation (n=30 strictly conserved eukaryotic surface covered pos 2-72) — PRIMARY consistent hits4 + sensitivity
    surf30 = [r for r in surf34 if r["ddg_mean_consensus"] not in ("", "nan", "NaN")]
    assert len(surf30) == 30
    ddg30 = [float(r["ddg_mean_consensus"]) for r in surf30]
    rsa30 = [float(r["rsa_1ubq"]) for r in surf30]
    ros30 = [float(r["dms_growth_mean"]) for r in surf30]
    dmso30 = [float(r["mavor_DMSO_mean"]) for r in surf30]
    min30 = [float(r["mavor_min_stress"]) for r in surf30]

    h4_30 = [hits4_map[int(r["pos"])] for r in surf30]
    h4ny_30 = [hits4_ny_map[int(r["pos"])] for r in surf30]
    h5_30 = [hits5_map[int(r["pos"])] for r in surf30]
    h6_30 = [hits6_map[int(r["pos"])] for r in surf30]

    r_ddg4, p_ddg4 = partial_spearman(h4_30, ddg30, [rsa30])
    r_ros4_ctrl, p_ros4_ctrl = partial_spearman(h4_30, ros30, [rsa30, ddg30])
    r_dmso4_ctrl, p_dmso4_ctrl = partial_spearman(h4_30, dmso30, [rsa30, ddg30])
    r_min4_ctrl, p_min4_ctrl = partial_spearman(h4_30, min30, [rsa30, ddg30])

    r_ddg4ny, p_ddg4ny = partial_spearman(h4ny_30, ddg30, [rsa30])
    r_ros4ny_ctrl, p_ros4ny_ctrl = partial_spearman(h4ny_30, ros30, [rsa30, ddg30])
    r_dmso4ny_ctrl, p_dmso4ny_ctrl = partial_spearman(h4ny_30, dmso30, [rsa30, ddg30])
    r_min4ny_ctrl, p_min4ny_ctrl = partial_spearman(h4ny_30, min30, [rsa30, ddg30])

    r_ddg5, p_ddg5 = partial_spearman(h5_30, ddg30, [rsa30])
    r_ros5_ctrl, p_ros5_ctrl = partial_spearman(h5_30, ros30, [rsa30, ddg30])
    r_ddg6, p_ddg6 = partial_spearman(h6_30, ddg30, [rsa30])
    r_ros6_ctrl, p_ros6_ctrl = partial_spearman(h6_30, ros30, [rsa30, ddg30])

    # Verify Tsuboyama raw mutant counts (1,349/bg; 1,368 WT-relative consensus across pos 1-72)
    tsub_raw = read_csv_rows(DATA / "tsuboyama_dG_site_feature_Fig3_1UBQ.csv")
    aa_cols = [c for c in tsub_raw[0].keys() if c.startswith("ddg_")]
    per_bg = {}
    wt_rel_consensus = set()
    for r in tsub_raw:
        bg = r["pdb_name"]
        pos = int(float(r["pos"]))
        wt_bg = r["wt_aa"]
        wt_1ubq = HUMAN_UB[pos - 1]
        per_bg.setdefault(bg, 0)
        for c in aa_cols:
            aa = c.split("_")[1]
            if r[c] not in ("", "nan", "NaN", "NA"):
                if aa != wt_bg:
                    per_bg[bg] += 1
                if aa != wt_1ubq:
                    wt_rel_consensus.add((pos, aa))
    assert all(v == 1349 for v in per_bg.values()) and len(wt_rel_consensus) == 1368

    # Asgard 3-regime contrast
    asg34 = [float(r["div_asgard"]) for r in surf34]
    asg_mavor_ps = []
    for cond in ["mavor_DMSO_mean", "mavor_Caffeine_mean", "mavor_DTT_mean", "mavor_HU_mean", "mavor_MG132_mean"]:
        r_a, p_a = partial_spearman(asg34, [float(r[cond]) for r in surf34], [rsa34])
        asg_mavor_ps.append((cond, r_a, p_a))
    r_asg_e1_75, p_asg_e1_75 = partial_spearman(
        [float(r["div_asgard"]) for r in s75],
        [float(r["dms_e1_mean"]) for r in s75],
        [[float(r["rsa_1ubq"]) for r in s75]],
    )

    print(f"\n[3] DMS, Stress-Pleiotropy Tiers & Folding Stability (ΔΔG) Dissociation")
    print(f"  Conserved eukaryotic surface n={len(surf34)}: Roscoe Growth |RSA: 4-fam GG+ r={r_ros4:+.3f} (p={p_ros4:.2e}), no-Yasmine r={r_ros4ny:+.3f} (p={p_ros4ny:.2e}), 5-fam r={r_ros5:+.3f} (p={p_ros5:.2e}), 6-fam r={r_ros6:+.3f} (p={p_ros6:.2e})")
    print(f"  Mavor DMSO |RSA: 4-fam GG+ r={r_dmso4:+.3f} (p={p_dmso4:.2e}), no-Yasmine r={r_dmso4ny:+.3f} (p={p_dmso4ny:.2e})")
    print(f"  Tier 2 sites (n=6): {', '.join(t2_sites)}")
    print(f"  Tier 1/2/3 means (4-fam GG+):      {np.mean([hits4_map[int(r['pos'])] for r in t1]):.2f} / {np.mean([hits4_map[int(r['pos'])] for r in t2]):.2f} / {np.mean([hits4_map[int(r['pos'])] for r in t3]):.2f} (MW T1 vs T2 p={p_t12_4:.2f}, T2 vs T3 p={p_t23_4:.4f}, T1 vs T3 p={p_t13_4:.2e})")
    print(f"  Tier 1/2/3 means (no-Yasminevirus): {np.mean([hits4_ny_map[int(r['pos'])] for r in t1]):.2f} / {np.mean([hits4_ny_map[int(r['pos'])] for r in t2]):.2f} / {np.mean([hits4_ny_map[int(r['pos'])] for r in t3]):.2f} (MW T1 vs T2 p={p_t12_4ny:.2f}, T2 vs T3 p={p_t23_4ny:.4f}, T1 vs T3 p={p_t13_4ny:.2e}; T2 hits: {', '.join(t2_ny_hits)})")
    print(f"  Tier 2 vs Tier 3 sensitivity: 5-fam p={p_t23_5:.5f} (no-Yasmine p={p_t23_5ny:.4f}), 6-fam p={p_t23_6:.5f}")
    print(f"  2D Tier-2 cutoff grid (exact {len(grid_pairs)}/{len(grid_pairs)} pairs with min_stress < DMSO):")
    print(f"    hits4 p = {min(x[3] for x in grid_pairs):.5f}–{max(x[3] for x in grid_pairs):.4f} | no-Yasminevirus p = {min(x[4] for x in grid_pairs):.5f}–{max(x[4] for x in grid_pairs):.4f}")
    print(f"  4 stresses | RSA + DMSO (df=30): hits4 p = {min(stress_add_ps_4):.3f}–{max(stress_add_ps_4):.3f} | no-Yasmine p = {min(stress_add_ps_4ny):.3f}–{max(stress_add_ps_4ny):.3f} | hits6 p = {min(stress_add_ps_6):.3f}–{max(stress_add_ps_6):.3f}")
    print(f"  Tsuboyama ΔΔG (1,349/bg, 1,368 consensus pos 1-72; n={len(surf30)} surf, exact df=n-2-k):")
    print(f"    PRIMARY hits4 (GG+ 4-fam): ΔΔG|RSA r={r_ddg4:+.3f} (p={p_ddg4:.3f} n.s., df=27); |RSA+ΔΔG (df=26): Roscoe r={r_ros4_ctrl:+.3f} (p={p_ros4_ctrl:.2e}), Mavor DMSO r={r_dmso4_ctrl:+.3f} (p={p_dmso4_ctrl:.2e}), Mavor min r={r_min4_ctrl:+.3f} (p={p_min4_ctrl:.2e})")
    print(f"    no-Yasminevirus hits4:     ΔΔG|RSA r={r_ddg4ny:+.3f} (p={p_ddg4ny:.3f} n.s.); |RSA+ΔΔG: Roscoe r={r_ros4ny_ctrl:+.3f} (p={p_ros4ny_ctrl:.2e}), Mavor DMSO r={r_dmso4ny_ctrl:+.3f} (p={p_dmso4ny_ctrl:.2e}), Mavor min r={r_min4ny_ctrl:+.3f} (p={p_min4ny_ctrl:.2e})")
    print(f"    Sensitivity (hits5/hits6): hits5 ΔΔG|RSA r={r_ddg5:+.3f} (p={p_ddg5:.3f}), Roscoe|RSA+ΔΔG r={r_ros5_ctrl:+.3f} (p={p_ros5_ctrl:.2e}) | hits6 ΔΔG|RSA r={r_ddg6:+.3f} (p={p_ddg6:.3f}), Roscoe|RSA+ΔΔG r={r_ros6_ctrl:+.3f} (p={p_ros6_ctrl:.2e})")
    print(f"  Asgard conserved surf across 5 Mavor conds: min p = {min(x[2] for x in asg_mavor_ps):.2f} (all null); all-75 E1|RSA r={r_asg_e1_75:+.3f} (p={p_asg_e1_75:.2e})")
    assert p_t23_4 < 0.0005 and p_t23_4ny < 0.003 and t2_ny_hits == ["D32", "G35", "A46"]
    assert p_ddg4 > 0.70 and p_ros4_ctrl < 1e-5 and min(x[2] for x in asg_mavor_ps) > 0.35

    # 4. Expanded Marseilleviridae 33/33 & deduplicated Mimiviridae 16/16 genomics + codon SLAC/LRT
    m30 = read_csv_rows(DATA / "marseilleviridae_expanded_dgg_genomics.csv")
    nonm = read_csv_rows(DATA / "expanded_nonmars_and_arctic_dgg_genomics.csv")
    arctic = [r for r in nonm if r["group"] == "Arctic_check"]
    mimi_dgg = [r for r in nonm if r["group"] == "Mimiviridae_dGG"]
    dg76_rows = [r for r in nonm if "dG76" in r["group"]]
    mimi_unique_cds = len({r["cds_nt"] for r in mimi_dgg})
    mimi_prom = sum(1 for r in mimi_dgg if r["up_AAAATTGA"] in ("69", "70"))
    mimi_taa = sum(1 for r in mimi_dgg if r["stop_codon"] == "TAA")
    mimi_stems = [int(r["dn_hairpin_stem"]) for r in mimi_dgg]

    m33_stops = [r["stop_codon"] for r in m30] + [r["stop_codon"] for r in arctic]
    n_taa = m33_stops.count("TAA")
    n_tag = m33_stops.count("TAG")
    n_tga = m33_stops.count("TGA")
    n_vest = sum(1 for r in m30 if r["dn_vestigial_2aa"] == "GG") + sum(1 for r in arctic if r["dn_vestigial_2aa"] == "GG")
    n_pin = sum(1 for r in m30 if r["up_AAATATTT_dist"] in ("33", "34")) + sum(1 for r in arctic if r["up_AAATATTT"] in ("33", "34"))
    n_hp = sum(1 for r in m30 if int(r["dn_hairpin_stem"]) >= 7) + sum(1 for r in arctic if int(r["dn_hairpin_stem"]) >= 7)

    slac = read_csv_rows(DATA / "Marseilleviridae_33_expanded_codon_slac.csv")
    ubd16 = [r for r in slac if (r["c_UBD"] == "1" or r["c_Rpn13"] == "1") and float(r["rsa_1ubq"]) >= 0.20 and int(r["pos"]) != 49]
    ubd14_bio = [r for r in ubd16 if int(r["pos"]) not in (60, 62)]
    e1ex8 = [r for r in slac if r["c_E1"] == "1" and r["c_UBD"] == "0" and r["c_Rpn13"] == "0" and float(r["rsa_1ubq"]) >= 0.20]
    lys7 = [r for r in slac if int(r["pos"]) in (6, 11, 27, 29, 33, 48, 63)]
    n_u14, s_u14 = sum(float(r["obs_N"]) for r in ubd14_bio), sum(float(r["obs_S"]) for r in ubd14_bio)
    n_u16, s_u16 = sum(float(r["obs_N"]) for r in ubd16), sum(float(r["obs_S"]) for r in ubd16)
    n_e8, s_e8 = sum(float(r["obs_N"]) for r in e1ex8), sum(float(r["obs_S"]) for r in e1ex8)
    n_l7, s_l7 = sum(float(r["obs_N"]) for r in lys7), sum(float(r["obs_S"]) for r in lys7)
    lrts = {r["test"]: r for r in read_csv_rows(DATA / "codon_partition_lrt_results.csv")}
    synt = read_csv_rows(DATA / "marseilleviridae_synteny_and_dub_conservation.csv")
    n_dub_syn = sum(1 for r in synt if r.get("dub206_orf_dist", "") not in ("", "None", "NA", "absent"))

    print(f"\n[4] Expanded Giant-Virus ΔGG Genomics & Codon LRTs")
    print(f"  Marseilleviridae 33/33 genomes: stops = {n_taa} TAA / {n_tag} TAG / {n_tga} TGA; vestigial GG = {n_vest}/33")
    print(f"  Positionally conserved AAATATTT@-33/-34: {n_pin}/33 ({100*n_pin/33:.1f}%); 3'-UTR hairpin >=7bp: {n_hp}/33 ({100*n_hp/33:.1f}%)")
    print(f"  Mimiviridae ΔGG (deduplicated): {len(mimi_dgg)} distinct genomes ({mimi_unique_cds} unique canonical 76-aa CDS), {mimi_taa}/{len(mimi_dgg)} TAA, {mimi_prom}/{len(mimi_dgg)} AAAATTGA@-70/-69 (PZ157489.1 re-anchored to canonical ATG), hairpins {min(mimi_stems)}–{max(mimi_stems)} bp")
    print(f"  Non-redundant ΔG76 monomers: {len(dg76_rows)} ({', '.join(r['name'] for r in dg76_rows)})")
    print(f"  Synteny (n={len(synt)} genomes): MEL_206 core DUB conserved in {n_dub_syn}/{len(synt)} genomes")
    print(f"  Expanded 24-CDS SLAC: UBD14_bio = {n_u14:.0f}N/{s_u14:.0f}S, UBD16 = {n_u16:.0f}N/{s_u16:.0f}S, E1excl8 = {n_e8:.0f}N/{s_e8:.0f}S, Lys7 = {n_l7:.0f}N/{s_l7:.0f}S")
    print(f"  Primary locked LRT (UBD15_bio incl. Q49 vs E1excl8): 1-df 2ΔlnL={float(lrts['Mars33_UBD15bio_vs_E1_8_q']['two_dLnL']):.2f}, p={float(lrts['Mars33_UBD15bio_vs_E1_8_q']['p_chi2']):.2e}")
    print(f"  Bio-clean excl. Q49 (UBD14_bio vs E1excl8):          1-df 2ΔlnL={float(lrts['Mars33_UBD14bio_vs_E1_8_q']['two_dLnL']):.2f}, p={float(lrts['Mars33_UBD14bio_vs_E1_8_q']['p_chi2']):.2e}")
    print(f"  7 Lysines vs disjoint E1nonLys6:                     1-df 2ΔlnL={float(lrts['Mars33_Lys7_vs_E1nonLys6_FQ']['two_dLnL']):.2f}, p={float(lrts['Mars33_Lys7_vs_E1nonLys6_FQ']['p_chi2']):.2e}")
    print(f"  Control LRTs: UBD15_bio vs NonIfSurf 2ΔlnL={float(lrts['Mars33_UBD15bio_vs_NonIf13_q']['two_dLnL']):.2f}, p={float(lrts['Mars33_UBD15bio_vs_NonIf13_q']['p_chi2']):.3f} (n.s.) | E1excl8 vs NonIfSurf 2ΔlnL={float(lrts['Mars33_E1_8_vs_NonIf13_q']['two_dLnL']):.2f}, p={float(lrts['Mars33_E1_8_vs_NonIf13_q']['p_chi2']):.4f}")
    assert n_taa == 24 and n_tag == 8 and n_tga == 1 and n_vest == 0 and n_pin == 24 and n_hp == 33
    assert len(mimi_dgg) == 16 and mimi_unique_cds == 14 and mimi_prom == 16 and mimi_taa == 16
    assert min(mimi_stems) == 15 and max(mimi_stems) == 19 and len(dg76_rows) == 3
    assert n_u14 == 0 and int(s_u14) == 89 and n_u16 == 0 and int(s_u16) == 96 and int(n_e8) == 13 and int(s_e8) == 27 and int(n_l7) == 1 and int(s_l7) == 22

    # 5. Primary omics, Ub-machinery table, 3D structural metrics & Reference audit
    muhl = {r["Protein"]: r for r in read_csv_rows(DATA / "omics/muhlberg2026_key_virion_copy_numbers.csv")}
    bess = {r["Gene"]: r for r in read_csv_rows(DATA / "omics/bessenay2024_mchi501_mg507_rnaseq.csv")}
    alemp = read_csv_rows(DATA / "omics/alempic2024_pxd041298_dgg_peptides.csv")
    mg_ac_psms = sum(int(r["psms"]) for r in alemp if r["accession"] == "mg507" and "42.010565" in r["mods"])
    mg_tot_psms = sum(int(r["psms"]) for r in alemp if r["accession"] == "mg507")
    ma_ac_psms = sum(int(r["psms"]) for r in alemp if r["accession"] == "ma434" and "42.010565" in r["mods"])
    af_rows = read_csv_rows(DATA / "structural/alphafold_superposition_rmsd_plddt.csv")
    af_models = [r for r in af_rows if r["source"] in ("AlphaFoldDB", "BFVD_AF2")]
    v9 = next(r for r in af_rows if "V9SDB1" in r["model"])
    sman = json.loads((DATA / "structural/structure_manifest.json").read_text())
    p4ii3 = next(x for x in sman["experimental_pdbs"] if x["pdb_id"] == "4II3")
    mach = read_csv_rows(DATA / "giant_virus_ub_machinery_verified.csv")
    refs = json.loads((DATA / "verified_references.json").read_text())

    print(f"\n[5] Primary Omics, 3D Geometry, Ub-Pathway Table & Reference Audit")
    print(f"  Megavirus mchi_501 RNA-seq: sum_TPM = {float(bess['mchi_501']['sum_TPM']):,.1f}, rank = #{int(float(bess['mchi_501']['rank_sum']))}/1,134 ({float(bess['mchi_501']['pct_sum']):.2f}th pct)")
    print(f"  Alempic 2024 Ac-Ser2 PSMs: mg507 = {mg_ac_psms} Ac-Ser2 ({mg_tot_psms} total), ma434 = {ma_ac_psms} Ac-Ser2")
    print(f"  Melbournevirus MEL_221c virion copies: {float(muhl['MEL_221c']['average copies']):.2f} ± {float(muhl['MEL_221c']['standard deviation']):.2f}; DUB MEL_206: {float(muhl['MEL_206']['average copies']):.2f} ± {float(muhl['MEL_206']['standard deviation']):.2f}")
    print(f"  Structural models: {len(sman['predicted_structures'])} viral proteins ({len(af_models)} AFDB/BFVD models); PDB 4II3 resolution = {p4ii3['resolution_A']:.2f} Å")
    print(f"  BFVD V9SDB1 ({v9['model']}): core pLDDT = {float(v9['plddt_core_2_70']):.2f}, RMSD vs 1UBQ = {float(v9['rmsd_2_70_1UBQ_free']):.2f} Å, vs 5V1Y chD = {float(v9['rmsd_2_70_5V1Y_Rpn13_chD']):.2f} Å")
    print(f"  Verified Ub-pathway InterPro proteomes archived: {len(mach)} genomes ({sum(1 for r in mach if r['in_fig4d']=='True')} plotted in Fig 4d)")
    print(f"  Verified References: {refs['n_pubmed_verified']} PubMed + {refs['n_rcsb_doi_verified']} RCSB DOI = {refs['n_total']} total (100% CrossRef HTTP 200 = {refs['all_crossref_http_200']}, Title-Keyword Check = {refs.get('all_title_keywords_matched')})")
    assert mg_ac_psms == 2 and mg_tot_psms == 12 and ma_ac_psms == 3
    assert len(sman["predicted_structures"]) == 15 and len(af_models) == 16 and p4ii3["resolution_A"] == 2.9 and "2.90 A" in p4ii3["description"]
    assert n_dub_syn == 13 and len(mach) == 12 and refs["all_crossref_http_200"] is True and refs.get("all_title_keywords_matched") is True

    print("\nALL REPRODUCIBILITY ASSERTIONS PASSED (0 DISCREPANCIES).")


if __name__ == "__main__":
    main()
