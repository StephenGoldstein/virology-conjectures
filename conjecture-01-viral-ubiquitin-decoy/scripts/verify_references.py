#!/usr/bin/env python3
"""Programmatically verify every citation in REFERENCES.md against live NCBI PubMed
esummary, CrossRef REST API (HTTP 200), live RCSB PDB metadata (for non-PubMed PDB
entries), and mandatory title-keyword sanity assertions for all 51 references, then
write data/verified_references.json and REFERENCES.md.

Usage:
  python3 conjecture-01-viral-ubiquitin-decoy/scripts/verify_references.py
"""
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
CONJ_DIR = HERE.parent
DATA_DIR = CONJ_DIR / "data"

# Structured bibliography grouped by thematic section.
# Format: (pmid, required_title_keywords, role_note)
# Every PubMed entry is verified live by:
#   PMID -> esummary -> title-keyword check -> DOI -> CrossRef HTTP 200 (+ title check).
SECTIONS = [
    ("1. Ubiquitin Deep Mutational Scanning (DMS), Folding Stability, and Pleiotropy", [
        ("23376099", ["ubiquitin", "yeast", "growth"], "Whole-cell yeast EMPIRIC DMS of all ubiquitin point mutants (MaveDB 00000037-a-1)."),
        ("24361330", ["alanine", "ubiquitin", "stability"], "Hydrophobic core alanine scan linking ubiquitin folding dynamics and stability to fitness."),
        ("24862281", ["ubiquitin", "e1", "fitness"], "Isolated E1 activation DMS separating conjugation efficiency from cellular pleiotropy (MaveDB 00000038-a-1)."),
        ("27111525", ["ubiquitin", "fitness", "chemical stresses"], "Five-condition chemical-stress ubiquitin DMS (DMSO, Caffeine, DTT, HU, MG132) exposing stress-specific surface pleiotropy."),
        ("30037883", ["chemical perturbations", "ubiquitin", "fitness"], "Extended chemical perturbations of the ubiquitin fitness profile confirming stress-contingent constraint."),
        ("37656625", ["dominant", "ubiquitin", "variants"], "Co-expression profiling of >400 dominant-negative ubiquitin variants alongside WT ubiquitin."),
        ("37468638", ["mega-scale", "folding stability"], "Mega-scale cDNA proteolysis folding stability (ΔΔG) dataset including human ubiquitin (1UBQ) across four backgrounds."),
    ]),
    ("2. Virus-Encoded Ubiquitins and Viral Ubiquitin-System Hijacking", [
        ("2153300",  ["viral", "ubiquitin"], "Original discovery of virus-encoded ubiquitin in Autographa californica MNPV."),
        ("8212597",  ["poly-ubiquitin", "rna virus"], "Discovery of host ubiquitin sequence insertion in cytopathogenic Pestivirus (BVDV) polyproteins."),
        ("8611528",  ["ubiquitin", "baculovirus", "autographa"], "Biochemical characterization of AcMNPV viral ubiquitin showing altered proteasomal degradation dynamics."),
        ("8615029",  ["viral ubiquitin", "autographa"], "Knockout of AcMNPV viral ubiquitin showing viability with reduced budded virion yield."),
        ("32478812", ["polyubiquitin", "viral ubiquitin", "deubiquitinating"], "Structural and biochemical demonstration that AcMNPV v-Ub R54K builds host-DUB-resistant K54 polyubiquitin chains (PDB 6KNA)."),
        ("42424437", ["virome-wide", "ubiquitin ligase"], "Virome-wide discovery of virus-encoded E3 ubiquitin ligases (distinct from virus-encoded Ub monomers)."),
    ]),
    ("3. Giant Virus Genomics, Regulatory Elements, Prior-Art Boundary, and Primary Omics", [
        ("20007369", ["marseillevirus", "amoebae"], "Discovery of Marseillevirus and its amoeba-infecting giant virus genome encoding ubiquitin-pathway components."),
        ("22350875", ["ubiquitin", "evolution", "domains"], "Comparative genomics of ubiquitin-signaling and F-box expansions across nucleocytoplasmic large DNA viruses."),
        ("23869018", ["pandoraviruses", "amoeba"], "Discovery of Pandoraviruses (P. salinus and P. dulcis) with extensive F-box and ubiquitin-domain fusion repertoires."),
        ("25275139", ["marseilleviridae", "australia"], "Discovery and genome analysis of Melbournevirus (Marseilleviridae Clade A)."),
        ("16203998", ["mimivirus", "promoters"], "Discovery of the conserved Mimiviridae early promoter motif AAAATTGA."),
        ("19403753", ["mimivirus", "hairpin"], "Characterization of Mimivirus 3'-UTR inverted-repeat hairpin polyadenylation and termination signals."),
        ("20360389", ["mrna", "mimivirus", "transcriptional"], "Deep RNA-seq transcriptional profile of Mimivirus infection."),
        ("28794030", ["promoter", "marseilleviruses", "aaatattt"], "Characterization of the Marseilleviridae intergenic AAATATTT promoter motif."),
        ("24973308", ["cafeteria roenbergensis", "virion"], "Purified virion LC-MS/MS proteome of Cafeteria roenbergensis virus (CroV; PXD000993; honest negative for crov350 ΔG76)."),
        ("28429720", ["noumeavirus", "nucleus"], "Purified virion LC-MS/MS proteomes of Noumeavirus (NMV_210, #81) and Melbournevirus (MEL_221c, #112; PXD003910)."),
        ("32390970", ["marseillevirus", "transcriptome"], "Time-course RNA-seq of Marseillevirus T19 infection (MAR_ORF247 Late, #58/457; ERP117375)."),
        ("35762756", ["megavirus", "fnip"], "Prior-art boundary on Megavirus baoshan F-box SCF E3 hijacking and viral Ub expression (without recognizing ΔGG truncation)."),
        ("38659623", ["mimivirus", "gmc-oxidoreductase"], "Purified virion proteomics of Megavirus and Moumouvirus (PXD041298; MS/MS proof of Ac-Ser2 on mg507 and ma434)."),
        ("39384766", ["transcriptional", "giant viruses", "protists"], "Megavirus chilensis time-course RNA-seq (mchi_501 #11/1,134, top 1%) and virion proteome (PXD052049)."),
        ("39464202", ["eukaryotic viruses", "el40"], "Prior-art boundary on Florenciella virus SA2 (Mesomimiviridae) eL40 and GVMAG ubiquitin census (without recognizing FloV-SA2 ΔGG)."),
        ("39932282", ["ubiquitin", "giant viruses"], "Prior-art boundary on phylogenomics of giant-virus ubiquitin-protease enzymes (not Ub monomers or conjugation-incompetent ΔGG effectors)."),
        ("42443172", ["interactomics", "giant virus"], "Integrative structural interactomics of Melbournevirus virions (PXD064933; MEL_221c 12.29 copies/virion, AF3-validated core DUB MEL_206, K48 di-Gly)."),
    ]),
    ("4. Asgard Archaea, Pre-LECA Origins, and the Eukaryotic Ubiquitin Code", [
        ("21169198", ["archaea", "protein modifier"], "Discovery of an archaeal ubiquitin-like modifier system in Candidatus Caldiarchaeum subterraneum."),
        ("25945739", ["archaea", "eukaryotes", "bridge"], "Discovery of Lokiarchaeota bridging archaea and eukaryotes, including ancestral ubiquitin-modifier genes."),
        ("28077874", ["asgard archaea", "eukaryotic"], "Genomic expansion of Asgard archaea showing widespread pre-LECA eukaryotic signature proteins including Ub/ESCRT."),
        ("35697693", ["asgard archaea", "ubiquitin-escrt"], "Functional characterization of Asgard archaeal ubiquitin-ESCRT machinery predating the eukaryotic proteasome hub."),
        ("22524316", ["ubiquitin code"], "Foundational review of the eukaryotic ubiquitin code (all 7 lysines, Met1, and multi-partner recognition)."),
    ]),
    ("5. Experimental 3D Structures (RCSB PDB) and Viral Structural Database (BFVD)", [
        ("3041007",  ["structure of ubiquitin", "1.8"], "1.8 Å crystal structure of free human ubiquitin (PDB 1UBQ) used for RSA and superposition."),
        ("1322903",  ["diubiquitin", "conjugating"], "Crystal structure of Lys48-linked diubiquitin (PDB 1AAR)."),
        ("12507430", ["deubiquitinating", "ubiquitin aldehyde"], "Crystal structure of human USP7/HAUSP deubiquitinase bound to ubiquitin aldehyde (PDB 1NBF)."),
        ("12787502", ["ubiquitin", "cue", "vps9"], "Crystal structure of Vps9p CUE domain bound to ubiquitin (PDB 1P3Q; PISA Biomolecule 1 V↔Q+R)."),
        ("16462748", ["ubiquitin", "hrs-uim"], "Crystal structure of Hrs double-sided UIM bound to ubiquitin (PDB 2D3G)."),
        ("16905103", ["ubiquitin", "usp2"], "Crystal structure of human USP2 catalytic domain bound to human ubiquitin (PDB 2HD5)."),
        ("18497827", ["ubiquitin", "proteasome", "pleckstrin"], "NMR structure of mouse proteasomal receptor Rpn13 Pru domain bound to ubiquitin (PDB 2Z59)."),
        ("18662542", ["e1", "ubiquitin activation"], "Crystal structure of yeast E1 Uba1-ubiquitin complex (PDB 3CMM)."),
        ("19373254", ["lys 63", "polyubiquitin"], "Crystal structure of Lys63-linked diubiquitin (PDB 2JF5)."),
        ("22842904", ["ring e3", "ubiquitin-loaded"], "Crystal structure of RNF4 RING E3-UbcH5a~ubiquitin complex primed for catalysis (PDB 4AP4)."),
        ("23416107", ["ubiquitin e1-e2", "thioester"], "Crystal structures of S. pombe Uba1-ubiquitin-ATP·Mg²⁺ adenylation complexes at 2.2 Å (PDB 4II2) and 2.9 Å (PDB 4II3)."),
        ("24816100", ["ubiquitin-activating", "two ubiquitin"], "Crystal structure of yeast Uba1 doubly loaded with adenylated Ub(A) and thioester-linked Ub(T) (PDB 4NNJ)."),
        ("28442575", ["rpn2", "rpn13", "ubiquitin"], "1.42 Å crystal structure of human Rpn13 Pru-Rpn2-ubiquitin complex (PDB 5V1Y)."),
        ("30279270", ["human ubiquitin e1", "complex"], "Crystal structure of human UBA1-ubiquitin-PPi·Mg²⁺ complex (PDB 6DC6)."),
        ("39574394", ["bfvd", "viral protein structures"], "Big Fantastic Virus Database (BFVD) of ColabFold/AlphaFold2 predicted viral protein structures."),
    ]),
]

# Non-PubMed RCSB PDB DOI entry (experimental X-ray structure released 2026, not yet PubMed-indexed)
RCSB_EXTRA = [
    {
        "section": "5. Experimental 3D Structures (RCSB PDB) and Viral Structural Database (BFVD)",
        "pdb_id": "9WG9",
        "authors": "Phale S, Kumari N, Das R",
        "year": "2026",
        "title": "Crystal structure of human USP2 catalytic domain in complex with Autographa californica MNPV viral ubiquitin (R54K) [PDB 9WG9]",
        "journal": "RCSB Protein Data Bank",
        "doi": "10.2210/pdb9wg9/pdb",
        "expected_keywords": ["usp2", "viral ubiquitin"],
        "note": "2.10 Å X-ray structure of AcMNPV v-Ub bound to human USP2 (PDB 9WG9; experimental benchmark for AFDB/BFVD RMSD and K54 solvent projection).",
    }
]


def norm_title(text: str) -> str:
    """Normalize HTML tags, dashes, and whitespace for robust title-keyword checks."""
    cleaned = re.sub(r"<[^>]+>", " ", text or "")
    cleaned = cleaned.replace("\u2010", "-").replace("\u2011", "-").replace("\u2013", "-").replace("\u2014", "-")
    cleaned = re.sub(r"\s+", " ", cleaned).strip().lower()
    return cleaned


def assert_keywords(label: str, title: str, keywords: list[str]) -> None:
    nt = norm_title(title)
    missing = [kw for kw in keywords if kw.lower() not in nt]
    if missing:
        raise RuntimeError(
            f"TITLE KEYWORD MISMATCH for {label}! Missing {missing} in live title: {title!r}"
        )


def http_get_json(url: str, timeout: int = 20):
    req = urllib.request.Request(
        url, headers={"User-Agent": "virology-conjectures-verifier/1.1 (mailto:stephen@example.org)"}
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.status, json.loads(resp.read().decode("utf-8"))


def check_crossref_doi(doi: str, timeout: int = 20):
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="")
    req = urllib.request.Request(
        url, headers={"User-Agent": "virology-conjectures-verifier/1.1 (mailto:stephen@example.org)"}
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            title = (data.get("message", {}).get("title") or [""])[0]
            return resp.status, title
    except urllib.error.HTTPError as e:
        return e.code, ""


def main():
    all_pmids = [pmid for _, items in SECTIONS for pmid, _, _ in items]
    assert len(all_pmids) == len(set(all_pmids)), "Duplicate PMIDs found!"

    # Batch PubMed esummary (max ~200 per request)
    esum_url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
        + urllib.parse.urlencode({"db": "pubmed", "id": ",".join(all_pmids), "retmode": "json"})
    )
    status, esum = http_get_json(esum_url)
    assert status == 200, f"PubMed esummary HTTP {status}"
    result = esum["result"]

    verified = []
    idx = 0
    for sec_title, items in SECTIONS:
        for pmid, req_kws, note in items:
            idx += 1
            rec = result.get(pmid)
            if not rec or "error" in rec:
                raise RuntimeError(f"PMID {pmid} missing or error in PubMed esummary: {rec}")
            authors_list = [a["name"] for a in rec.get("authors", [])]
            if len(authors_list) > 5:
                auth_str = ", ".join(authors_list[:3]) + ", et al."
            else:
                auth_str = ", ".join(authors_list)
            pubdate = rec.get("pubdate", "")
            year = pubdate.split()[0] if pubdate else ""
            title = rec.get("title", "").rstrip(".")
            journal = rec.get("source", "")
            vol = rec.get("volume", "")
            issue = rec.get("issue", "")
            pages = rec.get("pages", "")
            cite_loc = (
                f"{vol}({issue}), {pages}"
                if (vol and issue and pages)
                else (f"{vol}, {pages}" if (vol and pages) else vol)
            )

            # Mandatory live PubMed title-keyword sanity assertion
            assert_keywords(f"PMID {pmid} (PubMed)", title, req_kws)

            doi = ""
            pmcid = ""
            for aid in rec.get("articleids", []):
                if aid.get("idtype") == "doi":
                    doi = aid.get("value", "")
                elif aid.get("idtype") == "pmc":
                    pmcid = aid.get("value", "")

            if not doi:
                raise RuntimeError(f"PMID {pmid} has no DOI in PubMed esummary!")

            cr_status, cr_title = check_crossref_doi(doi)
            time.sleep(0.12)
            if cr_status != 200:
                raise RuntimeError(f"CrossRef HTTP {cr_status} for PMID {pmid} DOI {doi}")
            if cr_title:
                assert_keywords(f"PMID {pmid} (CrossRef {doi})", cr_title, req_kws)

            entry = {
                "index": idx,
                "section": sec_title,
                "pmid": pmid,
                "pmcid": pmcid,
                "doi": doi,
                "authors": auth_str,
                "year": year,
                "title": title,
                "journal": journal,
                "cite_loc": cite_loc,
                "crossref_http": cr_status,
                "crossref_title": cr_title,
                "expected_keywords": req_kws,
                "title_keyword_check": True,
                "note": note,
            }
            verified.append(entry)
            print(f"[{idx:02d}/{len(all_pmids)}] OK PMID {pmid} ({year}) {journal} | CR 200 | KW PASS | {doi}")

    # Verify RCSB PDB DOI entries via CrossRef HTTP 200 + live RCSB REST entry title check
    extra_verified = []
    for ex in RCSB_EXTRA:
        idx += 1
        cr_status, cr_title = check_crossref_doi(ex["doi"])
        if cr_status != 200:
            raise RuntimeError(f"CrossRef HTTP {cr_status} for RCSB DOI {ex['doi']}")
        rcsb_status, rcsb_meta = http_get_json(f"https://data.rcsb.org/rest/v1/core/entry/{ex['pdb_id']}")
        if rcsb_status != 200:
            raise RuntimeError(f"RCSB REST HTTP {rcsb_status} for PDB {ex['pdb_id']}")
        rcsb_title = rcsb_meta.get("struct", {}).get("title", "")
        assert_keywords(f"PDB {ex['pdb_id']} (RCSB)", rcsb_title, ex["expected_keywords"])

        ex_rec = dict(ex)
        ex_rec["index"] = idx
        ex_rec["crossref_http"] = cr_status
        ex_rec["crossref_title"] = cr_title
        ex_rec["rcsb_live_title"] = rcsb_title
        ex_rec["title_keyword_check"] = True
        extra_verified.append(ex_rec)
        print(f"[{idx:02d}] OK RCSB PDB {ex['pdb_id']} DOI {ex['doi']} | CR 200 | KW PASS | {rcsb_title}")

    manifest = {
        "verified_date": "2026-12-20",
        "n_pubmed_verified": len(verified),
        "n_rcsb_doi_verified": len(extra_verified),
        "n_total": len(verified) + len(extra_verified),
        "all_crossref_http_200": all(x["crossref_http"] == 200 for x in verified + extra_verified),
        "all_title_keywords_matched": all(x["title_keyword_check"] for x in verified + extra_verified),
        "pubmed_references": verified,
        "rcsb_references": extra_verified,
    }
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    (DATA_DIR / "verified_references.json").write_text(json.dumps(manifest, indent=2) + "\n")

    # Build REFERENCES.md (zero em-dashes, zero authored colons)
    n_tot = len(verified) + len(extra_verified)
    lines = [
        "*Conjecture 01 · Virology Conjectures*",
        "",
        "# Verified References",
        "",
        "Relaxed surface constraint in viral ubiquitins and convergent giant-virus `ΔGG` effectors",
        "",
        f"> **Programmatic Verification Audit (2026-12-20).** **{len(verified)}/{len(verified)}** journal citations verified live via **NCBI PubMed E-utilities (`esummary`)**, **{n_tot}/{n_tot}** DOIs (including `1` RCSB PDB entry, `9WG9`) verified via live **CrossRef REST API (HTTP 200)**, and **{n_tot}/{n_tot}** live titles verified via **mandatory title-keyword checks** (`0` mismatches). Machine-readable audit manifest saved in `data/verified_references.json` (`scripts/verify_references.py`).",
        "",
    ]
    by_sec = {}
    for item in verified:
        by_sec.setdefault(item["section"], []).append(("pubmed", item))
    for item in extra_verified:
        by_sec.setdefault(item["section"], []).append(("rcsb", item))

    num = 0
    for sec_title, _ in SECTIONS:
        lines.append(f"## {sec_title}")
        lines.append("")
        for kind, item in by_sec.get(sec_title, []):
            num += 1
            if kind == "pubmed":
                loc = f" {item['cite_loc']}" if item["cite_loc"] else ""
                pmc_part = (
                    f" · [PMCID {item['pmcid']}](https://pmc.ncbi.nlm.nih.gov/articles/{item['pmcid']}/)"
                    if item["pmcid"]
                    else ""
                )
                lines.append(
                    f"{num}. **{item['authors']} ({item['year']}).** {item['title']}. *{item['journal']}*{loc}. "
                    f"[PMID {item['pmid']}](https://pubmed.ncbi.nlm.nih.gov/{item['pmid']}/){pmc_part} · "
                    f"[https://doi.org/{item['doi']}](https://doi.org/{item['doi']}) *(CrossRef HTTP 200)*"
                )
                lines.append(f"   - *{item['note']}*")
            else:
                lines.append(
                    f"{num}. **{item['authors']} ({item['year']}).** {item['title']}. *{item['journal']}*. "
                    f"[https://doi.org/{item['doi']}](https://doi.org/{item['doi']}) *(CrossRef HTTP 200)*"
                )
                lines.append(f"   - *{item['note']}*")
        lines.append("")

    (CONJ_DIR / "REFERENCES.md").write_text("\n".join(lines))
    print(f"\nWrote REFERENCES.md ({num}/{n_tot} verified citations, 0 title-keyword mismatches) and data/verified_references.json!")


if __name__ == "__main__":
    main()
