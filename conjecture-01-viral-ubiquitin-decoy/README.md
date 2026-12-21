*Conjecture 01 · Virology Conjectures · 2026-12-20*

# Relaxed surface constraint in viral ubiquitins and convergent giant-virus `ΔGG` effectors

[**Interactive Supplement**](https://stephengoldstein.github.io/virology-conjectures/conjecture-01-viral-ubiquitin-decoy/interactive_supplement.html) · [**Methods and QC Log**](METHODS.md) · [**References (51)**](REFERENCES.md) · [**Data**](data/) · [**Scripts**](scripts/)

## The idea

Cellular ubiquitin barely changes over 1.5 billion years of eukaryotic evolution, yet yeast deep mutational scans (`Roscoe et al. 2013`, `Mavor et al. 2016`) showed that dozens of invariant surface positions tolerate mutation during normal growth and only cause defects under chemical stress. Comparing 151 non-redundant virus-encoded ubiquitins (`189` expanded) against those experimental fitness maps and `1UBQ` folding-stability data (`Tsuboyama et al. 2023`) turns horizontal viral capture into a natural evolutionary test.

Two patterns stand out. First, viral ubiquitins keep core folding stability and baseline conjugation sites intact, while relaxing constraint specifically at surface residues that matter only under cellular stress. Second, across three giant-virus families (*Marseilleviridae*, *Mimiviridae*, and *Mesomimiviridae*), viral ubiquitins independently lost their C-terminal `Gly75-Gly76` conjugation motif (`ΔGG`). Rather than decaying as pseudogenes, these `ΔGG` genes are actively transcribed, packaged into virions, and kept under strong purifying selection everywhere except the E1-binding face.

## Main findings

### 1. Viral ubiquitins split into `GG+` conjugators and giant-virus `ΔGG` proteins

- Most viral ubiquitins across dsDNA and RNA viruses keep the canonical `GG75-76` C-terminus needed for host conjugation (Pestivirus `Q65815` is a `G76S` polyprotein cleavage variant rather than a truncation).
- Across three giant-virus families (*Marseilleviridae*, *Mimiviridae*, and *Mesomimiviridae*), viral ubiquitins independently lost `Gly75-Gly76`, forming short conjugation-incompetent monomers (`33/33` *Marseilleviridae* genomes, `16` distinct *Mimiviridae* genomes, plus `FloV-SA2`). By contrast, *Pandoraviridae* encode longer `186-327 aa` `G76D` fusion proteins lacking `K48` and usually `I44`.
- On the `GG+` side, `R54K` (known in AcMNPV to generate DUB-resistant `K54` chains; `Negi et al. 2020`, `PDB 9WG9`) arose independently at least 6 times across 5 viral families (`19/143` core non-Pandora sequences vs. `0/143` `R→K` changes at `R42`, `R72`, or `R74`), with no GC3/AT-bias effect (`p = 0.759`).

![Figure 1](figures/fig1_panvirome_landscape_and_r54k.png)
*Figure 1. Distribution of `GG+`, `ΔGG`, `ΔG76`, and `G76D` viral ubiquitins (a), parallel `R54K` origins and GC3 control (b), solvent-exposed `K54` in USP2-AcMNPV `PDB 9WG9` (c), and per-site divergence across eukaryotes, viruses, and Asgard archaea (d).*

### 2. Viruses drop constraint at stress-only surface sites, independent of folding stability

- Focusing on the 34 strictly conserved eukaryotic surface positions (excluding the 8 polymorphic sites that account for all host-human ubiquitin differences), `GG+` viral ubiquitins mutate Mavor Tier 2 stress-only sites freely, matching neutral Tier 1 sites while sparing baseline-intolerant Tier 3 sites (`p = 0.0002`, and `p = 0.0028` after removing a single divergent *Yasminevirus* sequence).
- Experimental `1UBQ` folding stability (`Tsuboyama et al. 2023 ΔΔG`) does not explain this surface relaxation (`p = 0.736`). Controlling for both solvent exposure and `ΔΔG`, viral surface divergence still tracks yeast baseline fitness (`r = +0.74, p = 6.9 × 10⁻⁶`). Every viral clade still obeys folding stability inside the buried core.
- Pre-LECA Asgard archaeal ubiquitins (`n = 28`) show the opposite pattern. They do not track any cellular yeast condition on the surface (`p ≥ 0.39`) and align only with isolated E1 activation across all 75 sites (`p = 1.4 × 10⁻³`).

![Figure 2](figures/fig2_relaxed_stress_surface_constraint.png)
*Figure 2. Viral mutation across Mavor surface pleiotropy tiers with and without the *Yasminevirus* outlier (a), dissociation from Tsuboyama `1UBQ ΔΔG` (b), partial Spearman correlations across 7 yeast DMS datasets (c), and buried-core stability compliance across all 8 viral clades (d).*

### 3. Giant-virus `ΔGG` proteins preserve their non-E1 surface and 7 lysines while relaxing E1 contacts

- Deleting `Gly75-Gly76` shortens the C-terminus by `6-7 Å`, leaving `Arg74` `8.6 Å` short of ATP in the E1 channel (`4II3`, `2.90 Å`) while superposing clash-free onto human Rpn13 (`5V1Y`, `0.43 Å` RMSD).
- Across 24 unique *Marseilleviridae* CDS, codon models show strong gene-wide purifying selection (`ω = 0.047`) with focal relaxation at E1-exclusive surface sites (`p = 0.034` vs. non-interface surface; `p = 4.8 × 10⁻⁴` vs. the bio-clean UBD/Rpn13 interface). The UBD/Rpn13 patch is not significantly more constrained than non-interface surface (`p = 0.134`), so selection preserves the broader non-E1 surface rather than singling out Rpn13 alone.
- `Q49S` is restricted to `ΔGG` proteins virome-wide (`7/26` vs. `0/163`), altering E1 and DUB contacts while making zero contacts `≤ 4.0 Å` in human Rpn13. All 7 internal lysines remain tightly conserved (`1 N / 22 S`), and `K63`, `K11`, `K33`, and `K29` stay completely solvent-exposed (`ΔSASA = 0`) when docked to Rpn13.

![Figure 3](figures/fig3_dgg_decoy_3d_structure_and_selection.png)
*Figure 3. Ray-traced PyMOL views of *Marseilleviridae* `ΔGG` (`V9SDB1`) mapping `UBD14_bio` invariance (a), E1-face relaxation (b), 7-lysine geometry on Rpn13 `5V1Y` (c), and `ΔGG75-76`/`Q49S` in E1 `4II3` (`2.90 Å`) (d), paired with parametric codon LRTs including `NonIfSurf` controls (e) and matched-coordinate `5V1Y` 7-lysine `Nζ` SASA (f).*

### 4. These `ΔGG` loci are transcribed, packaged into virions, and N-terminally acetylated

- Published RNA-seq shows active transcription during infection, from Late expression in *Marseillevirus* T19 (`#58/457` genes, `5.5×` median) up to the top 1% of the genome in *Megavirus chilensis* (`#11/1,134`, `80×` median, Early-Intermediate).
- Four independent virion proteomics studies detect `ΔGG` proteins inside purified particles across *Noumeavirus*, *Melbournevirus* (`~12` copies/virion alongside the viral core DUB `MEL_206`, with no host ubiquitin quantified), *Megavirus*, and *Moumouvirus*. Both *Mimiviridae* virion proteins carry co-translational N-terminal `Ac-Ser2` acetylation, chemically blocking linear `Met1` polyubiquitination. CroV `ΔG76` is absent from virions.
- Genomic syntax rules out pseudogenes. All `33/33` *Marseilleviridae* genomes terminate cleanly at `Arg74*` across all three stop codons (`24 TAA, 8 TAG, 1 TGA`) with zero vestigial `GG` codons, conserved upstream `AAATATTT` promoters, and 3'-UTR hairpins, mirrored by conserved `AAAATTGA` promoters and `15-19 bp` hairpins across all `16` distinct *Mimiviridae* `ΔGG` genomes.

![Figure 4](figures/fig4_dgg_expression_synteny_and_genomics.png)
*Figure 4. RNA-seq time-courses for `MAR_ORF247` and `mchi_501` (a), Melbournevirus virion copy numbers and 4-study LC-MS/MS replication (b), *Marseilleviridae* and *Mimiviridae* locus syntax with N-terminal `Ac-Ser2` PTM (c), and live UniProt InterPro Ub-pathway repertoires across giant-virus families (d).*

## Confidence and caveats

| Claim | Confidence | Notes |
|---|---|---|
| Viral ubiquitins relax constraint at stress-only surface sites, independent of `ΔΔG` | **High** | Holds after removing the *Yasminevirus* outlier (`p = 0.0028`) and across `13/13` cutoffs, though yeast DMS is a cross-kingdom proxy and `Padhy 2023`/`Mavor 2018` raw tables were not openly mirrored. |
| Giant-virus `ΔGG` loci are expressed, packaged, purifying-selected non-conjugatable proteins | **High** | Supported by `33/33` *Marseilleviridae* and `16/16` *Mimiviridae* genomes, 4 virion proteomics studies, and `Ac-Ser2` MS/MS; the younger *Mimiviridae* crown lacks divergence to split UBD vs. E1 internally (`p = 1.00`), and CroV `ΔG76` is absent from virions. |
| Specific biochemical role as a competitive UBD/DUB/Rpn13/ESCRT inhibitor and/or poly-Ub acceptor | **Moderate (requires wet-lab testing)** | `UBD15_bio vs NonIfSurf` is null (`p = 0.134`) and the `I44` patch is shared by Rpn13, ESCRT/autophagy UBDs, and DUBs (including `MEL_206`). Also, `12.3` Late copies/virion of `MEL_221c` cannot bulk-titrate cytoplasmic proteasomes at entry (favoring a local core/factory role, unlike top-1% Early-Intermediate `mchi_501`), and the virion `K48` di-Gly peptide is identical to host Ub (`P49633`). |

## How to test this experimentally

1. **In vitro binding and chain-acceptance assays.** Test recombinant `V9SDB1` or `NMV_210` alongside `I44A`, `S49Q`, `K0` (all 7 lysines to Arg), and `+GG75-76` mutants for BLI/ITC binding to Rpn13, ESCRT/CUE/UIM UBDs, `MEL_206`, and USP7/USP2, E1 charging, and cell-free ubiquitination on `K63/K11/K33/K48`.
2. **In-amoeba knockout and tagged affinity-MS.** Generate an N-terminally tagged knock-in (keeping `Arg74*` intact) and deletion (`ΔMAR_ORF247` or `Δmg507`) in *A. castellanii* to identify *in vivo* host or viral binding partners and test for virus-unique di-Gly peptides on `ΔGG`.
3. **Yeast multi-stress competition of viral Tier-2 mutants.** Express `D32E`, `R54K`, `Q40S`, and a Tier-2 viral surface chimera as the sole ubiquitin in *S. cerevisiae* under baseline `DMSO` vs. chemical stresses to confirm baseline neutrality with stress-specific fitness loss.

## Prior work

Single-virus baculovirus ubiquitin biochemistry and DUB-resistant AcMNPV `K54` chains (`Guarino 1990`, `Haas et al. 1996`, `Negi et al. 2020`, `PDB 6KNA`/`9WG9`), Pestivirus polyprotein ubiquitin cleavage (`Tautz et al. 1993`), yeast ubiquitin DMS and `1UBQ` stability datasets (`Roscoe et al. 2013/2014`, `Mavor et al. 2016`, `Tsuboyama et al. 2023`), Asgard Ub-ESCRT origins (`Hatano et al. 2022`), and giant-virus ubiquitin-pathway enzymes and raw omics archives (`Xia et al. 2022`, `Thomy et al. 2024`, `Karki & Aylward 2025`, `Rodrigues et al. 2020`, `Bessenay et al. 2024`, `Alempic et al. 2024`, `Mühlberg et al. 2026`) all provide the foundation and positive controls here. Full-text PMC checks show no prior identification of giant-virus `ΔGG` truncation (`0` mentions of `MEL_221c` in `PMC13365592`, and `ΔGG` was missed in `Xia et al. 2022` and `Thomy et al. 2024`), `Ac-Ser2` M1-blocking, or pan-virome stress-only surface relaxation. Full citations, methods, datasets, and the 17-row fresh-context QC audit log are in [`METHODS.md`](METHODS.md) and [`REFERENCES.md`](REFERENCES.md).
