# Virology Conjectures

Original, testable conjectures in evolutionary virology — generated on a lightweight autonomous daily computational bench, curated by an evolutionary virologist, and graduated only after independent fresh-context stress-testing and primary-data verification.

Sister repository to [**`StephenGoldstein/claude-conjectures`**](https://github.com/StephenGoldstein/claude-conjectures) (independent computational stress tests of Anthropic's [Claude Conjectures](https://conjectures.claude.com)).

---

## Philosophy & Scope

Anthropic's December 2026 *Claude Conjectures* release demonstrated large-scale agentic hypothesis generation across molecular biology (millions of leads filtered across broad swarms). This repository explores the complementary paradigm: **domain-specialist-in-the-loop discovery on a minimal local compute budget** (an autonomous nightly Gemini agent running on an 8 GB MacBook Air, spending ~1–2% weekly quota per scout), paired with strict editorial triage and fresh-context adversarial auditing.

Every entry published here:
- Makes a **specific, falsifiable claim** grounded exclusively in primary public biological data (NCBI RefSeq/GenBank, UniProt, RCSB PDB, AlphaFold DB, MaveDB, GEO/SRA) — never a speculative literature essay.
- States an explicit **qualitative confidence rating** (`High` · `Moderate` · `Low`, split by empirical vs. mechanistic sub-claims where appropriate, without false-precision percentages), **significance if true**, **decisive wet-lab or orthogonal test**, and **remaining open caveats**.
- Passes a **fresh-context adversarial QC pass** (re-running code from scratch, checking conceptual novelty vs. textbook physics, auditing confounders/artifacts, and verifying every citation live against PubMed/CrossRef).
- Archives reproducible code, curated primary data tables, publication-grade 300 DPI PNG + vector SVG figures, and full compute/token telemetry.

---

## Conjecture Index

| ID | Conjecture | Domain | Date | Confidence | Overview & Artifacts |
|---:|---|---|---|---|---|
| **#01** | [Selective Relaxation of Stress-Dependent Surface Constraint in Viral Ubiquitins and Convergent Conjugation-Incompetent Giant-Virus `ΔGG` Effectors](conjecture-01-viral-ubiquitin-decoy/README.md) | Pan-Virome Protein Evolution & Giant Viruses | 2026-12-20 | **High (empirical) · Moderate (mechanism)** | [Brief (`README`)](conjecture-01-viral-ubiquitin-decoy/README.md) · [Interactive Supplement](https://stephengoldstein.github.io/virology-conjectures/conjecture-01-viral-ubiquitin-decoy/interactive_supplement.html) · [Methods & QC Log](conjecture-01-viral-ubiquitin-decoy/METHODS.md) · [References (51/51)](conjecture-01-viral-ubiquitin-decoy/REFERENCES.md) · [Figures](conjecture-01-viral-ubiquitin-decoy/figures/) |

---

## Discovery Funnel (Radical Transparency)

Unlike black-box hypothesis catalogs, we track the full triage funnel from raw nightly computational scouts (`gemini_pilots/`) to graduated public conjectures:

| Stage | Count | Notes |
|---|---:|---|
| Autonomous nightly scouts completed | **14** | Across `20` successful nightly runs (`2026-11-26` to `2026-12-20`, plus `1` aborted run `2026-12-04` without a brief) |
| Cleanly falsified (`KILLED`) | **1** | `2026-12-06` viral proteolytic self-immunity — negative result documented transparently |
| Parked / banked locally pending editorial triage | **12** | Retained locally (`PITCH_TO_STEPHEN` candidates awaiting deep fresh-context audit or banked) |
| Graduated after deep fresh-context QC audit | **1** | **Conjecture #01** (`conjecture-01-viral-ubiquitin-decoy/`, graduated `2026-12-20`) |

---

## Repository Structure

```text
virology-conjectures/
├── LICENSE                         # MIT (code) + CC BY 4.0 (text and figures)
├── README.md                       # Master index, philosophy, funnel & conventions (this file)
├── style/
│   └── figure_style.py             # Shared journal figure palette, typography, and PNG/SVG saver
├── _template/                      # Starter templates for newly graduated conjectures
│   ├── README.md                   # Concise conjecture brief, confidence, figures & wet-lab test
│   ├── METHODS.md                  # Exhaustive Online Methods, QC audit log & telemetry
│   └── REFERENCES.md               # Live API-verified bibliography (PubMed / CrossRef)
└── conjecture-<NN>-<short-slug>/   # One self-contained directory per graduated conjecture
    ├── README.md                   # Claim, confidence, summary table, embedded figures, wet-lab test & caveats
    ├── METHODS.md                  # Full datasets, accessions, algorithms, QC log, manifest & telemetry
    ├── REFERENCES.md               # 100% PubMed/CrossRef-verified reference list
    ├── figures/                    # Publication-grade PNG (300 DPI) + editable SVG figures
    ├── data/                       # Curated primary sequences, alignments, and summary tables
    └── scripts/                    # Reproducible analysis, figure, and telemetry scripts
```

---

## Graduation & Fresh-Context QC Protocol

No autonomous pilot is published directly. Before graduating a candidate into `conjecture-<NN>-<short-slug>/`:

1. **Conceptual novelty audit:** Verify live against PubMed, EuropePMC, and bioRxiv that the *core biological mechanism* — not merely a narrow keyword in a new taxon — is genuinely novel, and strip or re-label any known textbook components explicitly as positive controls.
2. **Fresh-context adversarial stress-test:** Spin up an independent fresh-context QC audit to re-derive every headline statistic from primary data, hunt for annotation/alignment/saturation/confounder bugs, and document every caught artifact in `METHODS.md`.
3. **End-to-end reproducibility check:** Confirm every script in `scripts/` runs cleanly from primary/curated inputs and reproduces exact numbers in `README.md`.
4. **Shared journal figure style:** Regenerate all figures via `scripts/make_figures.py` importing `style/figure_style.py` (`uv run --with matplotlib --with numpy`) enforcing Nature/Science print conventions (`#ffffff` background, hairline `0.85 pt` axes, programmatic `>= 9 pt` minimum font check, bold lowercase panel letters `a`, `b`, `c`, frameless legends, and locked `#0a8a76` teal / `#c85228` vermilion / `#4c5b8c` indigo palette) saved as both 300-DPI PNG and vector SVG.
5. **100% API-verified bibliography:** Populate `REFERENCES.md` with every citation verified live against NCBI PubMed `esummary` and CrossRef HTTP 200 (zero citations from memory).
6. **Domain-expert sign-off & index update:** Stephen reviews the final `README.md`, `METHODS.md`, figures, and qualitative confidence ratings, then adds one row to the Conjecture Index above and updates the Discovery Funnel counts.

---

## License

Code is released under the **MIT License** and prose/figures under **CC BY 4.0** (see [`LICENSE`](LICENSE)). Primary public genomic, structural, and experimental datasets retain the licenses and attribution terms of their originating repositories.
