# Conjecture #<NN>: <Crisp, Falsifiable Biological Claim>

**Date:** YYYY-MM-DD  
**Domain:** <e.g., Mammalian Host–Virus Arms Races / Viral Structural Allostery / RNA Innate Immunity>  
**Confidence:** <High / Moderate / Low — optionally split by empirical vs. mechanistic sub-claims, e.g., High (empirical) · Moderate (mechanism; requires wet-lab testing)>  
**Scope:** Computational discovery & primary-data stress-test. Full algorithmic, statistical, QC audit, and telemetry details are in [METHODS.md](METHODS.md); live API-verified bibliography in [REFERENCES.md](REFERENCES.md).

---

## The Conjecture & Significance If True

- **Core claim:** <2–3 sentences stating the exact falsifiable biological claim.>
- **Why it matters if true:** <2–3 sentences explaining what mechanism, prevailing assumption, or broader question in evolutionary virology changes.>
- **Prior-art boundary (what is known vs. what is new):** <Explicitly separate well-established prior facts/positive controls from the genuinely novel claim.>

### Confidence by Claim

| Sub-Claim | Confidence | Empirical Basis & Boundaries |
|---|---|---|
| **1. <Primary empirical finding>** | **High** / **Moderate** / **Low** | <Concise primary-data evidence and key controls> |
| **2. <Secondary empirical finding>** | **High** / **Moderate** / **Low** | <Concise primary-data evidence and key controls> |
| **3. <Specific biochemical mechanism>** | **Moderate (requires wet-lab testing)** | <Structural/comparative support and explicit mechanistic boundaries> |

---

## Summary of Primary-Data Evidence

| Test / Control | Primary Dataset / Source | Key Quantitative Result | Implication |
|---|---|---|---|
| <Test 1> | <Accessions / PDB / GEO> | <Measured effect size, N, P-value> | <Supports / bounds claim> |

---

## Key Findings

### 1. <Finding heading>
- **<Lead-in>:** <Concise, primary-data-backed finding.>

![Figure 1](figures/fig1_example.png)
*Figure 1. <One-sentence visual takeaway.>*

---

## Decisive Experimental Tests

1. **<Experiment 1>:** <Concrete, falsifiable wet-lab or orthogonal assay — exact construct/mutant, control, and outcome that would confirm or refute the conjecture.>
2. **<Experiment 2>:** <Second independent test.>

---

## Remaining Open Caveats

1. **<Limitation 1>:** <Honest statement of what computational data alone cannot settle.>

---

## Repository Contents

- [`METHODS.md`](METHODS.md) — Exhaustive Online Methods, exact accessions/parameters, independent fresh-context QC audit log, code/data manifest, and compute telemetry.
- [`REFERENCES.md`](REFERENCES.md) — 100% live PubMed/CrossRef-verified bibliography.
- [`figures/`](figures/) — Publication-grade 300-DPI PNG and vector SVG figures (`scripts/make_figures.py`).
- [`data/`](data/) — Curated primary sequence/structure tables and intermediate summaries.
- [`scripts/`](scripts/) — Reproducible analysis, QC, and figure-generation scripts.
