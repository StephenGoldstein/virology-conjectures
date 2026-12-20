# Methods

*Conjecture #<NN>: <Exact conjecture title>.*  
**Date:** YYYY-MM-DD  
**Scope:** Primary public data retrieval, statistical/structural analysis, independent fresh-context QC audit, and figure generation.

---

## Study design and falsifiable predictions

<Partition the conjecture into independently testable predictions and state OS, hardware, and exact software/package versions.>

---

## Public datasets and sequence/structure retrieval

| Dataset / Resource | Accessions / Identifiers | Role in analysis | Local archive |
|---|---|---|---|
| <Dataset 1> | <Exact accessions / PDB / GEO / MaveDB IDs> | <Primary panel / negative control / wet-lab overlay> | `data/...` |

---

## Analytical pipelines

### 1. <Primary pipeline / algorithm>
<Exact parameters, thresholds, alignment/phylogeny models, coordinate mappings, and negative controls.>

---

## Statistical analysis and modeling

<Exact statistical tests, covariate controls, jackknife/sensitivity checks, and multiple-testing corrections.>

---

## Independent fresh-context QC audit log

| Audit Check | Initial Result / Flag | Resolution | Status |
|---|---|---|---|
| <e.g., Coordinate offset / saturation / homology bleed> | <What the fresh-context audit caught> | <How it was fixed or bounded> | Resolved / Caveat |

---

## Figure generation

All publication figures (`figures/*.png` at 300 DPI and vector `figures/*.svg`) were generated programmatically from verified primary outputs using `scripts/make_figures.py` and the shared palette module `../style/figure_style.py` via `uv run --with matplotlib --with numpy`.

---

## Session and computational telemetry

| Metric | Pilot discovery (Night 1–2) | Fresh-context QC & graduation |
|---|---|---|
| Dates & models | | |
| Wall-clock time | | |
| Quota / token usage | | |
| Disk footprint | | |

---

## Code, data manifest, and reproducibility

| File | Type (LOC) | Role |
|---|---:|---|

```bash
# Re-run analysis and regenerate figures
uv run --with matplotlib --with numpy python3 conjecture-<NN>-<slug>/scripts/make_figures.py
```
