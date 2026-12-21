*Conjecture `<NN>` · Virology Conjectures*

# Methods

`<Exact conjecture title>`

| Field | Value |
|---|---|
| Date | YYYY-MM-DD |
| Scope | Primary public data retrieval, statistical and structural analysis, fresh-context QC audit, and figure generation |

---

## Study design and falsifiable predictions

`<Partition the conjecture into independently testable predictions and state OS, hardware, and exact software or package versions.>`

---

## Public datasets and retrieval

| Dataset or resource | Accessions or identifiers | Role in analysis | Local archive |
|---|---|---|---|
| `<Dataset 1>` | `<Exact accessions / PDB / GEO / MaveDB IDs>` | `<Primary panel / negative control / wet-lab overlay>` | `data/...` |

---

## Analytical pipelines

### 1. `<Primary pipeline or algorithm>`
`<Exact parameters, thresholds, alignment and phylogeny models, coordinate mappings, and negative controls.>`

---

## Statistical analysis

`<Exact statistical tests, covariate controls, jackknife or sensitivity checks, and multiple-testing corrections.>`

---

## Fresh-context QC audit log

| Audit check | Initial flag | Resolution | Status |
|---|---|---|---|
| `<e.g., Coordinate offset / saturation / homology bleed>` | `<What the audit caught>` | `<How it was fixed or bounded>` | Resolved / Caveat |

---

## Figure generation

All figures (`figures/*.png` at 300 DPI and vector `figures/*.svg`) were generated from curated outputs using `scripts/make_figures.py` and `../style/figure_style.py` via `uv run --with matplotlib --with numpy`.

---

## Session and compute telemetry

| Metric | Pilot discovery | Fresh-context QC and publication |
|---|---|---|
| Dates and models | | |
| Wall-clock time | | |
| Quota or token usage | | |
| Disk footprint | | |

---

## Code, data manifest, and reproducibility

| File | Role |
|---|---|

```bash
# Re-run analysis and regenerate figures
uv run --with matplotlib --with numpy python3 conjecture-<NN>-<slug>/scripts/make_figures.py
```
