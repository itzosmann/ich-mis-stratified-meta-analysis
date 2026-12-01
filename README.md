# Minimally Invasive Surgery Versus Open Craniotomy and Medical Management for Supratentorial Intracerebral Hemorrhage Stratified by Location and Comparator

**Author:** Muhammad Usman Ahmad  
**Affiliation:** Shihezi University (石河子大学), Shihezi, Xinjiang, China  
**Contact:** `20203114024@stu.shzu.edu.cn` · `dr.m.usman.ahmad@gmail.com`  
**Repository:** `https://github.com/itzosmann/ich-mis-stratified-meta-analysis`

## Overview

This repository houses the extracted 2×2 contingency table dataset, PRISMA screening records, DerSimonian–Laird random-effects synthesis engine, and PRISMA 2020 checklist for a comparator- and location-stratified systematic review and meta-analysis of supratentorial intracerebral hemorrhage (`ICH`) surgery. Full-text verified primary studies (`MISICH`, `STICH II`, `SWITCH`, `Ye 2025`, `Ding 2025`, `Hashimoto 2026`) are pooled quantitatively, separately from subscription-restricted contextual RCTs (`ENRICH`, `MISTIE III`, `MIND`) synthesized qualitatively from peer-reviewed secondary tables to avoid imputation.

## Principal Quantitative Results

- **Deep vs. Lobar Divergence Over Craniotomy (`MISICH`, `N = 651`):** Minimally invasive endoscopy/navigated aspiration doubled 6-month favorable functional independence (`mRS 0–2`) over small-bone flap craniotomy (`33.0%` vs. `22.2%`, `OR 1.73`, `p = 0.005`), concentrated in **deep basal ganglia/thalamic ICH** (`29.4%` vs. `14.8%`, `OR 2.40`, `95% CI 1.48–3.88`, `p = 0.0004`), whereas superficial lobar recovery showed functional parity (`48.2%` vs. `51.2%`, `OR 0.89`, `p = 0.754`).
- **Perioperative Respiratory & Rebleeding Safety:** Pooled acute pneumonia fell by `46%` (`k = 2`, `OR 0.54`, `95% CI 0.38–0.77`, `p = 0.0006`, `I² = 0%`) without excess postoperative rebleeding (`k = 3`, `4.9%` vs. `5.2%`, `OR 0.93`, `p = 0.833`, `I² = 0%`) or 180-day mortality difference vs. craniotomy (`OR 1.06`, `p = 0.795`, `I² = 0%`).
- **Surgery vs. Medical Management Mortality:** Pooled RCT survival benefit across `STICH II` + `SWITCH` (`N = 786`) yielded a `33%` reduction in 180-day mortality (`17.8%` vs. `24.5%`, `OR 0.67`, `95% CI 0.47–0.94`, `p = 0.022`, `I² = 0%`).

## Repository Contents

```text
.
├── LICENSE
├── README.md
├── requirements.txt
├── checklists/
│   └── reporting_checklist_PRISMA2020.md
├── data/
│   ├── extraction_sheet.csv
│   ├── meta_analysis_summary.json
│   └── screening_records.csv
└── scripts/
    └── analyze_ich_mis_meta.py
```

## Reproducibility Usage

```bash
pip install -r requirements.txt

# Recompute all 5 DerSimonian-Laird random-effects models & 14 exact 2x2 strata
python3 scripts/analyze_ich_mis_meta.py
```

## License

Analysis code is licensed under the **MIT License** ([LICENSE](LICENSE)). Extracted aggregate contingency tables and screening logs are shared under **CC BY 4.0**. Full-text third-party publisher articles are excluded for copyright compliance.
