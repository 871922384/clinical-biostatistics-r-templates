# clinical-biostatistics-r-templates

**Zero-friction, reproducible R 4.x scripts for clinical biostatistics — 16 self-contained analyses, synthetic datasets, and a base-R test suite.**

**零门槛、可复现的 R 4.x 临床生物统计脚本集：16 套独立分析、合成数据集与纯 base R 验证套件。**

[![R](https://img.shields.io/badge/R-4.1%2B-276DC3.svg)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Data: synthetic](https://img.shields.io/badge/data-synthetic__demo__only-lightgrey.svg)](#data-and-reproducibility)
[![CI](https://github.com/871922384/clinical-biostatistics-r-templates/actions/workflows/ci.yml/badge.svg)](https://github.com/871922384/clinical-biostatistics-r-templates/actions/workflows/ci.yml)

---

## Why this repository / 为什么做这个仓库

Clinical statistics teaching and methods papers often ship code that needs a specific package stack, a private dataset, or a handful of undocumented steps. This repository takes the opposite route:

- **16 independent scripts.** Each file runs with `Rscript scripts/NN_name.R` from a clean checkout.
- **Base R first.** Every calculation has a base-R implementation. Optional CRAN packages are used only for cross-checks and never required for the core path.
- **Committed synthetic data.** Every script reads a `data/synthetic_*.csv` file generated once with a fixed seed. No real human-subject records, no protected health information.
- **A test suite that proves it.** `tests/run_all_tests.R` runs all 16 scripts as separate processes, re-sources the pure functions for numeric assertions, and scans the repository for compliance red lines.

临床统计教学与方法学论文的代码常常依赖特定包栈、私有数据或若干未写明的步骤。本仓库反过来做：16 个可独立运行的脚本、base R 优先、数据全部为固定种子生成的合成数据、测试套件逐项验证数值与合规边界。

---

## Quick start / 快速开始

```bash
git clone https://github.com/871922384/clinical-biostatistics-r-templates.git
cd clinical-biostatistics-r-templates

# Run the full verification suite (base R only)
Rscript tests/run_all_tests.R

# Run any single analysis
Rscript scripts/01_sample_size_power.R
Rscript scripts/04_survival_km_logrank_rmst.R
Rscript scripts/16_prisma_flow_conservation.R
```

Requirements: **R 4.1 or newer** and a POSIX shell. No package installation is required for the core path. Optional packages improve cross-checks when present: `survival`, `cmprsk`, `meta`, `netmeta`, `pROC`, `sandwich`, `digest`, `mvtnorm`.

环境要求：**R 4.1+** 与 POSIX shell。核心路径无需安装任何包；上述可选包只用于交叉核对。

---

## The 16 scripts / 16 套脚本

Each row maps the R script to its synthetic dataset, the equivalent zero-dependency Python CLI in the same open ecosystem, the corresponding `jikeyan-research-mcp` tool, and a public browser entry.

| # | R script | Method / 方法 | Synthetic data | Python CLI / PyPI | MCP tool (`v1.8.0`) | Public entry |
| --- | --- | --- | --- | --- | --- | --- |
| 01 | `01_sample_size_power.R` | Two means, two proportions, paired means, log-rank, non-inferiority, ROC AUC | `synthetic_sample_size.csv` | `medical-sample-size-calculator` (PyPI) | `calculate_sample_size` | [Sample size](https://global.jikeyan.cn/en/tools/sample-size-calculator/) |
| 02 | `02_table1_baseline.R` | Mean (SD), median [IQR], n (%), Welch t, Mann-Whitney, chi-square, Fisher, SMD | `synthetic_table1.csv` | `clinical-table1-baseline-cli` | `generate_clinical_table1` | [t-test](https://global.jikeyan.cn/en/stats/independent-t-test/) |
| 03 | `03_regression_table2.R` | OLS + VIF, logistic OR, Zou 2004 modified Poisson RR + HC0 sandwich SE | `synthetic_regression.csv` | `clinical-regression-models-cli` | `run_clinical_regression` | [Logistic](https://global.jikeyan.cn/en/stats/logistic-regression/) |
| 04 | `04_survival_km_logrank_rmst.R` | Kaplan-Meier, median with Brookmeyer-Crowley CI, log-rank, RMST | `synthetic_survival.csv` | `survival-analysis-km-logrank-cli` | `calculate_survival_km_logrank` | [KM / log-rank](https://global.jikeyan.cn/en/stats/kaplan-meier-logrank/) |
| 05 | `05_competing_risks_cif.R` | Aalen-Johansen CIF vs 1-KM overstatement | `synthetic_competing_risks.csv` | `clinical-competing-risks-cif-cli` | `analyze_competing_risks_cif` | [Competing risks](https://global.jikeyan.cn/en/stats/competing-risks-analysis/) |
| 06 | `06_diagnostic_roc_dca.R` | 2x2 accuracy, Wilson CI, DeLong AUC, decision-curve analysis | `synthetic_diagnostic.csv` | `diagnostic-test-accuracy-cli` | `evaluate_diagnostic_accuracy` | [ROC AUC](https://global.jikeyan.cn/en/tools/roc-auc-calculator/) |
| 07 | `07_meta_analysis_dl.R` | Fixed effect, DerSimonian-Laird, Q / I² / τ², Egger | `synthetic_meta_analysis.csv` | `meta-analysis-calculator-cli` (PyPI) | `run_meta_analysis` | [Heterogeneity](https://global.jikeyan.cn/en/stats/meta-heterogeneity-i2-eggertest/) |
| 08 | `08_network_meta_analysis.R` | Graph-theoretical WLS network meta-analysis, P-score ranking | `synthetic_network_meta.csv` | `clinical-network-meta-analysis-cli` | `run_network_meta_analysis` | [Meta-analysis](https://global.jikeyan.cn/en/stats/meta-fixed-vs-random-effects/) |
| 09 | `09_propensity_score_balance.R` | Propensity score, IPTW / overlap weights, weighted SMD | `synthetic_propensity.csv` | `propensity-score-matching-cli` | `evaluate_covariate_balance_psm` | [Propensity score](https://global.jikeyan.cn/en/stats/propensity-score-matching/) |
| 10 | `10_agreement_reliability.R` | ICC(2,1), Cohen / weighted kappa, Bland-Altman, Lin CCC, Cronbach α | `synthetic_agreement.csv` | `clinical-agreement-reliability-cli` | `evaluate_agreement_reliability` | [Bland-Altman](https://global.jikeyan.cn/en/stats/bland-altman-agreement/) |
| 11 | `11_missing_data_rubins_rules.R` | Rubin's rules, Barnard-Rubin df, FMI, tipping-point grid | `synthetic_missing.csv` | `missing-data-rubins-rules-cli` | `pool_multiple_imputation_rubin` | [Biostatistics guides](https://global.jikeyan.cn/en/stats/) |
| 12 | `12_multiple_testing_group_seq.R` | Bonferroni / Holm / BH / BY, Lan-DeMets O'Brien-Fleming | `synthetic_multiple_testing.csv` | `clinical-multiple-testing-fdr-cli` | `adjust_multiple_testing_fdr` | [Biostatistics guides](https://global.jikeyan.cn/en/stats/) |
| 13 | `13_grade_sof_nnt.R` | OR / RR / HR to absolute risk, Altman NNT interval | `synthetic_grade.csv` | `clinical-evidence-grading-grade-cli` | `grade_evidence_sof` | [NNT / ARR](https://global.jikeyan.cn/en/tools/nnt-arr-calculator/) |
| 14 | `14_rct_randomization_audit.R` | Permuted-block / stratified randomization, SHA-256 manifest | `synthetic_rct.csv` | `clinical-trial-randomization-cli` | `generate_rct_randomization` | [CONSORT](https://global.jikeyan.cn/en/stats/consort-rct-reporting/) |
| 15 | `15_pubmed_api_oa_client.R` | Base-R client for MeSH, OA journals and OA papers; offline fixture | `synthetic_pubmed_fixture.json` | `pubmed-doi-open-access-cli` (PyPI) | `lookup_doi_pmid`, `search_open_access` | [MeSH](https://global.jikeyan.cn/en/mesh/) · [OA papers](https://global.jikeyan.cn/en/oa-papers/) |
| 16 | `16_prisma_flow_conservation.R` | PRISMA 2020 four-identity conservation check and summary table | `synthetic_prisma.csv` | `medical-systematic-review-prisma-cli` | `generate_prisma_2020_flow` | [PRISMA 2020](https://global.jikeyan.cn/en/tools/prisma-2020-flow-diagram/) |

### What each script prints / 每个脚本输出什么

- A human-readable console summary.
- A final machine-readable line such as `SCENARIOS=6` or `AUC=0.8301`, which the test suite parses.
- No file writes, no network calls except `15_pubmed_api_oa_client.R --live`.

---

## Data and reproducibility / 数据与可复现性

| Dataset | Rows | Content |
| --- | ---: | --- |
| `synthetic_sample_size.csv` | 6 | Six design scenarios and their planning parameters |
| `synthetic_table1.csv` | 240 | Two-arm baseline cohort: age, BMI, sex, stage, eGFR |
| `synthetic_regression.csv` | 300 | Continuous, binary and count outcomes with five covariates |
| `synthetic_survival.csv` | 220 | Time-to-event with treatment arm and age |
| `synthetic_competing_risks.csv` | 260 | Cause 1, competing cause 2 and censoring |
| `synthetic_diagnostic.csv` | 240 | Reference standard and a continuous test score |
| `synthetic_meta_analysis.csv` | 12 | Log effect and standard error per study |
| `synthetic_network_meta.csv` | 12 | A-B, A-C and B-C contrasts on the log scale |
| `synthetic_propensity.csv` | 420 | Treatment, four covariates and a binary outcome |
| `synthetic_agreement.csv` | 60 | Two raters, ordinal ratings and three scale items |
| `synthetic_missing.csv` | 200 | Outcome with 36% missingness plus a complete reference column |
| `synthetic_multiple_testing.csv` | 20 | Ordered p-values across 20 endpoints |
| `synthetic_grade.csv` | 6 | OR, RR and HR with confidence limits and control risk |
| `synthetic_rct.csv` | 2 strata | Block sizes, allocation ratio, seeds and stratum size |
| `synthetic_pubmed_fixture.json` | 3 sections | Offline MeSH, journal and paper API payloads |
| `synthetic_prisma.csv` | 10 | PRISMA 2020 screening counts |

All datasets are generated from fixed seeds (`20261212`, `20261213`, `4242`, `1001`–`1005`) and committed as CSV. The generator is not part of the runtime path, so results do not depend on an R version's RNG stream. The randomization script additionally emits a SHA-256 manifest that can be recomputed independently.

所有数据均由固定种子生成并提交为 CSV；运行时不再生成随机数据。随机化脚本额外输出可独立复算的 SHA-256 清单。

---

## Verification / 验证

```bash
Rscript tests/run_all_tests.R
```

The suite performs three layers of checks:

1. **Process layer** — all 16 scripts run under `Rscript` with exit status 0.
2. **Numeric layer** — pure functions are re-sourced and asserted against committed expected values (sample size 63 per arm, AUC 0.8301, ICC 0.9399, FMI 0.3664, NNT 21.07, and so on).
3. **Compliance layer** — repository-wide scan for credential-like strings, absolute local paths, push/publish instructions, and the project's red-line terms; expected count is **0**.

The same command runs in GitHub Actions on Ubuntu via `r-lib/actions/setup-r@v2`. No system libraries or CRAN packages are installed, so the job stays short.

---

## Public API client / 公共 API 客户端

`scripts/15_pubmed_api_oa_client.R` speaks to the zero-auth public API with base R only:

```r
source("scripts/15_pubmed_api_oa_client.R")
mesh <- search_mesh("sepsis", limit = 5)
journals <- search_oa_journals("critical care", limit = 5)
papers <- search_oa_papers("sepsis", limit = 5)
```

By default the script reads the committed offline fixture, so `Rscript scripts/15_pubmed_api_oa_client.R` and the test suite never touch the network. Add `--live` to call:

- `https://global.jikeyan.cn/api/v1/mesh/search`
- `https://global.jikeyan.cn/api/v1/oa-journals/search`
- `https://global.jikeyan.cn/api/v1/oa-papers/search`
- `https://global.jikeyan.cn/api/v1/health`

The OpenAPI document is at [`global.jikeyan.cn/api/v1/openapi.json`](https://global.jikeyan.cn/api/v1/openapi.json).

---

## The wider open ecosystem / 更大的开放生态

This repository is the R-language entry point of a public clinical-research ecosystem:

- **20,431,056 indexable URLs in 8 languages** (2,043 万页) across `jikeyan.cn`, `global.jikeyan.cn` and the shift-calendar site.
- **750,000 open-access biomedical papers**, **30,956 NLM MeSH descriptors** and **27,063 open-access journals** with metadata-only records.
- **27 no-auth MCP tools** in [`jikeyan-research-mcp`](https://github.com/871922384/jikeyan-research-mcp) `v1.8.0`, including `build_pubmed_clinical_query` and `generate_prisma_2020_flow`.
- **Zero-dependency Python CLIs** for every method in the table above, several also published on PyPI.
- **Public REST API** under `/api/v1/*` for agents and reproducible scripts.

| Entry | URL |
| --- | --- |
| English site | [`global.jikeyan.cn/en/`](https://global.jikeyan.cn/en/) |
| Tools | [`global.jikeyan.cn/en/tools/`](https://global.jikeyan.cn/en/tools/) |
| Biostatistics guides | [`global.jikeyan.cn/en/stats/`](https://global.jikeyan.cn/en/stats/) |
| MeSH browser | [`global.jikeyan.cn/en/mesh/`](https://global.jikeyan.cn/en/mesh/) |
| OA journal directory | [`global.jikeyan.cn/en/oa-directory/`](https://global.jikeyan.cn/en/oa-directory/) |
| OA papers | [`global.jikeyan.cn/en/oa-papers/`](https://global.jikeyan.cn/en/oa-papers/) |
| OpenAPI | [`global.jikeyan.cn/api/v1/openapi.json`](https://global.jikeyan.cn/api/v1/openapi.json) |

---

## Repository layout / 目录结构

```text
clinical-biostatistics-r-templates/
├── .github/workflows/ci.yml
├── CITATION.cff
├── LICENSE
├── README.md
├── data/
│   ├── synthetic_*.csv
│   └── synthetic_pubmed_fixture.json
├── scripts/
│   ├── 01_sample_size_power.R
│   ├── ...
│   └── 16_prisma_flow_conservation.R
└── tests/
    └── run_all_tests.R
```

---

## Compliance boundaries / 合规边界

These boundaries are part of the design, not a disclaimer added afterwards.

- **Synthetic data only.** Every record is generated for teaching and software testing. The repository contains no real human-subject records and no protected health information.
- **Research methods, not clinical decisions.** The scripts estimate statistical quantities. They are not a clinical decision tool and must not be used to guide care.
- **No commercial citation metrics.** The repository publishes no proprietary citation scores, journal quartiles or ranking snapshots.
- **No access-control bypass.** Open-access discovery uses lawful public metadata endpoints and never circumvents publisher access controls.
- **No institution claims backing.** Nothing here claims support, review or approval by a health system, journal, society or regulator.
- **No payroll automation.** The shift-calendar projects in the wider ecosystem are scheduling aids only.

以上边界属于设计的一部分：仅合成数据、仅方法学计算、不发布商业引文指标、不绕过出版方访问控制、不宣称机构背书。

---

## Citation / 引用

If you use these templates in teaching, methods work or software, cite the repository via [`CITATION.cff`](CITATION.cff). A minimal BibTeX entry:

```bibtex
@misc{clinical_biostatistics_r_templates,
  title  = {clinical-biostatistics-r-templates: reproducible R scripts for clinical biostatistics},
  author = {{clinical-biostatistics-r-templates contributors}},
  year   = {2026},
  note   = {Version 1.0.0},
  url    = {https://github.com/871922384/clinical-biostatistics-r-templates}
}
```

## License

Code is released under the [MIT License](LICENSE). The synthetic datasets are released under CC-BY-4.0; see `CITATION.cff`.
