# Synthetic datasets / 合成数据集

Every file in this directory is generated for teaching and software testing.
The marker `synthetic_demo_only` applies to all rows: there are no real
human-subject records and no protected health information.

| File | Used by | Key columns |
| --- | --- | --- |
| `synthetic_sample_size.csv` | 01 | `scenario`, `delta`, `sd`, `p1`, `p2`, `auc`, `hazard_ratio`, `event_rate`, `margin` |
| `synthetic_table1.csv` | 02 | `group`, `age`, `bmi`, `sex`, `stage`, `egfr` |
| `synthetic_regression.csv` | 03 | `age`, `sex`, `bmi`, `treatment`, `comorbidity`, `y_binary`, `y_count`, `y_continuous` |
| `synthetic_survival.csv` | 04 | `arm`, `age`, `time`, `event` |
| `synthetic_competing_risks.csv` | 05 | `group`, `time`, `status` (0 censor, 1 cause 1, 2 competing) |
| `synthetic_diagnostic.csv` | 06 | `disease`, `score` |
| `synthetic_meta_analysis.csv` | 07 | `study`, `yi`, `sei` |
| `synthetic_network_meta.csv` | 08 | `study`, `treat1`, `treat2`, `yi`, `sei` |
| `synthetic_propensity.csv` | 09 | `treatment`, `age`, `sex`, `bmi`, `severity`, `outcome` |
| `synthetic_agreement.csv` | 10 | `rater1`, `rater2`, `ordinal1`, `ordinal2`, `item1`–`item3` |
| `synthetic_missing.csv` | 11 | `x`, `y` (with missing values), `y_complete_reference` |
| `synthetic_multiple_testing.csv` | 12 | `endpoint`, `p_value` |
| `synthetic_grade.csv` | 13 | `outcome`, `measure`, `effect`, `ci_low`, `ci_high`, `assumed_control_risk` |
| `synthetic_rct.csv` | 14 | `stratum`, `block_sizes`, `allocation_ratio`, `seed`, `n` |
| `synthetic_pubmed_fixture.json` | 15 | Offline MeSH, journal and paper payloads |
| `synthetic_prisma.csv` | 16 | `stage`, `n` |

The `y_complete_reference` column in `synthetic_missing.csv` exists only so a
reader can see the complete-data truth; the missing-data script does not use it
for imputation.
