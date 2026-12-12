# Templates / 模板

| File | Use |
| --- | --- |
| `clinical_report.qmd` | Quarto report that sources the R scripts and renders Table 1, survival and regression sections |
| `table1.md` | Markdown skeleton for a baseline characteristics table |
| `prisma_2020_flow.md` | Markdown skeleton and four conservation identities for a PRISMA 2020 flow summary |

The Quarto template assumes the working directory is the repository root.
Render it with:

```bash
quarto render templates/clinical_report.qmd
```

Quarto is optional. The 16 scripts and the test suite do not require it.
