# PRISMA 2020 flow summary / PRISMA 2020 流程摘要

Fill the counts from the review log, then run
`Rscript scripts/16_prisma_flow_conservation.R` against the same numbers.
The script checks four identities:

1. identified = database records + register records
2. screened = identified - duplicates removed
3. assessed = screened - excluded at title/abstract
4. included = assessed - excluded at full text

| Stage | n |
| --- | ---: |
| Records identified from databases |  |
| Records identified from registers |  |
| Duplicates removed |  |
| Records screened |  |
| Records excluded |  |
| Reports sought for retrieval |  |
| Reports not retrieved |  |
| Reports assessed for eligibility |  |
| Reports excluded |  |
| Studies included in review |  |

Keep the arithmetic visible. A flow diagram with a broken identity is a
reporting error, not a rounding difference.
