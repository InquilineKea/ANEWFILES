# FOXO3 variant gene expression lookup

[All projects](../README.md)

Do two variants in the longevity gene FOXO3 (rs2802292 and rs4945816) also change how active its neighbors are? The script asks the public GTEx database, which links variants to gene activity in human tissues.

**Answer in GTEx v8: only FOXO3 itself.**

| Variant | FOXO3 | SESN1 | HACE1 | ATG5 |
|---|---|---|---|---|
| rs2802292 | 1 tissue (pancreas) | none | none | none |
| rs4945816 | 1 tissue (cerebellar hemisphere) | none | none | none |

A "none" means that GTEx lists no significant link, not that an effect is ruled out. HACE1 and ATG5 are 2.5 to 3.8 million bases away, and GTEx's standard scan only pairs a gene with variants within 1 million, so it could not have shown a link to those two.

## Run it

```bash
python3 foxo3-variant-gene-expression-lookup/check_gtex_eqtl.py
```

It needs only Python and internet. It overwrites [`gtex_eqtl_results.json`](gtex_eqtl_results.json), the saved answer. If GTEx can't be reached, it still prints "negative result" and saves empty lists, so look for `ERROR` lines before trusting a rerun.

From the branch [`claude/check-gtex-eqtl-variants-em0bA`](https://github.com/InquilineKea/ANEWFILES/tree/claude/check-gtex-eqtl-variants-em0bA).
