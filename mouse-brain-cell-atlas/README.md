# Mouse brain cell atlas

[All projects](../README.md)

Four analyses of the Allen Brain Cell Atlas, which is public data on millions of single mouse brain cells. Each has its own folder, with a report, the code, the results and the figures.

| Folder | Question | What came out |
|---|---|---|
| [`cell-types-by-region/`](cell-types-by-region/README.md) | Which cell types sit where, above all in the hippocampus and along blood vessels? | Maps from 3.7 million cells with real positions, all from one mouse. |
| [`changes-with-age/`](changes-with-age/README.md) | Does the mix of cells change with age? | Blood vessel lining cells and border macrophages lose share among non-neuronal cells. **This replaces an earlier result that was retracted.** |
| [`cell-mixing-entropy/`](cell-mixing-entropy/README.md) | Do cell types get more mixed together with age? | No dataset reachable at the time could test that directly. The nearest thing that could be tested went the other way. |
| [`hippocampus-innervation/`](hippocampus-innervation/README.md) | What feeds signals into each part of the hippocampus? | None of the modulatory cell bodies (dopamine, serotonin and others) sit inside it, so that input comes from far away. How dense the wiring is can't be read from this data. |

## Run it

The scripts need `numpy pandas scipy matplotlib`, and `anndata` for the `.h5ad` files. Run each one from inside its own folder, because it reads and writes files there.
The raw tables are not in the repo. `abc_fetch.py` downloads them:

```bash
cd mouse-brain-cell-atlas
python3 abc_fetch.py --list                                     # what is available
cd cell-types-by-region
python3 ../abc_fetch.py --dataset merfish                       # 1.6 GB
python3 abc_frequencies.py merfish_cells.csv
cd ../hippocampus-innervation
python3 ftu_innervation.py ../cell-types-by-region/merfish_cells.csv
```

Two gaps to know about before you rerun the age or entropy analyses:

- `abc_fetch.py` saves the age data as `aging_mouse_cells.csv`, while the scripts look for `aging_cells.csv`. Rename it, or pass the name where a script takes one.
- The scripts also read `cluster_mapping_pivot.csv` and `aging_cluster.csv`. No script here downloads those two.

`cell-mixing-entropy/` borrows its statistics code from `changes-with-age/`, so keep the two side by side.

From the branch [`claude/endothelial-atlas-download-7vk2je`](https://github.com/InquilineKea/ANEWFILES/tree/claude/endothelial-atlas-download-7vk2je).
