# Small experiments

**[Open the site](https://inquilinekea.github.io/small-experiments/)**, where every project has its own page.

Eleven projects, each in its own folder: physics simulators, brain games, cell atlases, city data, and a few reviews and archives. You can open any one without the rest.

- **[Outline of everything inside](OUTLINE.md):** every page, report, analysis and data set, with what it shows and how the projects connect.

## The projects

The ones with the most work behind them come first.

| Project | What it is | On the web |
|---|---|---|
| [Twisted kagome simulators](twisted-kagome-simulators/README.md) | Stack and twist kagome lattices, and watch Weyl nodes, flat bands and magnetism respond. Comes with checks of its own claims. | [page](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/), [lattice](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/twisted-kagome-weyl-hyperlattice.html), [bands](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/twisted-kagome-moire-bands.html) |
| [Mouse brain cell atlas](mouse-brain-cell-atlas/README.md) | Four analyses of millions of mouse brain cells: [where each type sits](mouse-brain-cell-atlas/cell-types-by-region/README.md), [what changes with age](mouse-brain-cell-atlas/changes-with-age/README.md), [how mixed the types are](mouse-brain-cell-atlas/cell-mixing-entropy/README.md), and [what feeds the hippocampus](mouse-brain-cell-atlas/hippocampus-innervation/README.md). | [page](https://inquilinekea.github.io/small-experiments/mouse-brain-cell-atlas/) |
| [Boston 311 complaints and pollution](boston-311-complaints-and-pollution/README.md) | Whether city complaints follow pollution, traffic, income or diversity across Boston. | [page](https://inquilinekea.github.io/small-experiments/boston-311-complaints-and-pollution/), [complaint map](https://inquilinekea.github.io/small-experiments/boston-311-complaints-and-pollution/boston_311_map.html), [income map](https://inquilinekea.github.io/small-experiments/boston-311-complaints-and-pollution/income_311_map.html) |
| [Brain age games](brain-age-games/README.md) | Seven short brain games on a cartoon island that add up to one estimated brain age. | [page](https://inquilinekea.github.io/small-experiments/brain-age-games/about.html), [play](https://inquilinekea.github.io/small-experiments/brain-age-games/) |
| [Biological age control simulator](biological-age-control-simulator/README.md) | Treats aging as a steering problem: how hard is it to push a body back to normal function before a deadline? | [page](https://inquilinekea.github.io/small-experiments/biological-age-control-simulator/about.html), [simulator](https://inquilinekea.github.io/small-experiments/biological-age-control-simulator/) |
| [Science agent team simulator](science-agent-team-simulator/README.md) | A toy model of specialist agents taking turns on a problem. | [page](https://inquilinekea.github.io/small-experiments/science-agent-team-simulator/) |
| [ChatGPT on elegance and aging: a review](chatgpt-elegance-and-aging-review/README.md) | A fact check of a conversation that runs from elegant physics to the control of aging. | [page](https://inquilinekea.github.io/small-experiments/chatgpt-elegance-and-aging-review/), [concept map](https://inquilinekea.github.io/small-experiments/chatgpt-elegance-and-aging-review/concept-map.html) |
| [Materials that compute: a review](materials-that-compute-review/README.md) | What holds up in two ChatGPT threads on lattices that route signals, with 17 numerical checks. | [page](https://inquilinekea.github.io/small-experiments/materials-that-compute-review/) |
| [Human endothelial cell downloader](human-endothelial-cell-downloader/README.md) | Gathers human blood vessel lining cells across all ages into one file. The code is ready, but the real download has not been run. | [page](https://inquilinekea.github.io/small-experiments/human-endothelial-cell-downloader/) |
| [FOXO3 variant gene expression lookup](foxo3-variant-gene-expression-lookup/README.md) | Checks whether two longevity variants change the activity of FOXO3's neighbors. In GTEx, only FOXO3 itself shows up. | [page](https://inquilinekea.github.io/small-experiments/foxo3-variant-gene-expression-lookup/) |
| [CR Society forum thread](cr-society-forum-thread/README.md) | A saved 116-post discussion about the Calorie Restriction Society's site going down. | [page](https://inquilinekea.github.io/small-experiments/cr-society-forum-thread/) |

There is also a [list of public GitHub repositories](github-repository-list/README.md) by subject, last reviewed in October 2026 ([page](https://inquilinekea.github.io/small-experiments/github-repository-list/)).

If you click an HTML file here, GitHub shows its code. The links in the last column open the pages themselves.

## Run the code

```bash
git clone https://github.com/InquilineKea/small-experiments.git
```

The clone is over 100 MB, mostly brain cell data. Each folder's README lists what its scripts need and where to run them from. Give each project its own Python environment, because they were never tested together.

## How far to trust it

- **AI assistance:** everything here was built with AI coding sessions from the owner's ideas and direction. The commit history does not separate out any hand-written part. The forum thread is other people's writing.
- **Kagome:** the [claim checks](twisted-kagome-simulators/analysis/README.md) list what holds, what partly holds and what failed.
- **Aging in the mouse brain:** the [report](mouse-brain-cell-atlas/changes-with-age/README.md) retracts an earlier result. Use the corrected one.
- **Human endothelial cells:** the sample file is synthetic.
- **Interactive pages:** they show models, not validated biology or physics.
- **Nothing here is peer reviewed.**

This repo was called ANEWFILES until 30 December 2026. [ORGANIZATION.md](ORGANIZATION.md) has the old names of the projects, the new ones, and how to bring in later work from a branch.
