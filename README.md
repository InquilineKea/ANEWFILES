# ANEWFILES

Eleven smaller projects, each in its own folder: physics simulators, brain games, cell atlases, and a few reviews and archives. They share nothing but the repo, so you can open any one without the rest.

**[Outline of everything inside](OUTLINE.md):** every page, report, analysis and data set, with what it shows and how the projects connect.

## Open in a browser

| Project | What it is |
|---|---|
| [Twisted kagome simulators](twisted-kagome-simulators/README.md) | Two 3D physics pages: stack and twist kagome lattices, and watch Weyl nodes, flat bands and magnetism respond. Comes with checks of its own claims. |
| [Brain age games](brain-age-games/README.md) | Seven short brain games on a cartoon island that add up to one estimated brain age. |
| [Biological age control simulator](biological-age-control-simulator/README.md) | Treats aging as a steering problem: how hard is it to push a body back to normal function before a deadline? |

GitHub shows the code of an HTML page instead of running it. Download the page and open the file in your browser.

## Data analyses

| Project | What it is |
|---|---|
| [Mouse brain cell atlas](mouse-brain-cell-atlas/README.md) | Four analyses of millions of mouse brain cells: [where each type sits](mouse-brain-cell-atlas/cell-types-by-region/README.md), [what changes with age](mouse-brain-cell-atlas/changes-with-age/README.md), [how mixed the types are](mouse-brain-cell-atlas/cell-mixing-entropy/README.md), and [what feeds the hippocampus](mouse-brain-cell-atlas/hippocampus-innervation/README.md). |
| [Boston 311 complaints and pollution](boston-311-complaints-and-pollution/README.md) | Whether city complaints follow pollution, traffic, income or diversity across Boston, with maps. |
| [Human endothelial cell downloader](human-endothelial-cell-downloader/README.md) | Gathers human blood vessel lining cells across all ages into one file. The code is ready, but the real download has not been run. |
| [FOXO3 variant gene expression lookup](foxo3-variant-gene-expression-lookup/README.md) | Checks whether two longevity variants change the activity of FOXO3's neighbors. In GTEx, only FOXO3 itself shows up. |

## Reviews, experiments and archives

| Project | What it is |
|---|---|
| [Materials that compute: a review](materials-that-compute-review/README.md) | What holds up in two ChatGPT threads on lattices that route signals, with 17 numerical checks. |
| [ChatGPT on elegance and aging: a review](chatgpt-elegance-and-aging-review/README.md) | A fact check and [concept map](chatgpt-elegance-and-aging-review/concept-map.html) of a conversation that runs from elegant physics to the control of aging. |
| [Science agent team simulator](science-agent-team-simulator/README.md) | A toy model of specialist agents taking turns on a problem. |
| [CR Society forum thread](cr-society-forum-thread/README.md) | A saved 116-post discussion about the Calorie Restriction Society's site going down. |

There is also a [list of public GitHub repositories](github-repository-list/README.md) by subject, last reviewed in October 2026.

## Run the code

```bash
git clone https://github.com/InquilineKea/ANEWFILES.git
```

The clone is over 100 MB, mostly brain cell data. Each folder's README lists what its scripts need and where to run them from. Give each project its own Python environment, because they were never tested together.

## How far to trust it

- **AI assistance:** everything here was built with AI coding sessions from the owner's ideas and direction. The commit history does not separate out any hand-written part. The forum thread is other people's writing.
- **Kagome:** the [claim checks](twisted-kagome-simulators/analysis/README.md) list what holds, what partly holds and what failed.
- **Aging in the mouse brain:** the [report](mouse-brain-cell-atlas/changes-with-age/README.md) retracts an earlier result. Use the corrected one.
- **Human endothelial cells:** the sample file is synthetic.
- **Interactive pages:** they show models, not validated biology or physics.
- **Nothing here is peer reviewed.**

Until 29 December 2026 these projects sat on nine separate branches. [ORGANIZATION.md](ORGANIZATION.md) has the old names, the new ones, and how to bring in later work from a branch.
