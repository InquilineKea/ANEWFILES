# How this repo is organized

[All projects](README.md) · [Outline](OUTLINE.md)

One repo, one folder per project, all on `main`. Each folder has its own README.

The repo was called ANEWFILES until 30 December 2026. Old links to it still lead here, as long as no new repo takes that name.

At the top level, `index.html` is the web front page, `front-page-pictures/` holds its pictures (all taken from the projects), and `.nojekyll` tells GitHub Pages to serve the files as they are.

## The website

[The site](https://inquilinekea.github.io/small-experiments/) is served from `main`, so a push there updates it within a few minutes.

Each project's page sits in its own folder, as `index.html`, or as `about.html` where `index.html` is the game or simulator itself. These pages are written in `site/pages/` and put together by a script, so edit them there and then run:

```bash
python3 -m pip install numpy markdown
python3 site/build.py          # writes the pages
python3 site/check_links.py    # looks for broken links
```

Three pages are made from files elsewhere in the repo: the kagome claim checks, the AI-Scientist results and the repository list. Run the script again after those files change. The front page, `index.html` at the top level, is edited by hand.

## Old names and new names

| Was | Now | Source branch | As it was |
|---|---|---|---|
| Loose kagome pages, `analysis/`, `agsci_tasks/` | [`twisted-kagome-simulators/`](twisted-kagome-simulators/README.md) | `claude/nice-cerf-umzz6k` | [`dc2b548`](https://github.com/InquilineKea/small-experiments/tree/dc2b548) |
| `noggin-island/` | [`brain-age-games/`](brain-age-games/README.md) | `claude/zealous-ptolemy-5ta9rh` | [`6965ddd`](https://github.com/InquilineKea/small-experiments/tree/6965ddd) |
| `gramian-lab/` | [`biological-age-control-simulator/`](biological-age-control-simulator/README.md) | `claude/gramian-interactive-simulation-s90ud9` | [`cae2b43`](https://github.com/InquilineKea/small-experiments/tree/cae2b43) |
| Loose atlas files, `README_spatial.md` | [`mouse-brain-cell-atlas/cell-types-by-region/`](mouse-brain-cell-atlas/cell-types-by-region/README.md) | `claude/endothelial-atlas-download-7vk2je` | [`69b8eda`](https://github.com/InquilineKea/small-experiments/tree/69b8eda) |
| Loose atlas files, `README_aging.md` | [`mouse-brain-cell-atlas/changes-with-age/`](mouse-brain-cell-atlas/changes-with-age/README.md) | same branch | [`69b8eda`](https://github.com/InquilineKea/small-experiments/tree/69b8eda) |
| Loose atlas files, `README_entropy.md` | [`mouse-brain-cell-atlas/cell-mixing-entropy/`](mouse-brain-cell-atlas/cell-mixing-entropy/README.md) | same branch | [`69b8eda`](https://github.com/InquilineKea/small-experiments/tree/69b8eda) |
| Loose atlas files, `README_ftu.md` | [`mouse-brain-cell-atlas/hippocampus-innervation/`](mouse-brain-cell-atlas/hippocampus-innervation/README.md) | same branch | [`69b8eda`](https://github.com/InquilineKea/small-experiments/tree/69b8eda) |
| Loose atlas files, `README_endothelial.md` | [`human-endothelial-cell-downloader/`](human-endothelial-cell-downloader/README.md) | same branch | [`69b8eda`](https://github.com/InquilineKea/small-experiments/tree/69b8eda) |
| Loose Boston files | [`boston-311-complaints-and-pollution/`](boston-311-complaints-and-pollution/README.md) | `claude/explore-boston-data-mcp-UuLpd` | [`d10998c`](https://github.com/InquilineKea/small-experiments/tree/d10998c) |
| Loose GTEx script and result | [`foxo3-variant-gene-expression-lookup/`](foxo3-variant-gene-expression-lookup/README.md) | `claude/check-gtex-eqtl-variants-em0bA` | [`9950c95`](https://github.com/InquilineKea/small-experiments/tree/9950c95) |
| `computational-matter-zoo/` | [`materials-that-compute-review/`](materials-that-compute-review/README.md) | `claude/gifted-meitner-cppi8d` | [`df0859a`](https://github.com/InquilineKea/small-experiments/tree/df0859a) |
| `chatgpt-elegance-eval/` | [`chatgpt-elegance-and-aging-review/`](chatgpt-elegance-and-aging-review/README.md) | `claude/elegant-noether-tt38nx` | [`8531811`](https://github.com/InquilineKea/small-experiments/tree/8531811) |
| `agile-representation-ecosystem/` | [`science-agent-team-simulator/`](science-agent-team-simulator/README.md) | already on `main` | [`2029fe2`](https://github.com/InquilineKea/small-experiments/tree/2029fe2) |
| `crsociety_forum_thread.txt` | [`cr-society-forum-thread/`](cr-society-forum-thread/README.md) | already on `main`, and copied on every branch | [`2029fe2`](https://github.com/InquilineKea/small-experiments/tree/2029fe2) |
| `REPOSITORIES.md`, `repository-catalog.json` | [`github-repository-list/`](github-repository-list/README.md) | already on `main` | [`2029fe2`](https://github.com/InquilineKea/small-experiments/tree/2029fe2) |

## What the move changed

Each branch was merged with its full history, so `git log --follow` on a file still reaches its first commit. File names inside each project stayed the same, apart from READMEs.

Two scripts were edited so that they still find their files: `check_gtex_eqtl.py` now saves beside itself instead of to a fixed address, and `entropy_analysis.py` now looks in `changes-with-age/` for the code it borrows. No result, figure or data file was changed.

## Later work

The kagome project is still being worked on in its own branch. Bring later work in with a subtree merge:

```bash
git fetch origin
git merge -X subtree=twisted-kagome-simulators origin/claude/nice-cerf-umzz6k
```

Then run `python3 site/build.py`, because the page with the claim checks is made from that project's notes.

The atlas branch was split across several folders, so later work there needs to be moved by hand.

For new work, start from `main` and add a folder whose name says what the project does.
