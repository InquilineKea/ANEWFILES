# Twisted kagome simulators

[All projects](../README.md) · [On the web](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/)

Two interactive 3D physics pages about the kagome lattice (corner-sharing triangles), and the code that checks what they claim.

| Page | What you can do with it |
|---|---|
| [`twisted-kagome-weyl-hyperlattice.html`](twisted-kagome-weyl-hyperlattice.html) | Stack and twist kagome layers, set the spins, and watch Weyl nodes, Fermi arcs and the Hall signal follow. |
| [`twisted-kagome-moire-bands.html`](twisted-kagome-moire-bands.html) | Pick a twist angle for two layers and see the electron bands, where the electrons sit, and when flat bands appear. It includes a magic-angle bench for graphene and kagome graphene. |

**Connects to:** the [materials that compute review](../materials-that-compute-review/REPORT.md#51-fluxes-mod-gauge-one-object-for-both-of-you), which is about the same loop phases that the lattice page displays.

## Open it

On the web: the [lattice page](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/twisted-kagome-weyl-hyperlattice.html) and the [bands page](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/twisted-kagome-moire-bands.html).
To run them on your own computer, download this folder and open either HTML file in a browser. Keep `gl3d.js` beside them, because both pages load it.
For single files that work alone, run `python3 build_pages.py`, which writes them to `dist/`.

## Check it

```bash
cd twisted-kagome-simulators
python3 analysis/check_claims.py --quick        # numpy only, about 15 seconds
python3 analysis/check_surface_states.py        # numpy and node
```

Run the commands from this folder. The other checks also need scipy, and some need Playwright with Chromium.

- [`analysis/`](analysis/README.md): the checks, with a verdict on each claim. Some hold, some partly hold and some failed, so read it beside the pages.
- [`agsci_tasks/`](agsci_tasks/README.md): two tasks for the AI-Scientist-v3 agent, which was run on the flat bands and on the Weyl detector. [What it found](agsci_tasks/RESULTS.md).

## Where newer work may be

This project is still being worked on in the branch [`claude/nice-cerf-umzz6k`](https://github.com/InquilineKea/small-experiments/tree/claude/nice-cerf-umzz6k). This folder is that branch as of 29 December 2026 (commit `dc2b548`).
To bring later commits in here, run this from the top of the repo:

```bash
git fetch origin
git merge -X subtree=twisted-kagome-simulators origin/claude/nice-cerf-umzz6k
```
