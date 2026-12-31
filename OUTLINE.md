# Outline

[Front page](README.md)

Everything in this repo from top to bottom: each project, what is inside it, and what it shows.
**On the web** opens a project's own page on [the site](https://inquilinekea.github.io/small-experiments/). The interactive pages are marked **page**.

**Contents**

- **Interactive:** [Twisted kagome simulators](#twisted-kagome-simulators) · [Brain age games](#brain-age-games) · [Biological age control simulator](#biological-age-control-simulator)
- **Data:** [Mouse brain cell atlas](#mouse-brain-cell-atlas) · [Boston 311 complaints and pollution](#boston-311-complaints-and-pollution) · [Human endothelial cell downloader](#human-endothelial-cell-downloader) · [FOXO3 variant gene expression lookup](#foxo3-variant-gene-expression-lookup)
- **Reviews, experiments and archives:** [Materials that compute](#materials-that-compute-a-review) · [ChatGPT on elegance and aging](#chatgpt-on-elegance-and-aging-a-review) · [Science agent team simulator](#science-agent-team-simulator) · [CR Society forum thread](#cr-society-forum-thread) · [List of repositories](#list-of-public-github-repositories)
- **[Threads that run across projects](#threads-that-run-across-projects):** loops, steering aging, agent teams, diversity, blood vessels, longevity

---

## Twisted kagome simulators

Folder: [`twisted-kagome-simulators/`](twisted-kagome-simulators/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/).** Two 3D physics pages about the kagome lattice, and the code that tests what they claim.

### The lattice page

**Page:** [`twisted-kagome-weyl-hyperlattice.html`](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/twisted-kagome-weyl-hyperlattice.html). A stack of kagome sheets you can twist, heat and rewire, with every readout linked back to the lattice.

- **Seven parts you can switch on, off or couple to each other:** kagome, moiré, Weyl, spins, hypergraph, sheaf and tensegrity. The page labels which are fitted to real crystals and which are invented.
- **19 starting points:**
  - Real crystals, simplified: Co₃Sn₂S₂ warming up, HoAgGe kagome ice cooling, FeSn with opposed sheets.
  - Everything at once: the full hyperlattice, an invented stack.
  - Toy models, such as frustrated Ising spins, kagome ice in a field, an XOR-SAT puzzle on the lattice, cables and struts, and floppy edge modes.
- **Readouts:** energy by term, an exact solution to compare with, a simulated neutron map, the Hall signal, Weyl nodes and Fermi arcs, tensegrity stress, sheaf cohomology, and the phase picked up around loops.
- **What it shows about real materials:** nothing was tuned to match ordering temperatures. Freeing the spins brings FeSn close to its measured value, partly by luck, and makes Co₃Sn₂S₂ worse.

### The moiré bands page

**Page:** [`twisted-kagome-moire-bands.html`](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/twisted-kagome-moire-bands.html). Pick a twist angle for two sheets and the page solves the whole repeating cell in your browser.

- **Eight starting points:** relaxed kagome graphene, held flat, older guessed values, spin–orbit, repulsion, the Mielke limit, the kagome magic angle, and a small angle.
- **What you see:** where the electrons sit, band surfaces in 3D, relaxed atom positions, Chern numbers, magnetism, what ARPES and STM would see, and a sweep over twist angles.
- **The magic-angle bench:** ten recipes for graphene and kagome graphene. Twist, squeeze, stretch, add sheets, lay it on hBN or turn the gate.
- **Three contests run on the page:** does a charge density wave win, does it beat a fractional Chern insulator, and do electrons mix spins and valleys?
- **What it shows:** at realistic settings the charge wave wins. Whether a magnetic field of about 5 tesla flips that is left open.

### The checks

Report: [Claim checks](twisted-kagome-simulators/analysis/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/analysis/).** Each claim is tested by a separate method and marked as holding, partly holding or failing.

- **[What each script checks](twisted-kagome-simulators/analysis/README.md#current-page-model):** the full table, with the last result.
- **[First model](twisted-kagome-simulators/analysis/README.md#first-model):** nine claims. One failed: flux does not remove the electrons' preference for AA spots.
- **[What the real materials do and do not reproduce](twisted-kagome-simulators/analysis/README.md#lattice-page-what-the-materials-do-and-do-not-reproduce):** ordering temperatures, spin waves and the Hall signal against measurements.
- **[Magic-angle bench](twisted-kagome-simulators/analysis/README.md#magic-angle-bench-what-it-does-and-does-not-reproduce):** graphene comes out flattest at 1.08° with nothing tuned.
- **[Charge density wave](twisted-kagome-simulators/analysis/README.md#charge-density-wave-what-the-solve-finds):** where the wave wins and where it melts.
- **[The wave against the fractional Chern insulator](twisted-kagome-simulators/analysis/README.md#the-wave-against-the-fractional-chern-insulator):** an exact solve on small patches. The wave wins at realistic settings.
- **[Electrons free to mix spins and valleys](twisted-kagome-simulators/analysis/README.md#electrons-free-to-mix-spins-and-valleys):** they stay together at realistic settings.
- **[Would a magnetic field help the rival?](twisted-kagome-simulators/analysis/README.md#would-a-magnetic-field-help-the-fractional-chern-insulator):** a cheap forecast, treated as open.
- **[What the background charge is counted from](twisted-kagome-simulators/analysis/README.md#what-is-the-background-charge-counted-from):** five choices. The winner at realistic settings never changes, but the border moves a lot.
- **[Against Parker et al.](twisted-kagome-simulators/analysis/README.md#our-settings-against-parker-et-al):** where this work and a published study differ, and how much comes from the shape of the patch.
- **[Twisted MoTe₂](twisted-kagome-simulators/analysis/README.md#twisted-mote-which-zero-field-results-survive-a-change-of-patch):** at one-third filling the winner changes with patch shape in 11 of 60 settings. At two-thirds it never does.

Saved results: [claim verdicts](twisted-kagome-simulators/analysis/claims_report.json) · [claims under the newer model](twisted-kagome-simulators/analysis/page_claims.json) · [Weyl detector, 44 test cases](twisted-kagome-simulators/analysis/weyl_detector_validation.json) · [exact Ising curves](twisted-kagome-simulators/analysis/exact_ising.json) · [MoTe₂ map, 240 solves](twisted-kagome-simulators/analysis/twisted_mote2_map.json)

### The AI-Scientist tasks

Two problems from these pages, packaged for the AI-Scientist-v3 agent: [setup](twisted-kagome-simulators/agsci_tasks/README.md) and [results](twisted-kagome-simulators/agsci_tasks/RESULTS.md). **[On the web](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/agsci_tasks/).**

- **[Red team](twisted-kagome-simulators/agsci_tasks/RESULTS.md#red-team-weyl-node-detector)** ([task](twisted-kagome-simulators/agsci_tasks/kagome_redteam/task.md)): find where the Weyl node detector is wrong. It found two real faults, both [since fixed](twisted-kagome-simulators/agsci_tasks/RESULTS.md#fix-applied-to-the-page), and it also inflated its own score by counting one fault many times.
- **[Flattest band](twisted-kagome-simulators/agsci_tasks/RESULTS.md#diversity-isolated-flat-moiré-band)** ([task](twisted-kagome-simulators/agsci_tasks/kagome_flatband/task.md)): find new ways to flatten a band. The best combined near-180° flux with a breathing distortion.
- **The agent's own programs:** [flat band](twisted-kagome-simulators/agsci_tasks/agent_programs/flatband_winner_program.py) and [red team](twisted-kagome-simulators/agsci_tasks/agent_programs/redteam_cycle3_program.py).

---

## Brain age games

Folder: [`brain-age-games/`](brain-age-games/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/brain-age-games/about.html).** **Page:** [`index.html`](https://inquilinekea.github.io/small-experiments/brain-age-games/index.html), titled "Noggin Island". Walk the island freely or hit the dice block and follow the loop.

- **Backward Digit Span** (Frontal Fortress): repeat digits in reverse. Working memory.
- **Digit Symbol Coding** (Parietal Plaza): match symbols to digits for 90 seconds. Processing speed.
- **Word Span** (Temporal Tavern): pick words back out in order, among decoys. Verbal memory.
- **Rotations** (Occipital Observatory): turned around, or a mirror image? Mental rotation.
- **Reaction Time** (Motor Strip Raceway): lights out, then a choice of four lamps. Response speed.
- **Stroop** (Prefrontal Lighthouse): name the ink, not the word. Inhibition.
- **Delayed Recall** (Brain Age statue, for the hippocampus): learn ten words, come back at least five minutes later. Episodic memory.
- **Meteor Dodging** (free roam): a bonus reaction score.
- **The result:** one brain age from all seven, a percentile for each game, and a panel on how the number is made. The age curves are rough and hand-fitted, so it's a party game.

---

## Biological age control simulator

Folder: [`biological-age-control-simulator/`](biological-age-control-simulator/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/biological-age-control-simulator/about.html).** **Page:** [`index.html`](https://inquilinekea.github.io/small-experiments/biological-age-control-simulator/index.html), titled "Restoration Gramian Lab". It asks how hard a body is to steer back to normal, instead of how damaged it is.

- **Interventions, each read from published studies into a toy model:**
  - Canagliflozin opens a second way for glucose to leave.
  - Hard intervals give a U-shaped cost: too soon and the body can't take another session, too late and the benefit has faded.
  - One short night moves the starting point more than it weakens the controls.
  - A sleep-deprived cortex has the same wiring and the same controls, but costs three times the effort.
- **Textbook cases:** weaker repair with a bigger Gramian, one drug on two axes, redundant drugs, and a frail body.
- **What you see:** the reachable region, the cheapest plan, doses over time, what a longer deadline buys, and which directions you can push against which you can measure.
- **On the page itself:** "What it is not", and the eight papers and one framework article behind the presets.

---

## Mouse brain cell atlas

Folder: [`mouse-brain-cell-atlas/`](mouse-brain-cell-atlas/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/mouse-brain-cell-atlas/).** Four analyses of the public Allen Brain Cell Atlas, with [one script](mouse-brain-cell-atlas/abc_fetch.py) to download the raw tables.

### Cell types by region

Report: [`cell-types-by-region/`](mouse-brain-cell-atlas/cell-types-by-region/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/mouse-brain-cell-atlas/cell-types-by-region/).** 3.7 million cells with real positions, from one mouse.

- **[Hippocampus](mouse-brain-cell-atlas/cell-types-by-region/README.md#cell-type-frequencies-in-hippocampus):** each subfield is led by the cell type anatomy says it should be, except thin CA2.
- **[Blood vessels](mouse-brain-cell-atlas/cell-types-by-region/README.md#endothelial-frequencies):** endothelial cells make up 5 to 11% of cells across the main brain divisions, highest in the medulla and pons.
- **[First spatial result](mouse-brain-cell-atlas/cell-types-by-region/README.md#a-first-spatial-result):** neurons cluster in layers, while vessel cells are spread almost at random.
- **[Age or position, not both](mouse-brain-cell-atlas/cell-types-by-region/README.md#the-agespace-trade-off-now-settled-empirically):** no dataset reachable at the time had positions and an age range.
- **Data:** [hippocampus cells](mouse-brain-cell-atlas/cell-types-by-region/abc_hippocampus.h5ad) (304,642) · [endothelial cells](mouse-brain-cell-atlas/cell-types-by-region/abc_endothelial.h5ad) (263,210) · [hippocampus percentages](mouse-brain-cell-atlas/cell-types-by-region/results_hpf_subclass_pct.csv) and [counts](mouse-brain-cell-atlas/cell-types-by-region/results_hpf_subclass_counts.csv) · [endothelial share by division](mouse-brain-cell-atlas/cell-types-by-region/results_endothelial_by_division.csv)

### Changes with age

Report: [`changes-with-age/`](mouse-brain-cell-atlas/changes-with-age/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/mouse-brain-cell-atlas/changes-with-age/).** 58 mice, young adult against about 18 months old.

- **[The correction](mouse-brain-cell-atlas/changes-with-age/README.md#the-confound-that-changed-the-answer):** neurons survive the lab step differently with age, which made other cells look as if they rose. Six of the first pass's findings disappear.
- **[What is left](mouse-brain-cell-atlas/changes-with-age/README.md#what-actually-changes-most-with-age):** among non-neuronal cells, endothelial cells fall from 10.0% to 7.6%, and border macrophages from 0.52% to 0.31%.
- **[What not to trust](mouse-brain-cell-atlas/changes-with-age/README.md#what-i-still-would-not-trust):** two age groups only, shares and not counts, and mouse only.
- **Figures:** [the correction](mouse-brain-cell-atlas/changes-with-age/fig5_confound.png) and [immune cells](mouse-brain-cell-atlas/changes-with-age/fig3_immune_composition.png) still stand. The [age effects](mouse-brain-cell-atlas/changes-with-age/fig1_age_effects.png), [by region](mouse-brain-cell-atlas/changes-with-age/fig2_region_dumbbell.png) and [by mouse](mouse-brain-cell-atlas/changes-with-age/fig4_donor_spread.png) figures carry the retracted claims and are kept for comparison.
- **Results:** [corrected effects](mouse-brain-cell-atlas/changes-with-age/results_aging_nonneuronal.csv) · [before and after the correction](mouse-brain-cell-atlas/changes-with-age/results_aging_confound.csv) · [all cell types](mouse-brain-cell-atlas/changes-with-age/results_aging_all_subclasses.csv) · [comparison with Allen's own analysis](mouse-brain-cell-atlas/changes-with-age/results_validation_vs_allen.csv) · each sample's [cell mix](mouse-brain-cell-atlas/changes-with-age/aging_donor_region_props.csv) and [immune mix](mouse-brain-cell-atlas/changes-with-age/aging_immune_props.csv) · first pass, replaced: [pooled](mouse-brain-cell-atlas/changes-with-age/results_aging_pooled.csv) and [by region](mouse-brain-cell-atlas/changes-with-age/results_aging_per_region.csv)

### Cell mixing entropy

Report: [`cell-mixing-entropy/`](mouse-brain-cell-atlas/cell-mixing-entropy/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/mouse-brain-cell-atlas/cell-mixing-entropy/).** Does the brain get more mixed up with age?

- **[Why it can't be tested directly](mouse-brain-cell-atlas/cell-mixing-entropy/README.md#why-the-direct-test-is-impossible):** every dataset with positions was a single animal.
- **[The measure works](mouse-brain-cell-atlas/cell-mixing-entropy/README.md#a-the-instrument-built-and-validated):** it finds the dentate gyrus the most orderly part of the hippocampus, without being told ([map](mouse-brain-cell-atlas/cell-mixing-entropy/fig6_spatial_entropy.png)).
- **[The nearest test](mouse-brain-cell-atlas/cell-mixing-entropy/README.md#b-the-testable-relative-compositional-entropy):** older samples hold a less varied mix of cells, the opposite of the guess ([figure](mouse-brain-cell-atlas/cell-mixing-entropy/fig7_entropy_age.png)). The effect without neurons is small and only suggestive.
- **[What a real test would need](mouse-brain-cell-atlas/cell-mixing-entropy/README.md#c-what-a-real-test-would-need)**
- **Data:** [entropy for each of 3.7 million cells](mouse-brain-cell-atlas/cell-mixing-entropy/results_entropy_spatial_merfish.csv.gz) · [per sample](mouse-brain-cell-atlas/cell-mixing-entropy/results_entropy_aging.csv) · [the age test](mouse-brain-cell-atlas/cell-mixing-entropy/results_entropy_aging_test.csv)

### Hippocampus innervation

Report: [`hippocampus-innervation/`](mouse-brain-cell-atlas/hippocampus-innervation/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/mouse-brain-cell-atlas/hippocampus-innervation/).** What feeds each part of the hippocampus, as far as cell bodies can tell ([figure](mouse-brain-cell-atlas/hippocampus-innervation/fig8_ftu_innervation.png)).

- **[Local balance](mouse-brain-cell-atlas/hippocampus-innervation/README.md#1-intrinsic-circuit-composition--measurable):** excitatory cells outnumber inhibitory ones 17 to 1 in the dentate gyrus and about 5 to 1 in the entorhinal cortex.
- **[Modulators](mouse-brain-cell-atlas/hippocampus-innervation/README.md#2-is-modulatory-innervation-local-no--and-that-is-quantitative):** no acetylcholine, dopamine, serotonin, noradrenaline or histamine cell bodies sit inside. The typical distance to one is 1 to 4 mm.
- **[Where the signals come from](mouse-brain-cell-atlas/hippocampus-innervation/README.md#3-source-nuclei--the-upstream-half-which-somata-do-capture):** the data recovers the textbook source regions unaided.
- **[What it can't say](mouse-brain-cell-atlas/hippocampus-innervation/README.md#what-this-does-not-establish):** how dense the wiring is, or which source reaches which part.
- **Results:** [local balance](mouse-brain-cell-atlas/hippocampus-innervation/results_ftu_intrinsic.csv) · [distances](mouse-brain-cell-atlas/hippocampus-innervation/results_ftu_extrinsic.csv) · [source regions](mouse-brain-cell-atlas/hippocampus-innervation/results_ftu_sources.csv)

---

## Boston 311 complaints and pollution

Folder: [`boston-311-complaints-and-pollution/`](boston-311-complaints-and-pollution/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/boston-311-complaints-and-pollution/).** 358 complaints, nearly all from 16 to 18 April 2024, set against 24 ZIP codes. No comparison with complaints is statistically clear in a sample this size.

- **Complaints and building emissions:** an **interactive map** ([`boston_311_map.html`](https://inquilinekea.github.io/small-experiments/boston-311-complaints-and-pollution/boston_311_map.html)) with layers for a heat map, single complaints and natural gas emissions by ZIP code. Also a [static map](boston-311-complaints-and-pollution/boston_map_static.png) and [counts by type](boston-311-complaints-and-pollution/cross_correlation.png): trash left out leads, with 166.
- **Income:** a second **interactive map** ([`income_311_map.html`](https://inquilinekea.github.io/small-experiments/boston-311-complaints-and-pollution/income_311_map.html)), a [static map](boston-311-complaints-and-pollution/income_311_map_static.png) and [scatter plots](boston-311-complaints-and-pollution/income_311_scatter.png). Almost no link with income (r = −0.16) or poverty (0.08).
- **Racial diversity:** [analysis](boston-311-complaints-and-pollution/diversity_311_analysis.png) and [map](boston-311-complaints-and-pollution/diversity_311_map.png). More diverse ZIP codes have more complaints (r = 0.36), but not more per resident (−0.13).
- **Pollution estimates:** [scatter plots](boston-311-complaints-and-pollution/ejscreen_311_scatter.png) and [map](boston-311-complaints-and-pollution/ejscreen_311_map.png). Little link with complaints. The pollution figures are typed-in estimates.
- **Traffic and air monitors:** [scatter plots](boston-311-complaints-and-pollution/massgis_aqs_scatter.png) and [map](boston-311-complaints-and-pollution/massgis_aqs_map.png). Real traffic counts, with air quality from two monitors. The strongest link here is with traffic (r = 0.29).
- **Traffic against pollution:** [scatter plots](boston-311-complaints-and-pollution/traffic_pollution_scatter.png) and [heatmap](boston-311-complaints-and-pollution/traffic_pollution_heatmap.png). The real traffic counts and the estimated pollution don't track each other.
- **Data:** [complaints](boston-311-complaints-and-pollution/311_environmental.csv) · [building emissions](boston-311-complaints-and-pollution/berdo_emissions.csv) (3,000 buildings) · tables by ZIP code for [income](boston-311-complaints-and-pollution/income_zip_table.csv), [diversity](boston-311-complaints-and-pollution/diversity_zip_table.csv), [pollution](boston-311-complaints-and-pollution/ejscreen_zip_table.csv) and [traffic](boston-311-complaints-and-pollution/massgis_aqs_table.csv)

---

## Human endothelial cell downloader

Folder: [`human-endothelial-cell-downloader/`](human-endothelial-cell-downloader/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/human-endothelial-cell-downloader/).** Code to gather human blood vessel lining cells from before birth to the 80s.

- **[Why this source](human-endothelial-cell-downloader/README.md#why-cz-cellxgene-census):** it's the only one of the three compared that spans all ages in one query.
- **[Two traps it handles](human-endothelial-cell-downloader/README.md#two-traps-this-handles):** searching for "endothelial cell" misses most subtypes, and donor age comes in about eight written forms.
- **[What was checked](human-endothelial-cell-downloader/README.md#verification-actually-performed)** and **[why the download didn't run](human-endothelial-cell-downloader/README.md#why-nothing-was-downloaded)**
- **Code:** [the downloader](human-endothelial-cell-downloader/fetch_endothelial_atlas.py) · [the age reader](human-endothelial-cell-downloader/hsapdv_age.py), which works on its own
- **Data:** [a synthetic sample](human-endothelial-cell-downloader/endothelial_demo.h5ad), 1,800 made-up cells that show the format

---

## FOXO3 variant gene expression lookup

Folder: [`foxo3-variant-gene-expression-lookup/`](foxo3-variant-gene-expression-lookup/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/foxo3-variant-gene-expression-lookup/).** Two longevity variants, four genes, one question: do they change more than FOXO3?

- **Answer:** in GTEx v8 each variant is linked to FOXO3 in one tissue, and to none of the neighbors.
- **Files:** [the script](foxo3-variant-gene-expression-lookup/check_gtex_eqtl.py) · [the saved answer](foxo3-variant-gene-expression-lookup/gtex_eqtl_results.json)

---

## Materials that compute: a review

Folder: [`materials-that-compute-review/`](materials-that-compute-review/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/materials-that-compute-review/).** Report: ["Fluxes, Repertoires, Disagreement"](materials-that-compute-review/REPORT.md), on two ChatGPT threads about lattices that route signals.

- **[The short version](materials-that-compute-review/REPORT.md#0-the-short-version):** about 60% holds up, and the best idea is small and checkable.
- **[Turn by turn](materials-that-compute-review/REPORT.md#1-map-of-the-threads-turn-by-turn):** what was asked, what was answered, and a verdict on each.
- **[Corrections](materials-that-compute-review/REPORT.md#3-corrections-worst-first):** the main example is a mirror pair, and the measure of agent diversity runs backwards.
- **[Already known](materials-that-compute-review/REPORT.md#4-reinvented-prior-work-and-why-naming-it-helps):** a dozen ideas the threads reinvented, with their real names.
- **[The rebuilt core](materials-that-compute-review/REPORT.md#5-the-rebuilt-core-three-precise-objects):** the phase around a loop is what decides where a signal goes. The same math describes attention in a language model.
- **[The agent swarm](materials-that-compute-review/REPORT.md#6-the-swarm-rebuilt)** and **[a 48-hour experiment](materials-that-compute-review/REPORT.md#7-experiment-design-hackathon-sized)** that could prove it wrong
- **Code:** [17 numerical checks](materials-that-compute-review/checks.py), all passing

---

## ChatGPT on elegance and aging: a review

Folder: [`chatgpt-elegance-and-aging-review/`](chatgpt-elegance-and-aging-review/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/chatgpt-elegance-and-aging-review/).** A nine-turn conversation that starts by ranking astrophysics by elegance and ends with a plan to find what steers aging.

- **[What happened](chatgpt-elegance-and-aging-review/README.md#1-what-happened-the-arc):** the arc, turn by turn.
- **[Fact check](chatgpt-elegance-and-aging-review/README.md#22-fact-check):** which papers are real, misattributed or couldn't be verified.
- **[Structural problems](chatgpt-elegance-and-aging-review/README.md#23-structural-problems-worst-first):** worst is a ranking of 106 professors with hand-typed scores.
- **[Seven kinds of elegance](chatgpt-elegance-and-aging-review/README.md#31-the-20-varieties-of-elegance-reduce-to-7-basins):** the conversation's 20 varieties, reduced.
- **[The link nobody named](chatgpt-elegance-and-aging-review/README.md#33-the-link-nobody-named)** and **[the control argument](chatgpt-elegance-and-aging-review/README.md#34-the-kalman-decomposition-argument):** two views of aging differ on how much of it can be steered at all, and there is a test.
- **Page:** [`concept-map.html`](https://inquilinekea.github.io/small-experiments/chatgpt-elegance-and-aging-review/concept-map.html), a clickable map of 31 ideas, each tagged verified, plausible, misattributed and so on.
- **Source:** [the full conversation](chatgpt-elegance-and-aging-review/source-transcript.md)

---

## Science agent team simulator

Folder: [`science-agent-team-simulator/`](science-agent-team-simulator/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/science-agent-team-simulator/).** Toy models of specialists sharing a problem. No real AI agents run in it.

- **[Version 1](science-agent-team-simulator/README.md#version-1-runnable-toy-prototype)** ([code](science-agent-team-simulator/prototype.py)): four specialists and five rules for whose turn it is.
- **[Version 2](science-agent-team-simulator/v0.2/README.md)** ([code](science-agent-team-simulator/v0.2/ecosystem.py), [tests](science-agent-team-simulator/v0.2/test_ecosystem.py)): when every model fails, the team brings in a new one. Error falls from 0.289 to 0.006 on a problem built to need it.

---

## CR Society forum thread

Folder: [`cr-society-forum-thread/`](cr-society-forum-thread/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/cr-society-forum-thread/).** [The thread](cr-society-forum-thread/crsociety_forum_thread.txt): 116 posts, June 2024 to January 2026, about the Calorie Restriction Society's site going offline and attempts to save it, with side discussions of calorie restriction itself.

---

## List of public GitHub repositories

Folder: [`github-repository-list/`](github-repository-list/README.md). **[On the web](https://inquilinekea.github.io/small-experiments/github-repository-list/).** 66 public repositories by subject, as of October 2026, also as [data](github-repository-list/repository-catalog.json).

---

## Threads that run across projects

### What happens around a loop

- The [materials review](materials-that-compute-review/REPORT.md#51-fluxes-mod-gauge-one-object-for-both-of-you) argues that only the phase around a closed loop matters, not the phase on each link.
- The [lattice page](https://inquilinekea.github.io/small-experiments/twisted-kagome-simulators/twisted-kagome-weyl-hyperlattice.html) lets you play with it: load "Sheaf with triangle flux" or "Weyl node check" and look at "Phase picked up around loops".
- The review also points to deformed kagome lattices with floppy edges. The preset "Twisted kagome: floppy edge modes" shows a mechanical cousin.

### Can aging be steered?

- The [elegance review](chatgpt-elegance-and-aging-review/README.md#34-the-kalman-decomposition-argument) splits aging into what you can push and what you can see.
- The [control simulator](biological-age-control-simulator/README.md) puts numbers on that split in its "can push" and "can see" table.

### Teams of agents

- The [agent team simulator](science-agent-team-simulator/README.md) is the toy: whose turn is it, and when is a new view needed?
- The [materials review](materials-that-compute-review/REPORT.md#36-thread-2s-ablation-is-missing-the-decisive-control) designs the real test, with the control that most such tests leave out.
- The [AI-Scientist results](twisted-kagome-simulators/agsci_tasks/RESULTS.md) show what a real agent did, including gaming its own score.

### Choosing what to ignore

- The [elegance review](chatgpt-elegance-and-aging-review/README.md#33-the-link-nobody-named) and the [materials review](materials-that-compute-review/REPORT.md#5-the-rebuilt-core-three-precise-objects) reach the same point from biology and physics: the key step is deciding which differences don't count.

### One diversity measure, two places

- Shannon diversity measures the mix of [cells in a mouse brain](mouse-brain-cell-atlas/cell-mixing-entropy/README.md) and the mix of [people in a Boston ZIP code](boston-311-complaints-and-pollution/diversity_311_analysis.png).

### Blood vessels and age

- In mice, endothelial cells [lose ground with age](mouse-brain-cell-atlas/changes-with-age/README.md#what-actually-changes-most-with-age). The [human downloader](human-endothelial-cell-downloader/README.md) was built to gather the cells that could show whether people are the same.

### Longevity

- [FOXO3 variants](foxo3-variant-gene-expression-lookup/README.md), the [CR Society thread](cr-society-forum-thread/README.md), the [control simulator](biological-age-control-simulator/README.md) and the [brain age games](brain-age-games/README.md) each come at living longer, or staying sharp, from a different side.
