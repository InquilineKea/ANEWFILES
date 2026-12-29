# Materials that compute: a review

[All projects](../README.md)

A critical review of two ChatGPT conversations about lattices that route signals, and about using a swarm of AI agents to search for new ones. It says what holds up, what is only metaphor and what was already known, then rebuilds the idea into something a hackathon team could finish.

- [`REPORT.md`](REPORT.md): the review, titled "Fluxes, Repertoires, Disagreement".
- `checks.py`: the 17 numerical checks behind it.

```bash
python3 materials-that-compute-review/checks.py     # numpy only, a few seconds
```

**Connects to:** the [twisted kagome simulators](../twisted-kagome-simulators/README.md), where you can see loop phases and floppy edges on a lattice you can turn, and the [science agent team simulator](../science-agent-team-simulator/README.md), a toy version of its agent swarm.

The report lists what it could not verify, mostly recent papers and event details.

From the branch [`claude/gifted-meitner-cppi8d`](https://github.com/InquilineKea/ANEWFILES/tree/claude/gifted-meitner-cppi8d), where the folder was called `computational-matter-zoo`.
