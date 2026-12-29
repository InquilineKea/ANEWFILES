# Biological age control simulator

[All projects](../README.md)

An interactive page that treats biological age as a steering problem: not how damaged a body is, but how hard it is to push it back to normal function, safely, before a deadline.
The page itself is titled "Restoration Gramian Lab", after the matrix (the controllability Gramian) that measures how easily each direction can be pushed.

Pick an intervention and see what it does to the cheapest treatment plan and to what is reachable at all. The presets include the drug canagliflozin, hard interval exercise, one short night of sleep, and a sleep-deprived cortex.

## Open it

Download [`index.html`](index.html) and open it in a browser. It is one file with nothing to install. The fonts come from Google, so they need internet.

**Connects to:** the [elegance and aging review](../chatgpt-elegance-and-aging-review/README.md#34-the-kalman-decomposition-argument), which argues that views of aging differ on how much of it can be steered at all.

## How far to trust it

The numbers in the model are plausible, not fitted to patients. Published effect sizes are read into a toy model, not reproduced by it. The page's own "What it is not" section says more.

From the branch [`claude/gramian-interactive-simulation-s90ud9`](https://github.com/InquilineKea/ANEWFILES/tree/claude/gramian-interactive-simulation-s90ud9).
