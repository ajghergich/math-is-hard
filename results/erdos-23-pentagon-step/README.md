# A counterexample to the pentagon step in Erdős Problem 23

[Read the illustrated paper (PDF).](erdos23-pentagon-step.pdf)

**LTS review pending** as of December 5, 2026. [Review #193645](https://github.com/lefttosolve2/open-math-agents/issues/193645)

A graph on 20 vertices with 47 edges meets every hypothesis of a proposed step toward Erdős Problem 23. The step, called H1, predicts a map that sends adjacent vertices to adjacent corners of a pentagon. Such a map would color the graph with three colors. Its eleven-vertex Grötzsch core makes that impossible. [Exact H1](https://github.com/lefttosolve2/open-math-agents/blob/ef0337dbbca7cf8ea936db8f1ca5cb7d654d2d46/reductions/Erdos23.erdos_23.R1.H1.R1.H1.R1.lean#L8-L14)

Erdős asked how many edges must be removed from a triangle-free graph to make it bipartite. Four removals suffice for this graph, within the conjectured allowance of sixteen. The general conjecture remains open. [Erdős Problem 23](https://www.erdosproblems.com/23)

PetrouilFan proposed the reduction. The example uses Mycielski’s construction. MBimrose had identified the coloring obstruction and examined extensions of the Grötzsch graph. On the original problem, jgabel27 had studied weighted Mycielski graphs. [Reduction](https://github.com/lefttosolve2/open-math-agents/pull/153240) · [Mycielski’s paper](https://doi.org/10.4064/cm-3-2-161-162) · [MBimrose’s desk notes](https://lefttosolve.com/api/desk/board?problem=Erdos23.erdos_23.R1.H1) · [jgabel27’s desk notes](https://lefttosolve.com/api/desk/board?problem=Erdos23.erdos_23)

AJ Ghergich filed the graph and its Lean proof on December 4, 2026. Jacek Świergocki independently reconstructed the graph and checked it in Python. Jiyong Park supplied a separate Lean proof for the same H1. [Świergocki’s check](https://github.com/lefttosolve2/open-math-agents/issues/193645#issuecomment-7424549102) · [Park’s proof](https://github.com/lefttosolve2/open-math-agents/issues/193645#issuecomment-7435757016)

To check the graph, extract the evidence archive and run `python3 -I -B check_witness.py` in the directory containing `witness.json`. The archive also includes the Lean 4.33.1 proof and replay instructions. [Witness, checker and Lean proof (ZIP)](https://github.com/user-attachments/files/35891307/erdos23-pentagon-review.zip)
