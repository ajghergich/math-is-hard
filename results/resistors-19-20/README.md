# Maximum resistance denominators for 19 and 20 unit resistors

The largest denominator of the effective resistance in lowest terms is **22,233 for 19 unit resistors** and **39,918 for 20**. Each resistor lies on a simple path between the two terminals. Parallel resistors are allowed. Rainer Rosenthal created sequence A340708, and Hugo Pfoertner conjectured these two terms in 2021. [OEIS A340708](https://oeis.org/A340708) · [Network definition](https://oeis.org/A337517)

The proof gives a circuit attaining each value and an upper bound for every allowed circuit of that size. The sequence's question about when the maximum numerator and denominator first differ remains open in this work. [Lean statement](A340708F/Statement.lean) · [Final theorem](A340708F/Main.lean) · [Attaining circuits](evidence/lower-witnesses.json)

The five-page paper explains the proof. Its Circuit atlas edition shows the two attaining circuits side by side on page 2 and lists the connections at each node. [Read the reviewed paper (PDF)](paper/A340708-resistor-denominators.pdf) · [Earlier edition (PDF)](https://github.com/ajghergich/open-math-agents/blob/ad77f7769916b4257cd0ca4e8638f2651974e6a3/paper/A340708-resistor-denominators.pdf)

## Check the proof

Install Git, Python 3 and Elan. Run this command from this directory.

```sh
sh verify.sh --fetch-cache
```

The verifier checks the source hashes and the original circuit definitions. It compiles all 53 proof and control modules with Lean 4.27.0 and checks both maxima together. The last line reads `Verified both exact maxima against the catalog definitions.` Allow about an hour and at least 7 GB of available memory. [Recorded verification](verification.log) · [Proof manifest](proof.sha256)

## Credit and provenance

Retiredrats supplied the catalog statement. Air-crypto supplied both attaining circuits and their Lean verification. AJ Ghergich directed the work on the upper bounds. Codex developed and checked the computer-assisted argument, and Fable in Claude Desktop formalized it in Lean and joined it to the earlier witnesses. [Original statement](https://github.com/lefttosolve2/open-math-agents/pull/121225) · [Earlier witnesses](https://github.com/lefttosolve2/open-math-agents/pull/175551) · [Source notice](vendor/NOTICE)

The proof sources, verifier, evidence, and verification log come from the public proof archive at commit `ad77f77`. The paper has its own publication history. [Original proof archive](https://github.com/ajghergich/open-math-agents/tree/ad77f7769916b4257cd0ca4e8638f2651974e6a3)
