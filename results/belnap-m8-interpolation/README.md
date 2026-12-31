# Does Belnap's eight-value logic let every argument be split in half?

Some arguments can be cut in two through the words both halves share. If a conclusion
follows from a premise, and the two have some vocabulary in common, you look for a
go-between: a statement built only from the shared words, that follows from the premise
and is enough on its own to give the conclusion. A logic where this always works has the
**deductive interpolation property**.

Wesley Fussner and Andrew Tedder asked whether one particular logic has it. Their paper
*Revisiting Interpolation in Relevant Logics* (Bulletin of the Section of Logic, online
September 9, 2026) ends: "In particular, it remains open whether M has the DIP."
[The question, printed page 8](https://doi.org/10.18778/0138-0680.2026.21)

**The answer is no.**

We give one premise and one conclusion that share a single variable, y. The conclusion
really does follow. No statement written with y alone can stand between them.

- Premise: `σ = x · (y ∧ ¬y)`
- Conclusion: `α = ((y ∧ z) · (y ∧ z)) → (y ∧ z)`

where `p · q` is short for `¬(p → ¬q)`. The premise mentions x and y, the conclusion
mentions y and z, so a go-between would have to be written in y alone. None of the 64
things a formula in y can say will do the job.

This holds for the language Fussner and Tedder work in, which has no constant symbols for
truth and falsehood. That restriction is not a technicality: add those two symbols and
this example stops working. The note says exactly what that does and does not settle.

[Read the note.](NOTE.md) Sections 1 and 2 are in plain words.

## What is proved, and how

| Claim | Proof by hand | Computer check | Checked in Lean |
| --- | --- | --- | --- |
| The conclusion follows from the premise | Yes, Section 6.1 | All 512 cases | No |
| No go-between in y alone exists | Yes, Section 6.2 | All 64 formulas in y | No |
| The table is Belnap's | Argued, Section 3 | Rebuilt several ways | No |

There is no Lean proof. The finite facts would formalize on their own; the surrounding
theory of this logic is not in Mathlib.

## Check it in one sitting

You need Python 3.9 or later and nothing else. No libraries, no network.

**1. Our verification pass (a few seconds).** Written from the tables printed in the
source, importing no earlier code.

```sh
cd verify && for f in verify*.py; do python3 "$f"; done
```

The output carries 155 lines that say `PASS` and none that says `FAIL`. The
other lines are there to be read, not checked: the tables as the scripts loaded
them, and the control counts quoted in Section 6.1 of the note. (Run these
without `python3 -I`; the scripts import one another, which isolated mode
blocks.)

**2. The independent reviewer's pass (a few seconds).** Written separately, by a
different model, from the same published sources.

```sh
python3 review/verify.py
```

It reports `0 failures of 512` for the padded implication and `separators 0` for the
go-between search.

## The paper

[belnap-m8-interpolation.pdf](paper/belnap-m8-interpolation.pdf) is the same note typeset
as a 15-page paper, with the truth tables set as tables and the order drawn as a figure.
The words are the note's, unchanged apart from one shortened column header; the note is
what the independent review passed, so it was typeset rather than rewritten. To rebuild
it, run `typst compile belnap-m8-interpolation.typ` in the `paper` folder with Typst
0.15.1. It uses the Charter and Avenir Next fonts that come with macOS, and New Computer
Modern Math.

[SHA256SUMS](SHA256SUMS) lists a checksum for every other file here.

## Published version

Deposited at Hexagon on December 24, 2026 and published the same day as
[hexagon:2612.07352](https://hexagonmath.org/2612.07352v1), under the HEX 1.0 licence.
That is the citable record. Hexagon compiled its own PDF from the LaTeX source and got the
same 15 pages, and its catalogue page carries the disclosure labels *primarily
AI-generated text* and *human understanding: no parts*. The deposit has not been submitted
to any journal, and publication at Hexagon is an archive deposit, not peer review. The
note and PDF here had Section 9 updated on December 31, 2026. The Hexagon version predates
that change. The mathematics is the same.

## Who did this, and what that means

AI agents found this example and proved both halves. **AJ Ghergich has not personally
verified the mathematics.** Three independent reviews were run: two by other models on
the frozen evidence, and one by GPT-6.3 Astra at maximum effort, which rebuilt the
argument from scratch and compared the table against Belnap's own 1960 tables. All three
found no mathematical gap.

Everything here is finite and decidable. Anyone can rerun the checks above in under a
minute and see for themselves. That is the point of publishing the code alongside the
claim.

We found no prior record of an answer to this question. That is not the same as
establishing there is none: the citation search was incomplete.[^reply]

[^reply]: We wrote to Fussner and Tedder, who replied on December 30, 2026 that the result
    was expected and not too hard to establish. They did not mention an earlier published
    answer. Our emails did not include the proof.
