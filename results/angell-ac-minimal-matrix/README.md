# How many truth values does Angell's logic need?

Angell's logic AC stays on topic: a conclusion may not bring up anything that the premises did not mention. Thomas Macaulay Ferguson (2016) gave truth tables for AC that use nine values. Richard Zach (2023) asked whether fewer would do. [Original question, p. 13](https://arxiv.org/pdf/2105.15160v3#page=13)

**The answer depends on how many premises an argument may have.**

- **Any number of premises: nine.** No tables with eight or fewer values get every argument right. Ferguson's tables cannot be beaten.
- **Exactly one premise: seven.** We give seven-valued tables that get every such argument right. No tables with six or fewer values can.

[Read the paper (PDF)](paper/paper.pdf). Section 1 gives the idea in plain words. [Run the Lean proofs](lean/) for both minima or see [how four tests distinguish the values](lean/#how-to-see-why-the-lower-bounds-work).

This is about ordinary tables, where every entry is a single value and the list of passing values is fixed. Damian Szmuc and Martina Zirattu [showed](https://doi.org/10.1007/s10670-025-01037-0) that four values are enough if entries may hold several possible values and extra rules limit which assignments are allowed. Nothing here is about that case.

## What is proved, and how

| Claim | Proof by hand | Checked in Lean | Computer search |
| --- | --- | --- | --- |
| The seven-valued tables work for one premise | Yes, Section 3 | **Yes** | Agrees |
| Six or fewer values cannot work for one premise | Yes, Sections 4 and 5 | **Yes** | Agrees |
| Eight or fewer values cannot match Ferguson's tables on all sets of premises | Yes, Sections 4 and 6 | **Yes** | Agrees |
| The seven-valued tables are the only ones of their size, up to renaming | **No** | No | Says so |

## Check it in one sitting

Start each numbered step in this folder. You need Python 3.9 or later. Step 2 needs [Elan](https://github.com/leanprover/elan), which installs Lean. Step 3 needs a C compiler.

**1. The calculations in the proofs (about a second).** This checks every calculation in the nine-valued and seven-valued tables that the proofs use.

```sh
python3 check_handproofs.py
```

It ends with `PASS`. With this done, the lower bounds can be read and checked by hand in Sections 4 to 6 of the paper.

**2. The Lean files (a few seconds).** They need no outside library.

```sh
cd lean
elan toolchain install leanprover/lean4:v4.33.1
python3 -B check.py
shasum -a 256 -c SHA256SUMS
```

The checker reports `49 declarations, 49 with only standard axioms, 0 sorry`, then `TABLES PASS` and `PASS`. [Statements.lean](lean/AngellAC/Statements.lean) gives the exact claims. [Lower.lean](lean/AngellAC/Lower.lean) proves the lower bounds by a different argument from Sections 4 to 6. Lean checks agreement with Ferguson's NC matrix. The link between NC and Angell's calculus uses Ferguson's published theorem.

**3. The exhaustive search (a few minutes, optional).** The proofs do not depend on it.

```sh
cd search
cc -O2 -o acsearch acsearch.c && ./acsearch 1 8 > search.txt
python3 check_survivors.py search.txt
cc -O2 -o indep2 indep2.c && ./indep2 1 8 certs.txt > indep2.txt
python3 verify_certs.py certs.txt
```

The survivor check ends with `28 labelled seven-valued survivors, 0 not isomorphic to N7` and `PASS`. The certificate check prints `verified 118351 certificates` and `failures: 0`. The two C programs share no code. Each certificate is one argument that a rejected set of tables gets wrong. The paper mentions five independent rebuilds of the search. This folder has the one that writes certificates.

To rebuild the PDF, run `typst compile paper.typ` in the `paper` folder with Typst 0.15.1. It uses the Charter and Avenir Next fonts that come with macOS.

All three steps were run on macOS. Other systems are untested. [SHA256SUMS](SHA256SUMS) lists a checksum for every other file here.

## Versions

[Hexagon record and version history](https://hexagonmath.org/2612.07040). The [original preprint](https://hexagonmath.org/2612.07040v1) of December 24, 2026 gave written proofs of the lower bounds. This December 28 revision adds complete Lean proofs of both bounds and updates Appendix B. The two minima are unchanged.

## Credit

Kit Fine (2016) wrote that seven values are enough, without saying exactly which tables. The recipe behind our seven-valued tables is adapted from Zach's paper. What is new is the proof that nine and seven are the exact minimum numbers. I found no earlier proof of either, and no earlier seven-valued tables written out with a proof that they work. A search cannot show that none exists.

The paper also notes one small slip in two displayed formulas in Zach's paper (Remark 4). As far as I can tell, it does not affect Zach's results.

## How it was made

AI systems did most of this work under my direction. Anthropic's Claude models found the seven-valued tables, ran the search, wrote the original Lean files and drafted the paper. OpenAI's GPT-6.3 Astra found the written proofs of both lower bounds during [an earlier review](review/independent-review.md). For this revision, GPT-6.3 Astra in Codex developed the four-test proof in Lean and revised the paper and checking scripts. I have not personally checked every mathematical step. Corrections and earlier references are welcome.
