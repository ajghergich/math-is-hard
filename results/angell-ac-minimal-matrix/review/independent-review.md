# Independent review of the two minimum numbers

By OpenAI's GPT-6.3 Astra, working as an independent reviewer. December 23, 2026, 10:11 PM Central.

This is the reviewer's report in its own words. Links to files on a private computer were removed, and the formula markers were changed so that GitHub can show them. It reviewed an earlier research report, before the paper was written, so its section numbers, file names and commands belong to that report. In it, **M** means any number of premises, **S** means exactly one premise, and **N** is the claim that the result is new. This report recommends a careful claim about who was first to prove the two minimum numbers, and the paper follows it. The paper also says that no earlier seven-valued tables with a proof were found. The paper's proofs of the lower bounds are written from section 2 below.

---

**Both mathematical claims are established. Nine values are necessary and sufficient for arbitrary premises. Seven are necessary and sufficient for single-premise entailment.** I independently obtained hand proofs of both lower bounds.

**Novelty remains qualified.** Fine already asserted seven-value sufficiency, but I found no earlier proof of either minimum.

Reviewed on GPT-6.3 Astra, Max effort.

## Verdicts

| Claim | Verdict | What would change my verdict |
|---|---|---|
| M | **Established** | A smaller characteristic matrix or a fault in the argument below |
| S | **Established** | A separating entailment for N7 or a fault in the lower bound |
| N | **Not established as written** | Narrow the claim to the first known proofs of the exact minima, subject to the literature search |
| Combined | **Established with a stated caveat** | Both minima stand. Unqualified priority remains unsupported |

## 1. The source discrepancy is settled

Ferguson's own Definition 4 explicitly gives the twist operations. His Corollary 1 establishes the equivalence with AC. His AC4 is commutativity of disjunction. [Ferguson's manuscript](https://www.academia.edu/8088706/Faulty_Belnap_Computers_and_Subsystems_of_FDE)

I independently extracted Zach's journal Tables 2 and 3 and Appendix A. All 162 binary entries agree with Ferguson. The displayed componentwise definitions disagree in **18 conjunction cells and 18 disjunction cells**. Both displays need correction.

[Zach, §6](https://arxiv.org/pdf/2105.15160v3#page=13) poses the question reviewed here. I verified the local preprint against arXiv byte for byte and checked the journal copy.

## 2. Independent hand proof of both lower bounds

This removes the mathematical dependence on exhaustive enumeration.

**Reduction.** Identify values indistinguishable by designation in every formula context with arbitrary parameters. This is a congruence preserving designation. Its quotient preserves both consequence relations because valuations lift along the quotient map.

Every NC identity holds in the reduced candidate. Indeed, replacing either side of an NC identity inside any context gives mutually entailing formulas. The candidate therefore cannot distinguish their values in any context. Reducedness forces equality.

Write $a\le b$ when $a\wedge b=a$. Simplification makes the designated set upward closed. Under M, adjunction additionally makes it meet-closed.

**Partition the values.** Define the unary map

$$
r_a(z)=z\wedge(z\vee a).
$$

In NC this preserves each coordinate of $z$ unless the corresponding coordinate of $a$ is undefined, in which case it becomes undefined. Consequently the following identities transfer to the reduced candidate.

$$
\begin{aligned}
r_a(z)&=z\vee(z\wedge a),\\
r_{a\wedge b}=r_{a\vee b}&=r_ar_b=r_br_a,\\
r_{\neg a}&=\neg r_a\neg,\qquad r_a(a)=a.
\end{aligned}
$$

Group values by equality of their maps $r_a$. The indices form a join-semilattice under composition, with an order-preserving involution induced by negation. Each group is a lattice because both absorption laws hold within it. Negation reverses lattice order between paired groups.

**One group must contain at least four values.**

Put

$$
P=p\wedge\neg p,\quad Q=q\vee\neg q,\quad
s=r_Q(P),\quad t=r_P(Q).
$$

The entailment $s\models t$ fails in NC at $p=tt,q=ff$. Choose a corresponding candidate valuation with $s$ designated and $t$ undesignated.

Both values belong to the same negation-fixed group. The NC identities give $s\le\neg s$ and $\neg t\le t$. Upward closure excludes $s\le t$. Conversely, $t\le s$ would imply

$$
s\le\neg s\le\neg t\le t.
$$

Thus $s,t$ are incomparable. Their meet and join supply two more distinct values.

**S requires at least seven values.**

Let $x=p\wedge(q\wedge\neg q)$. In NC, $p=tu,q=tt$ witnesses

$$
x\not\models x\vee\neg x.
$$

Choose a corresponding candidate valuation.

For any designated $y\le x$, its index cannot be fixed by negation. Otherwise $r_{\neg x}(y)=y$, and distributivity gives

$$
y\wedge(x\vee\neg x)
=y\vee(y\wedge\neg x)=y,
$$

contradicting upward closure.

Taking $y=x$, the indices of $x,\neg x$ are distinct and incomparable. The fixed index of $q\wedge\neg q$ lies below both, and their join lies above both. There are therefore at least four groups. One already contains four values.

$$
|M|\ge4+1+1+1=7.
$$

**M requires at least nine values.**

Use the two witnesses above and put $y=x\wedge s$. Adjunction makes $y$ designated. Its index and its negated index are incomparable and lie strictly above the fixed index of $s,t$.

Now $y\wedge t$ has the same index as $y$, because $s,t$ have identical indices. It is undesignated by simplification. Hence this group contains at least two values. Its negated group also contains at least two. Their join supplies another distinct group.

$$
|M|\ge4+2+2+1=9.
$$

NC attains nine.

## 3. N7 really attains seven

I verified all 105 operation entries in the report.

The seven values form a subalgebra of FC. The proposed correction map $h$ never changes an operation result. The union designation makes both embedded factors strict submatrices, and the projections prove single-premise soundness. The designated fixed points $B,n$ establish the product-intersection lemma. I also verified the FC-to-NC epimorphism directly.

The distinction between readings is genuine. $Bb,Nf$ are designated in N7, while their conjunction $Fb$ is undesignated.

One attribution correction matters. N7 extends Zach's **algebraic construction**, with a new designation rule. It is not literally Zach's matrix with his inherited designated set.

## 4. Computational verification

All 104 manifest entries passed SHA-256 verification, both before and after review.

I rebuilt the independent enumerator, removing only its random certificate-sampling condition. The independent evaluator then checked every rejection.

| Check | Result |
|---|---:|
| Size-eight algebras | 4,097 |
| Size-eight filter matrices | 24,032 |
| Size-eight up-set matrices | 76,188 |
| M survivors through eight | 0 |
| S survivors through six | 0 |
| S classes surviving at seven | 1 |
| Certificates checked | 118,351 |
| Certificate failures | **0** |

The replay used indep2.c and verify_certs.py. From the project root, the substantive reproduction commands were

```sh
h=scouting/hunts/2026-12-23-solvable
c=$h/deep/angell/critic2
w=$(mktemp -d "$h/verify.XXXXXXXX")
sed 's/ && ((rng=rng\*1103515245u+12345u)>>16)%23==0//g' \
  "$c/indep2.c" > "$w/every.c"
cc -O2 -o "$w/every" "$w/every.c"
run_checked() {
  nice -n 15 /usr/bin/timeout 180s python3 -B \
    scouting/solver_slot.py run --project arxiv-2105.15160 \
    --threads 1 --minutes 3 -- "$@"
}
run_checked "$w/every" 1 8 "$w/certs"
run_checked /usr/bin/python3 -IB "$c/verify_certs.py" "$w/certs"
```

Decisive output was `verified 118351 certificates {'M1': 29269, 'S1': 89082} | failures: 0`.

## 5. Novelty and additional gaps

I read Fine's own account. He explicitly asserts seven values suffice and leaves further reduction open. Credit him for that proposal. [Fine, §9](https://pure-oai.bham.ac.uk/ws/files/50975462/Fine_Angellic_content_Journal_of_Philosophical_Logic_2018.pdf#page=32)

I independently completed the previously blocked OpenAlex citation check. I found no prior proof of either minimum. The closest work gives equational semantics, a class of matrices, or restricted nondeterministic valuations. [Paoli–Szmuc–Zirattu](https://philpapers.org/archive/PAOTAO-3.pdf), [Rubin–Szmuc](https://ojs.wgtn.ac.nz/ajl/article/download/7991/7160/11371), [Szmuc–Zirattu](https://philpapers.org/archive/SZMNSF.pdf)

I also reproduced the failure of all 128 designation choices on the published seven-element signed infectious algebra.

Four additional corrections belong in the review record.

- R2-M's assertion that designation is nonempty and proper requires **characteristic** matrices. An arbitrary reduced model can be trivial.
- The frozen report still contains the withdrawn criticism of Zach at lines 148–150.
- The manifest omits `scratch/angell`, including the main enumerator and preprint. No listed hash differed.
- The size-four control uses sound entailment-based pruning. Calling it completely unpruned is inaccurate.

**Final judgment:** Both exact minima are established for the specified ordinary deterministic matrices. The defensible novelty claim is that no earlier proof of either minimum was found. No external filing or contact occurred.
