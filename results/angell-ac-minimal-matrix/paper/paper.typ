#import "preamble.typ": *
#import "figure-n7.typ": fig-n7
#import "figure-blocks.typ": fig-blocks

// The seven-valued matrix, and short names used throughout.
#let Ns = $upright(N)_7$
#let AC2 = $"AC"_2$

#show: thmrules

#show: paper.with(
  title: [How many truth values does Angell's\ logic of analytic containment need?],
  author: [AJ Ghergich#footnote[Independent researcher. ORCID 0009-0001-7891-1897. Appendix C says where to
  find the Lean files and the code.]],
  date: [December 23, 2026],
  abstract: [
    Angell's logic AC is a logic in which a conclusion may not bring in a topic
    that the premises did not mention. Ferguson (2016) gave truth tables for AC
    that use nine values. Zach (2023) asked whether tables with fewer values
    would do. We show that the answer depends on which arguments the tables must
    get right. If they must get right every argument, with any number of
    premises, then the smallest possible number of values is nine, so
    Ferguson's tables cannot be improved. If they must get right only the
    arguments with exactly one premise, then the smallest possible number is
    seven, and we give seven-valued tables that work. Fine (2016) had already
    proposed that seven values are enough. We prove by hand that nothing smaller
    works in either case, and a computer search of all smaller cases agrees. We found no
    earlier proof of either minimum. The
    results are about ordinary truth tables (logical matrices), where every entry is
    a single value and the list of passing values is fixed.
  ],
)

= The question and the answers in plain words <sec:plain>

This section uses no symbols. It says what was asked, what the answers are, and
what is new.

== What is being asked

In everyday logic a sentence is either true or false. Those are its two
#emph[truth values]. Small tables tell us how the words "and", "or" and "not"
work. For example, an "and" sentence is true only when both of its parts are
true.

Some logics need more than two values. The idea is the same. We write down a
list of values. We make a table for each of the three words. Then we choose
which values count as passing. An argument has some starting sentences, called
#emph[premises], and a #emph[conclusion]. Give each basic
sentence any value you like, and let the tables work out the rest. The tables accept an
argument if, whenever all the premises pass, the conclusion passes too.

Logicians call the passing values #emph[designated]. They call the whole package
a #emph[matrix]. This paper asks how small a matrix can be for one special
logic.

== A logic that stays on topic

The logic is called AC, which is short for "analytic containment". Richard
Angell introduced it in the 1970s @angell1977 @angell1989. Its main idea is that a
conclusion may not bring up anything new. From "it is raining", ordinary logic
lets you conclude "it is raining or it is snowing". AC does not, because nobody
had mentioned snow. Staying on topic is not enough by itself, but no argument in
AC can do without it.

== Nine values, and a hint of seven

A matrix #emph[fits] AC when it accepts exactly the arguments that AC accepts:
no more and no fewer. Thomas Macaulay Ferguson (2016) found a matrix with nine
values that fits AC. Kit Fine (2016) gave one with sixteen values, and wrote that they
"can, in fact, be reduced to 7". Fine did not spell out how. Richard Zach (2023) tried
sixteen ways to carry out Fine's idea, and none of them
worked. Zach left a question open. Can #emph[any] matrix with fewer than nine
values fit AC?

== Two answers

The answer depends on how many premises an argument may have.

#emph[Any number of premises: nine.] Suppose the matrix must get every argument
right, with any number of premises: none, one, two, or endlessly many. It accepts an
argument with several premises if, whenever all of them pass at once, the conclusion
passes too. (For these arguments Ferguson's matrix sets the standard. @sec:results says
why.) Then nine values are needed, and nine are enough. No matrix with eight or fewer values can work, no
matter how its tables are filled in. Ferguson's matrix cannot be beaten.

#emph[Exactly one premise: seven.] Suppose the matrix must get right only the
arguments with exactly one premise. Then seven values are needed, and seven are
enough. We give the tables. No matrix with six or fewer values can work. This is
the case Angell's own logic was about: when does one sentence contain another?

== Why the answers differ

In ordinary logic, if two sentences both pass, then joining them with "and"
gives a sentence that passes too. Ferguson's nine-valued matrix obeys this rule.
Our seven-valued matrix does not. In it, two sentences can both pass while the
joined sentence fails.

That spoils some arguments with two premises. From "it is raining" and "it is
cold", AC lets you conclude "it is raining and it is cold". The seven-valued
matrix rejects that step. But @sec:matrices proves that it
still gets every argument with one premise right, even when the premise or the conclusion
contains "and". This one step is what makes the difference between seven and nine.

== What is new, and what is not covered

The idea that seven values are enough is Fine's. The recipe for our seven-valued
matrix is adapted from Zach. What is new is the proof that nine is exactly the
smallest number in the first case, and that seven is exactly the smallest number
in the second. We searched for an earlier proof of either fact and found none. We also
found no earlier seven-valued matrix that was written out and proved to work.

There is one limit. We study ordinary matrices, where every table entry is a
single value and the list of passing values is fixed. Some logicians also use
tables whose entries can hold several possible values at once. Damian Szmuc and
Martina Zirattu showed that four values are enough with such tables, plus extra rules
about which assignments of values are allowed. Our results say nothing about that case.

#v(0.4em)
Readers who only want the answers can stop here. @sec:results states the results
exactly. @sec:matrices gives the seven-valued matrix and proves that it works.
Sections 4, 5 and 6 prove that nothing smaller can. @sec:new compares this work
with earlier work and lists what is still open.

= The exact statements <sec:results>

Formulas are built from the variables $p_0, p_1, p_2, dots$ using $not$, $and$
and $or$. We write $phi$ and $psi$ for formulas.

A #emph[matrix] $frak(M) = ⟨A, D⟩$ has a finite non-empty set $A$ of values,
operations $not$, $and$ and $or$ on $A$, and a set $D subset.eq A$ of
#emph[designated] values. A #emph[valuation] $v$ gives each variable a value in
$A$. The tables then give a value $v(phi)$ to every formula $phi$. For a formula
$psi$ and a set $Gamma$ of formulas, write

$ Gamma ent_frak(M) psi $

if every valuation that makes all of $Gamma$ designated also makes $psi$
designated. We then say that the argument from $Gamma$ to $psi$ is #emph[valid] in
$frak(M)$, or that $psi$ #emph[follows] from $Gamma$ in $frak(M)$. When $Gamma$ has
one member $phi$, we write $phi ent_frak(M) psi$.

Let NC be Ferguson's nine-valued matrix, defined in @sec:matrices. Ferguson
proved that $phi ent_"NC" psi$ holds exactly when $phi -> psi$ is a theorem of
Angell's AC @ferguson2016. (The arrow is AC's sign for "contains". It never appears inside
$phi$ or $psi$.) So for one premise, NC says exactly what AC says. For
several premises we also take NC as the standard, which is the natural choice:
$Gamma ent_"NC" psi$ holds exactly when, in AC, $psi$ follows from the conjunction of
the members of some non-empty finite subset of $Gamma$.#footnote[In NC a conjunction is designated exactly when
all its parts are. Finitely many members are enough because a finite matrix is compact: what follows from a
set of premises already follows from finitely many of them @wojcicki1988. Nothing follows
from the empty set, since giving every variable the value $"ff"$ gives every formula the
value $"ff"$.] We say that $frak(M)$

- #emph[fits AC for one premise] if $phi ent_frak(M) psi$ and $phi ent_"NC" psi$
  agree for all formulas $phi$ and $psi$;
- #emph[fits AC for all premise sets] if $Gamma ent_frak(M) psi$ and
  $Gamma ent_"NC" psi$ agree for every set $Gamma$ and every formula $psi$.

Zach asked whether a matrix with fewer than nine values "characterizes" AC. The
word can be read in either of these two ways. (Zach's own test cases all have one
premise.) The second condition implies the
first. The first does not imply the second, and that is why there are two
answers.

#theorem(name: [all premise sets])[
  Every matrix that fits AC for all premise sets has at least nine values. NC
  has exactly nine, so nine is the minimum.
] <thm:nine>

#theorem(name: [one premise])[
  Every matrix that fits AC for one premise has at least seven values. The
  matrix #Ns of @sec:n7 has exactly seven and fits AC for one premise, so seven
  is the minimum.
] <thm:seven>

#prop(name: [the two conditions differ])[
  #Ns does not fit AC for all premise sets: the argument from $p_0$ and $p_1$ to
  $p_0 and p_1$ holds in NC and fails in #Ns.
] <prop:split>

So the answer to Zach's question @zach2023[p. 171] is yes for one premise, and seven is
best possible. For all premise sets the answer is no.

= The matrices <sec:matrices>

== Four known matrices <sec:known>

Ferguson's matrix NC keeps two marks for each sentence. Read the first mark as
"is it true?" and the second as "is it false?". Each mark is $"t"$ for yes,
$"f"$ for no, or $"u"$ for undefined. So the nine values are the pairs
$"tt", "tf", "tu", "ft", "ff", "fu", "ut", "uf", "uu"$.

The mark $"u"$ is infectious: combining it with anything gives $"u"$. Apart from
that, the marks combine as in ordinary logic. This is known as #emph[weak
Kleene] logic. In NC,

- $x and y$ combines the first marks by "and" and the second marks by "or";
- $x or y$ combines the first marks by "or" and the second marks by "and";
- $not x$ swaps the two marks;
- a value is designated when its first mark is $"t"$.

The other three matrices split this job into two parts.

*FDE*, due to Belnap and Dunn, is the part without $"u"$. It has the four values
$ "T" = "tf", quad "F" = "ft", quad "B" = "tt", quad "N" = "ff", $
which stand for "true", "false", "both" and "neither". The operations are the
same as in NC, so $"B"$ and $"N"$ are their own negations. The designated values
are $"T"$ and $"B"$.

*AC#sub[2]* is the part that only tracks $"u"$. Its four values say which marks
have become undefined:
$ "n": "neither", quad "t": "the first", quad "f": "the second", quad
  "b": "both". $
Here both $x and y$ and $x or y$ collect the undefined marks of $x$ and $y$
together. So $"n"$ changes nothing, $"b"$ absorbs everything, and
$"t" and "f" = "b"$. Negation swaps $"t"$ and $"f"$. A value is designated when
the first mark is still defined, so $"n"$ and $"f"$ are designated. (The letters
are Zach's. In this matrix $"t"$ and $"f"$ are only names.)

*FC*, due to Fine, keeps both parts side by side. Its sixteen values are the
pairs $x y$ with $x$ in FDE and $y$ in AC#sub[2]. It works on the two parts
separately, and a pair is designated when both parts are.

NC and FC obey many familiar laws. Each of $and$ and $or$ is commutative,
associative and idempotent (so $x and x = x$). Each distributes over the other.
Double negation and the De Morgan laws hold. One familiar law fails:
#emph[absorption], which would say $x and (x or y) = x$. It fails because $y$
may bring in a $"u"$ that $x$ did not have. This is how the tables notice a new
topic.

#remark(name: [a slip in two displayed formulas])[
  Zach's displayed formulas for $and$ and $or$ in NC @zach2023[p. 162] use the same
  operation on both marks. With negation as a swap, that version breaks the De Morgan
  laws, so we read it as a slip. Ferguson's Definition 4 @ferguson2016 combines the second
  marks by the opposite operation, as above, and Zach's own Tables 2 and 3 and computer
  files agree with Ferguson. The displayed formulas differ from those tables in 18 of the
  81 entries for $and$ and 18 of the 81 entries for $or$. We follow the tables. As far
  as we can tell, Zach's results are not affected, and nothing in Ferguson's definitions
  needs correcting.
] <rem:correction>

== The seven-valued matrix #Ns <sec:n7>

Inside FC, take the pairs $x y$ where $x = "N"$ or $y = "b"$. There are seven:

$ "Fb", quad "Nb", quad "Bb", quad "Tb", quad "Nn", quad "Nt", quad "Nf". $

This set is closed under the operations. If every input has the form
$upright(N) y$, so does the result, because $"N"$ combined with $"N"$ is $"N"$ and
the negation of $"N"$ is $"N"$. If some input has the form $x upright(b)$, so does the result, because
$"b"$ absorbs everything and is its own negation. So #Ns simply uses the operations of FC. The designated values are

$ "Bb", quad "Tb", quad "Nn", quad "Nf". $

These are the pairs in which #emph[at least one] part is designated. (In FC,
#emph[both] parts must be.) The tables are as follows.

#block(breakable: false, width: 100%)[#align(center)[
  #set text(size: 8.6pt, font: "Avenir Next")
  #let hd = (none, [Fb], [Nb], [Bb], [Tb], [Nn], [Nt], [Nf])
  #let mt = (
    ([Fb], [Fb],[Fb],[Fb],[Fb],[Fb],[Fb],[Fb]),
    ([Nb], [Fb],[Nb],[Fb],[Nb],[Nb],[Nb],[Nb]),
    ([Bb], [Fb],[Fb],[Bb],[Bb],[Fb],[Fb],[Fb]),
    ([Tb], [Fb],[Nb],[Bb],[Tb],[Nb],[Nb],[Nb]),
    ([Nn], [Fb],[Nb],[Fb],[Nb],[Nn],[Nt],[Nf]),
    ([Nt], [Fb],[Nb],[Fb],[Nb],[Nt],[Nt],[Nb]),
    ([Nf], [Fb],[Nb],[Fb],[Nb],[Nf],[Nb],[Nf]),
  )
  #let jt = (
    ([Fb], [Fb],[Nb],[Bb],[Tb],[Nb],[Nb],[Nb]),
    ([Nb], [Nb],[Nb],[Tb],[Tb],[Nb],[Nb],[Nb]),
    ([Bb], [Bb],[Tb],[Bb],[Tb],[Tb],[Tb],[Tb]),
    ([Tb], [Tb],[Tb],[Tb],[Tb],[Tb],[Tb],[Tb]),
    ([Nn], [Nb],[Nb],[Tb],[Tb],[Nn],[Nt],[Nf]),
    ([Nt], [Nb],[Nb],[Tb],[Tb],[Nt],[Nt],[Nb]),
    ([Nf], [Nb],[Nb],[Tb],[Tb],[Nf],[Nb],[Nf]),
  )
  #let mk(title, rows) = table(
    columns: 8,
    align: center + horizon,
    stroke: none,
    inset: (x: 3.6pt, y: 2.6pt),
    table.header(table.cell(colspan: 8, align: left,
      text(font: "Charter", style: "italic", size: 9pt)[#title])),
    table.hline(stroke: 0.5pt + ink),
    ..hd.map(h => if h == none [] else { text(weight: "medium")[#h] }),
    table.hline(stroke: 0.4pt + rule),
    ..rows.map(r => (text(weight: "medium")[#r.at(0)], ..r.slice(1))).flatten(),
    table.hline(stroke: 0.5pt + ink),
  )
  #grid(columns: 2, column-gutter: 22pt,
    mk([And: row $and$ column], mt), mk([Or: row $or$ column], jt))
  #v(4pt)
  #table(columns: 8, align: center, stroke: none, inset: (x: 3.6pt, y: 2.6pt),
    table.hline(stroke: 0.5pt + ink),
    text(weight: "medium")[$a$], [Fb],[Nb],[Bb],[Tb],[Nn],[Nt],[Nf],
    table.hline(stroke: 0.4pt + rule),
    text(weight: "medium")[$not a$], [Tb],[Nb],[Bb],[Fb],[Nn],[Nf],[Nt],
    table.hline(stroke: 0.5pt + ink))
]]

#v(1.1em)
#block(above: 1.6em, below: 1.2em, width: 100%)[#fig-n7 <fig:n7>]

@fig:n7 shows the idea. #Ns is two four-valued matrices glued together at one
shared value. The values $x upright(b)$ are a copy of FDE. The values $upright(N) y$ are a copy
of AC#sub[2]. The shared value is $"Nb"$, which is undesignated in both. That is
where the number seven comes from: $4 + 4 - 1 = 7$.

#emph[Where the matrix comes from.] Fine suggested splitting one
#emph[designated] value of FDE into four @fine2016[p. 223]. Zach made this exact:
pick a value $V$ of FDE, keep all four pairs $V y$, and pair each other value of
FDE with one fixed value of AC#sub[2]. Fine and Zach took $V$ to be $"B"$ or
$"T"$. Zach's sixteen matrices come from the two choices of $V$, the four choices
of the fixed value, and two ways to choose the designated values. When a result is not
one of the seven chosen pairs, Zach replaces its second part by the fixed value. We make
two changes. We split the #emph[undesignated] value $"N"$, and we designate a pair when at
least one part is designated. With our choice, results never need replacing.

== Why #Ns works

A #emph[strict map] from one matrix to another is a function on values that
respects $not$, $and$ and $or$, sends designated values to designated values, and
sends undesignated values to undesignated values.

#lemma(name: [strict maps])[
  Let $g$ be a strict map from $frak(M)$ to $frak(N)$. Every argument valid in
  $frak(N)$ is valid in $frak(M)$. If every value of $frak(N)$ is $g(a)$ for some
  value $a$ of $frak(M)$, then the two matrices have the same valid arguments,
  for any set of premises.
] <lem:strict>

#proof[
  Suppose a valuation $v$ in $frak(M)$ makes the premises designated and the
  conclusion undesignated. Let $w(p) = g(v(p))$ for each variable $p$. Since $g$
  respects the operations, $w(phi) = g(v(phi))$ for every formula $phi$. Since
  $g$ is strict, $w$ makes the premises designated and the conclusion
  undesignated in $frak(N)$. This proves the first claim. For the second, start
  with such a $w$ in $frak(N)$. For each variable $p$ choose $v(p)$ with
  $g(v(p)) = w(p)$. Then $w(phi) = g(v(phi))$ again, and $v$ is a
  counterexample in $frak(M)$.
]

#theorem[
  For all formulas $phi$ and $psi$, $phi ent_Ns psi$ if and only if
  $phi ent_"NC" psi$.
] <thm:seven-upper>

#proof[
  We show that each of $phi ent_Ns psi$, $phi ent_"FC" psi$ and
  $phi ent_"NC" psi$ holds exactly when $psi$ follows from $phi$ in both FDE and
  AC#sub[2].

  #emph[For] #Ns. Suppose $psi$ follows from $phi$ in both FDE and AC#sub[2]. Let
  $v$ be a valuation in #Ns that makes $phi$ designated. Then at least one part
  of $v(phi)$ is designated, say the FDE part. The FDE parts of the values of $v$
  form a valuation in FDE, so the FDE part of $v(psi)$ is designated too. Hence
  $v(psi)$ is designated. The other case is the same with AC#sub[2]. Conversely,
  $x |-> x upright(b)$ is a strict map from FDE to #Ns, and $y |-> upright(N) y$ is a strict map
  from AC#sub[2] to #Ns. By @lem:strict, an argument valid in #Ns is valid in
  both.

  #emph[For] FC. Suppose $psi$ follows from $phi$ in both. If a valuation makes both
  parts of $phi$ designated, it makes both parts of $psi$ designated. Conversely,
  $x |-> x upright(n)$ and $y |-> upright(B) y$ are strict maps from FDE and from AC#sub[2] to
  FC, because $"n"$ and $"B"$ are designated and every operation sends them to
  themselves. Now use @lem:strict again.

  #emph[For] NC. Zach found a strict map $h$ from FC onto NC @zach2023[p. 164]. In our
  terms it is simple. To find $h(x y)$, take the two marks of $x$, and write $"u"$
  over the marks that $y$ says are undefined. For example, $h("Bf") = "tu"$. This
  respects the operations because $"u"$ is infectious. It is strict because the
  first mark of $h(x y)$ is $"t"$ exactly when $x$ is $"T"$ or $"B"$ and $y$ is
  $"n"$ or $"f"$. It reaches all nine values. By @lem:strict, FC and NC have the
  same valid arguments.
]

This theorem is also checked by computer in Lean (@sec:lean).

#proof(of: [@prop:split])[
  In #Ns the values $"Bb"$ and $"Nf"$ are designated, but
  $"Bb" and "Nf" = "Fb"$ is not. In NC, if the first marks of $x$ and $y$ are
  both $"t"$, so is the first mark of $x and y$.
]

= How the lower bounds work <sec:blocks>

== The plan

It remains to show that no smaller matrix can work. The plan has three steps.

+ Start with any matrix that fits AC. Merge values that always act alike. What is
  left obeys every law that NC obeys.
+ Sort the remaining values into groups, called #emph[blocks].
+ Show that there must be several blocks, and that some of them must be large.
  Then add up the sizes.

@fig:blocks shows the blocks of NC and of #Ns. In NC two values are in the same
block when their undefined marks are in the same places. The proofs show that a
matrix that fits AC needs at least as many values as the matching picture has.

#v(0.4em)
#[#fig-blocks <fig:blocks>]
#v(0.4em)

== Step 1: merge values that act alike

Let $frak(M) = ⟨A, D⟩$ be a matrix. Call two values $a$ and $b$
#emph[interchangeable] if no formula can tell them apart: for every formula
$chi(z, x_1, dots, x_k)$ and all values $c_1, dots, c_k$,
$ chi(a, c_1, dots, c_k) in D quad "if and only if" quad
  chi(b, c_1, dots, c_k) in D. $
In the literature this relation is the #emph[Leibniz congruence] of $D$
@wojcicki1988 @fjp2003 @font2016. Call $frak(M)$ #emph[reduced] if no two
different values are interchangeable.

#lemma[
  For every matrix $frak(M)$ there is a reduced matrix with the same valid
  arguments and no more values.
] <lem:reduce>

#proof[
  Being interchangeable is an equivalence relation. It respects the operations:
  if $a$ and $b$ are interchangeable, so are $a and c$ and $b and c$, because
  $chi(z and y, dots)$ is again a formula. The same holds for $c and a$ and $c and b$, for
  $or$, and for $not$. It never relates a designated value to an undesignated one, as the
  formula $chi = z$ shows. So merging interchangeable values gives a matrix, and
  the merging function is a strict map onto it. By @lem:strict the valid
  arguments stay the same. A formula that tells two values of $frak(M)$ apart
  also tells their images apart, so the new matrix is reduced.
]

From now on, $frak(M) = ⟨A, D⟩$ is a #emph[reduced] matrix that fits AC for one
premise.

#lemma[
  Every equation that holds in NC for all values holds in $frak(M)$ for all
  values.
] <lem:identities>

#proof[
  Let $sigma = tau$ be such an equation, and let $chi(z, x_1, dots, x_k)$ be any
  formula, where the $x_i$ do not occur in $sigma$ or $tau$, so that a valuation may
  give them any values. In NC,
  $chi(sigma, dots)$ and $chi(tau, dots)$ always have the same value, so each
  follows from the other. Since $frak(M)$ fits AC for one premise, the same is
  true in $frak(M)$. So for every valuation $v$ in $frak(M)$, no formula can tell
  $v(sigma)$ and $v(tau)$ apart. Since $frak(M)$ is reduced,
  $v(sigma) = v(tau)$.
]

So the laws listed in @sec:known hold in $frak(M)$. In particular, we get a
partial order on values by writing $a <= b$ when $a and b = a$.

#lemma[
  If $a <= b$ and $a$ is designated, then $b$ is designated. If $frak(M)$ fits AC
  for all premise sets, and $a$ and $b$ are designated, then $a and b$ is
  designated.
] <lem:filter>

#proof[
  In NC, $q$ follows from $p and q$, so this also holds in $frak(M)$. If
  $a <= b$ and $a in D$, then $a and b = a in D$, so $b in D$. For the second
  claim, $p and q$ follows in NC from the two premises $p$ and $q$.
]

== Step 2: sort the values into blocks <sec:step2>

For each value $a$ define a function $r_a$ on values by

$ r_a (z) = z and (z or a). $

If absorption held, $r_a$ would do nothing. In NC it has a simple meaning:
$r_a (z)$ #emph[is $z$ with $"u"$ written over every mark that is $"u"$ in] $a$.
To see this, look at one mark at a time. If the mark in $z$ or in $a$ is $"u"$,
the result is $"u"$. Otherwise absorption holds as in ordinary logic, and the
mark in $z$ stays.

#lemma[
  In $frak(M)$, for all $a$, $b$ and $z$:

  #block(inset: (left: 1.2em))[
    (i) $r_a (z) = z or (z and a)$;\
    (ii) $r_(a and b) (z) = r_(a or b) (z) = r_a (r_b (z)) = r_b (r_a (z))$;\
    (iii) $r_(not a) (z) = not r_a (not z)$;\
    (iv) $r_a (a) = a$.
  ]
] <lem:ridentities>

#proof[
  By @lem:identities it is enough to check these in NC, using the meaning of
  $r_a$ there. For (i), the argument just given also works for $z or (z and a)$.
  For (ii), a mark of $a and b$, or of $a or b$, is $"u"$ exactly when that mark
  of $a$ or of $b$ is $"u"$. For (iii), $not$ swaps the two marks. For (iv), the
  marks to be overwritten are $"u"$ already.
]

Two values $a$ and $b$ are in the same #emph[block] if $r_a$ and $r_b$ are the
same function. Write $[a]$ for the block of $a$. By (ii), $[a and b] = [a or b]$,
and this block depends only on $[a]$ and $[b]$. Call it the #emph[join] of $[a]$
and $[b]$, written $[a] union.sq [b]$. By (iii), $[not a]$ depends only on $[a]$.
Call $[not a]$ the #emph[mirror] of $[a]$. A block is #emph[symmetric] if it is
its own mirror.

#lemma[
  Blocks in $frak(M)$ have these properties.

  #block(inset: (left: 1.2em))[
    (a) Each block is closed under $and$ and $or$, and absorption holds inside
    it. So each block is a lattice in the order $<=$: any two of its values $a$ and $b$
    have a greatest lower bound $a and b$ and a least upper bound $a or b$.\
    (b) The join is commutative, associative and idempotent. So we get a partial
    order on blocks by writing $[a] subset.sq.eq [b]$ when
    $[a] union.sq [b] = [b]$.\
    (c) Taking mirrors preserves joins and the order on blocks, and doing it
    twice changes nothing. A block and its mirror have the same size.
  ]
] <lem:blocks>

#proof[
  (a) If $[a] = [b]$, then
  $r_(a and b) (z) = r_a (r_b (z)) = r_a (r_a (z)) = r_a (z)$, where the last
  step is (ii) with $b = a$. So $a and b$ is in the block, and by (ii) so is
  $a or b$. Next, $a and (a or b) = r_b (a) = r_a (a) = a$ by (iv), and
  $a or (a and b) = a$ in the same way by (i).
  (b) This follows from the same laws for $and$.
  (c) $[not (a and b)] = [not a or not b] = [not a] union.sq [not b]$, so joins
  are preserved, and with them the order. Double negation gives the rest: $not$
  is a one-to-one function from $[a]$ onto $[not a]$ and back.
]

One warning about direction. If $a <= b$ then $a = a and b$, so
$[a] = [a] union.sq [b]$ and $[b] subset.sq.eq [a]$. Smaller values sit in higher
blocks.

== Step 3: four facts about blocks

The first fact turns one block that is not symmetric into four different blocks.

#lemma[
  Suppose $[y]$ is not symmetric, $[c]$ is symmetric, and $[c] subset.sq.eq [y]$. Then
  $[c]$, $[y]$, $[not y]$ and $[y] union.sq [not y]$ are four different blocks.
] <lem:fourblocks>

#proof[
  Since $[y]$ is not symmetric, $[y]$ and $[not y]$ are different, and neither is
  symmetric. Neither is below the other: if $[y] subset.sq.eq [not y]$, then taking mirrors
  gives $[not y] subset.sq.eq [y]$, and the two would be equal. So their join is strictly
  above both. Taking mirrors in $[c] subset.sq.eq [y]$ gives $[c] subset.sq.eq [not y]$.
  Since $[c]$ is symmetric, it equals neither $[y]$ nor $[not y]$, so it is strictly below
  both.
]

The second fact gives us a value to start from.

#lemma[
  There is a designated value $x$ such that $x or not x$ is undesignated, and there is a
  symmetric block $[c]$ with $[c] subset.sq.eq [x]$.
] <lem:special>

#proof[
  Let $gamma = q and not q$ and $xi = p and gamma$. In NC, $xi or not xi$ does not follow
  from $xi$: take $p = "tu"$ and $q = "tt"$, so that $xi = "tu"$ is designated and
  $xi or not xi = "uu"$ is not. So it does not follow in $frak(M)$. Pick a valuation in
  $frak(M)$ that shows this, and let $x$ and $c$ be the values of $xi$ and $gamma$. Then $x$
  is designated and $x or not x$ is not. The block $[c]$ is symmetric, because $not c$ is
  the value of $not q or q$ and $[a or b] = [a and b]$ for all $a$ and $b$. Since $x <= c$,
  we have $[c] subset.sq.eq [x]$.
]

The third fact finds blocks that are not symmetric.

#lemma[
  Let $x$ be as in @lem:special. If $y$ is designated and $y <= x$, then $[y]$ is not
  symmetric.
] <lem:key>

#proof[
  Suppose $[y]$ is symmetric. Since $y <= x$, we have $[x] subset.sq.eq [y]$. Take
  mirrors to get $[not x] subset.sq.eq [not y] = [y]$. So
  $[y and not x] = [y] union.sq [not x] = [y]$, which means that $y$ and
  $w = y and not x$ are in the same block. Since $w <= y$, absorption in that block gives
  $y or w = y$ (@lem:blocks). By the distributive law,
  $ y and (x or not x) = (y and x) or (y and not x) = y or (y and not x) = y. $
  So $y <= x or not x$. Since $y$ is designated, @lem:filter says that
  $x or not x$ is designated. This is a contradiction.
]

The fourth fact finds one large symmetric block.

#lemma[
  Some symmetric block has at least four values. It contains a designated value
  $d$ and an undesignated value $e$.
] <lem:four>

#proof[
  Consider the formulas
  $ P = p and not p, quad Q = q or not q, quad
    sigma = P and (P or Q), quad tau = Q and (Q or P). $
  Here $sigma$ is $r_Q (P)$ and $tau$ is $r_P (Q)$. In NC, take $p = "tt"$ and
  $q = "ff"$. Then $sigma = "tt"$ is designated and $tau = "ff"$ is not. So
  $tau$ does not follow from $sigma$ in NC, and hence not in $frak(M)$. Pick a
  valuation in $frak(M)$ that shows this, and let $d$ and $e$ be the values of
  $sigma$ and $tau$. Then $d$ is designated and $e$ is not.

  We need three facts, which we check in NC and carry over by @lem:identities.
  In NC, if $p$ or $q$ has a $"u"$, then $sigma = tau = "uu"$. If not, then
  $sigma = P$ and $tau = Q$, and there $P and not P = P$ and $not Q and Q = not Q$. Either
  way:

  - $r_sigma (z) = r_(not sigma) (z) = r_tau (z)$ for every $z$, because $sigma$,
    $not sigma$ and $tau$ have $"u"$ in the same places, so $[d] = [not d] = [e]$;
  - $sigma and not sigma = sigma$, so $d <= not d$;
  - $not tau and tau = not tau$, so $not e <= e$.

  So $d$ and $e$ are in one symmetric block. That block is a lattice, and $not$
  reverses its order: if $a <= b$ then $not a = not (a and b) = not a or not b$, so
  $not b <= not a$. If $d <= e$, then $e$ is designated by @lem:filter, which
  is false. If $e <= d$, then $not d <= not e$, so
  $ d <= not d <= not e <= e, $
  and again $d <= e$, which is false. So neither of $d$ and $e$ is below the
  other. In a lattice, $d and e$ and $d or e$ are then two more values, different
  from $d$, from $e$ and from each other. That makes four.
]

The values $x$, $c$, $d$ and $e$ come from two different valuations. That does no harm.
From here on we use them only as values of $frak(M)$.

= Seven is the minimum for one premise <sec:seven>

#theorem[
  A matrix that fits AC for one premise has at least seven values.
] <thm:seven-lower>

#proof[
  By @lem:reduce we may assume that the matrix is reduced. Take $x$ and $[c]$ from
  @lem:special. By @lem:key with $y = x$, the block $[x]$ is not symmetric. So by
  @lem:fourblocks, $[c]$, $[x]$, $[not x]$ and $[x] union.sq [not x]$ are four different
  blocks.

  By @lem:four some symmetric block has at least four values. It is not $[x]$ or
  $[not x]$. If it is one of the other two, there are at least $4 + 1 + 1 + 1 = 7$ values.
  If it is a fifth block, there are at least $4 + 1 + 1 + 1 + 1 = 8$. Either way there are
  at least seven.
]

Together with @thm:seven-upper this proves @thm:seven. The block sizes of #Ns are
exactly $4, 1, 1, 1$ (@fig:blocks, right).

= Nine is the minimum for all premise sets <sec:nine>

Now two designated values can be joined with $and$, and the result is still designated.
This forces two of the four blocks to have at least two values each.

#theorem[
  A matrix that fits AC for all premise sets has at least nine values.
] <thm:nine-lower>

#proof[
  Again assume that the matrix is reduced. It fits AC for one premise, so everything above
  applies. Take $x$ from @lem:special, take $d$ and $e$ from @lem:four, and let
  $ y = x and d. $

  #emph[The blocks.] Since $x$ and $d$ are both designated, so is $y$, by @lem:filter.
  Since $y <= x$, the block $[y]$ is not symmetric, by @lem:key. Since $y <= d$, we have
  $[d] subset.sq.eq [y]$, and $[d]$ is symmetric. So by @lem:fourblocks, $[d]$, $[y]$,
  $[not y]$ and $[y] union.sq [not y]$ are four different blocks.

  #emph[The sizes.] By @lem:four, $[d]$ has at least four values. Next look at
  $y and e$. Since $[e] = [d] subset.sq.eq [y]$, we have
  $[y and e] = [y] union.sq [e] = [y]$. So $y and e$ is in the same block as $y$.
  But $y and e <= e$ and $e$ is undesignated, so $y and e$ is undesignated by
  @lem:filter. Since $y$ is designated, these are two different values. So $[y]$
  has at least two values, and by @lem:blocks so does its mirror $[not y]$. The
  join has at least one. So there are at least $4 + 2 + 2 + 1 = 9$ values.
]

Since NC has nine values, this proves @thm:nine. The block sizes of NC are exactly
$4, 2, 2, 1$ (@fig:blocks, left).

#block(sticky: true)[The full strength of "all premise sets" is not needed.]

#corollary[
  Suppose a matrix fits AC for one premise, and the argument from $p$ and $q$ to
  $p and q$ is valid in it. Then it has at least nine values.
] <cor:adjunction>

#proof[
  The proof of @thm:nine-lower uses more than one premise only to show that $y$ is
  designated, and there it uses only this argument.
]

So this single argument makes the difference between seven and nine.

= What is new, and what is still open <sec:new>

#emph[Credit.] The nine-valued matrix is Ferguson's @ferguson2016. The proposal
that seven values are enough is Fine's @fine2016[p. 223]. The construction behind
#Ns is Zach's @zach2023[pp. 170--171], with the two changes described in @sec:n7. The
sixteen matrices that Zach tested all fail, even for one premise. Splitting an undesignated
value instead gives one that works. For all premise sets nothing can carry out Fine's
proposal, since nine values are needed.

#emph[What we claim.] We claim the proofs of both exact minimum numbers. We also found no
earlier seven-valued matrix that was written out with a proof that it fits AC for one
premise. We looked in the works that cite Zach's paper, in
the arXiv papers of the authors who work on AC, and in recent papers on its
algebra. Such a search cannot show that none exists. In particular, we have
not read Ferguson's book on related logics @ferguson2017. It
predates Zach's preprint.

#emph[Related work.] #cite(<psz2026>, form: "prose") and
#cite(<psbz2026>, form: "prose") study the algebra of NC and its relatives. Their
results are about equations and about implications between equations. They do not give
either minimum number for matrices with one fixed set of designated values. (An algebra is a set of values with the three
operations, but with no choice of designated values.) The first paper shows that a seven-element
algebra satisfies exactly the same equations as NC. It comes from a construction of
#cite(<randriamahazaka2022>, form: "prose"), and it is not the algebra of #Ns. We tried all
128 ways to choose its designated values, and none of them fits AC for one premise. #cite(<rubinszmuc2022>, form: "prose") describe AC by a pair of matrices
and by a single matrix with thirteen values.
#cite(<szmuczirattu2025>, form: "prose") use tables whose entries can hold several
values, plus extra rules about which valuations are allowed. There four values are
enough.

#block(sticky: true)[#emph[Further questions.] Three questions go beyond the proofs in this
paper.]

- Is there a proof by hand that #Ns is the only seven-valued matrix that fits AC for one
  premise? The computer search says that it is, up to renaming the values (@sec:search).
  The search covers every case, because by @thm:seven-lower a seven-valued matrix that fits
  AC is already reduced.
- Is NC the only nine-valued matrix that fits AC for all premise sets? Our search
  stopped at eight values.
- Which of the two readings of "characterizes" is the better one for Angell's logic?
  We take no view.

= How this result was obtained <sec:how>

This work was done largely by AI systems, under the author's direction. An
automated sweep of published open problems found the question. Anthropic's Claude
models (Opus 5, 5.5 and 5.6, and Fable 5.2) found the seven-valued matrix, wrote
and ran the search, wrote the Lean files and drafted this paper. OpenAI's GPT-6.3
Astra, acting as an independent reviewer, found the proofs of the two lower bounds
in Sections 4 to 6. Two other AI reviewers each rebuilt the search from the problem
statement, and two more checked every step of drafts of this paper. The author directed the work, decided what to claim, and is responsible for
the paper, but did not personally check every mathematical step. Readers do not
have to take the result on trust: the proofs above are complete, and @sec:lean and
@sec:repro say how to check the rest.

#counter(heading).update(0)
#set heading(numbering: "A.1", supplement: [Appendix])

= The computer search <sec:search>

The search came before the proofs, and it agrees with them. Nothing in
Theorems 1 and 2 depends on it.

#emph[What was searched.] By @lem:reduce and @lem:identities it is enough to look
at reduced matrices that obey the laws of NC. The search uses the laws listed in
@sec:known. An algebra that obeys them is called a #emph[De Morgan bisemilattice]
(DMBL). It is fixed by $and$ and $not$ alone, since
$a or b = not (not a and not b)$. The program lists all such algebras with at most
eight values, up to renaming. For each one it tries every set of designated values
that @lem:filter allows. For all premise sets, these are the sets closed upward and
under $and$ (filters). For one premise, they are the sets closed upward (up-sets).
The empty set and the set of all values are left out, since both accept the one-premise
argument from $p$ to $q$, which fails in NC.
It then applies two tests that every matrix that fits AC must pass: it must not
accept an argument that FDE rejects, and it must not accept an argument that
AC#sub[2] rejects. The tests use formulas in two variables. Up to the laws of NC there are
only 266 of them. For FDE, and then for AC#sub[2], the program fixes one valuation of the
two variables from which formulas reach all four values. For one premise, the matrix must
reject the step from each formula that is designated there to each formula that is not.
For all premise sets, all the formulas designated there are taken together as the
premises. A reduced matrix that passes both tests is called
a survivor.

#figure(kind: table, supplement: [Table], caption: [
  The search, by number of values. "Reduced" counts the matrices with no
  interchangeable values. "Survivors" are the reduced matrices that pass both tests.
])[
  #set text(size: 8.4pt, font: "Avenir Next")
  #table(
    columns: 9,
    align: (left, right, right, right, right, right, right, right, right),
    stroke: none,
    inset: (x: 4.0pt, y: 2.8pt),
    table.hline(stroke: 0.5pt + ink),
    table.cell(rowspan: 2, align: left + horizon)[#text(weight: "medium")[values]],
    table.cell(colspan: 2, align: center)[#text(weight: "medium")[algebras]],
    table.cell(colspan: 3, align: center)[#text(weight: "medium")[all premise sets]],
    table.cell(colspan: 3, align: center)[#text(weight: "medium")[one premise]],
    [semilattices], [DMBL],
    [filters], [reduced], [survivors],
    [up-sets], [reduced], [survivors],
    table.hline(stroke: 0.4pt + rule),
    [1], [1], [1], [0], [0], [0], [0], [0], [0],
    [2], [1], [2], [2], [2], [0], [2], [2], [0],
    [3], [2], [5], [8], [4], [0], [10], [6], [0],
    [4], [5], [17], [42], [6], [0], [61], [17], [0],
    [5], [15], [52], [166], [4], [0], [291], [40], [0],
    [6], [53], [207], [848], [4], [0], [1,791], [126], [0],
    [7], [222], [845], [4,171], [5], [0], [10,752], [375], [*1*],
    [8], [1,078], [4,097], [24,032], [9], [0], [76,188], [1,278], [6],
    table.hline(stroke: 0.5pt + ink),
  )
]

#v(0.3em)
#emph[What was found.] All counts are up to renaming the values. The only survivor
with seven values is #Ns. The six with eight values were not studied further,
since seven values are already enough. For all premise sets there is no survivor
with eight or fewer values.

#emph[Checks on the program.] The semilattice counts match the published sequence
A006966 in the OEIS. NC and FC pass both tests, as they should. All sixteen of
Zach's matrices are rejected. NC as defined here agrees, entry for entry, with
Zach's file for the MUltlog system @multlog.

#emph[Independent versions.] Five other programs, which share no code with the first,
rebuilt the search. One goes up to five values and four go up to eight. The last two were
written by AI reviewers that saw only drafts of this paper. All agree with the table.

#emph[Certificates.] One of these programs, written in C, also wrote down a reason for
every rejection, as a certificate that a separate program can check. The filters and
up-sets in the table add up to 118,364 cases. Of these, 13 pass both tests: the seven
survivors, and six eight-valued matrices that are not reduced and turn into #Ns when
interchangeable values are merged. The other 118,351 cases are rejected. All 118,351
certificates were checked, with no failures.

= The Lean files <sec:lean>

Lean is a program that checks proofs line by line @lean4. Our Lean files state the
definitions and both theorems, and prove part of them.

- `claimS_upper`: #Ns fits AC for one premise (@thm:seven-upper). *Proved.*
- `n7_not_adjunctive`: the argument in @prop:split fails in #Ns. *Proved.*
- `nc_adjunctive`: the same argument holds in NC. *Proved.*
- `claimM_upper` (finite lists of premises) and `claimM_upperP` (any set of premises): NC
  agrees with itself, which is true by definition. *Proved.*
- `claimS_lower`: at least seven values are needed (@thm:seven-lower).
  #text(fill: teal)[*Not proved in Lean.*]
- `claimM_lower` (finite lists of premises): at least nine values are needed
  (@thm:nine-lower). #text(fill: teal)[*Not proved in Lean.*] The version for any set of
  premises, `claimM_lowerP`, is derived from it, so it is not proved in Lean either.

So @thm:seven-upper and @prop:split are fully checked in Lean. The two lower bounds
are not. They are stated there and marked with `sorry`, Lean's word for a missing
proof, and nothing marked as proved depends on them. Their proofs are the ones in
Sections 4 to 6.

The proved statements use only Lean's standard axioms (`propext`,
`Classical.choice` and `Quot.sound`). The files need no outside library, and they
build in a few seconds. They also prove that FDE does not fit AC for one premise
and that #Ns does not fit AC for all premise sets, which guards against definitions
that would make every claim true.

= How to check the results <sec:repro>

The files are at
#link("https://github.com/ajghergich/math-is-hard/tree/main/results/angell-ac-minimal-matrix")[github.com/ajghergich/math-is-hard],
in the folder `results/angell-ac-minimal-matrix`. The README there gives the commands.

- `check_handproofs.py` checks every calculation in NC and #Ns that the proofs use,
  and the count of 18 and 18 entries in @rem:correction. It runs in under a second.
- `search/acsearch.c` is the search in @sec:search, and `search/check_survivors.py` checks
  that its seven-valued survivors are all copies of #Ns.
- `search/indep2.c` is the independent C version, which writes the certificates, and
  `search/verify_certs.py` checks them.
- `lean/` holds the Lean files, and `check.py` in that folder rebuilds them and lists
  the axioms that each result uses.
- `paper/` holds the source of this paper. The README gives the command that builds it.

#v(0.6em)
#set text(size: 0.92em)
#set par(spacing: 0.6em, leading: 0.56em)
#bibliography("refs.bib", title: [References], style: "harvard-cite-them-right")
