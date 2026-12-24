// Shared styling for the Angell AC paper.
// Charter for text and headings, New Computer Modern Math for formulas,
// Avenir Next for figure labels: the project's Circuit atlas pairing.

#let ink = rgb("#202324")
#let teal = rgb("#005B55")
#let muted = rgb("#4A5151")
#let rule = rgb("#B3BABB")

// Truth values are set upright, so they never look like variables.
#let V(s) = math.upright(s)

// Entailment with a subscript to the right of the turnstile.
#let ent = math.scripts(math.tack.rr)

#let paper(title: "", author: "", date: "", abstract: [], body) = {
  set page(
    paper: "a4",
    margin: (top: 2.6cm, bottom: 2.4cm, left: 2.7cm, right: 2.7cm),
    numbering: "1",
    number-align: center,
  )
  set text(font: "Charter", size: 10.5pt, fill: ink, lang: "en")
  set par(justify: true, leading: 0.64em, spacing: 0.86em, first-line-indent: 1.2em)
  show math.equation: set text(font: "New Computer Modern Math", size: 10.5pt)
  set heading(numbering: "1.1")
  set sub(typographic: false, size: 0.72em, baseline: 0.18em)

  show heading.where(level: 1): it => {
    v(1.4em, weak: true)
    set text(size: 11.5pt, weight: "bold")
    block(it)
    v(0.5em, weak: true)
  }
  show heading.where(level: 2): it => {
    v(1.0em, weak: true)
    set text(size: 10.5pt, weight: "bold")
    block(it)
    v(0.35em, weak: true)
  }
  show link: set text(fill: teal)
  show figure.caption: set align(left)
  show figure.caption: set text(size: 9.2pt)
  show figure.where(kind: image): set figure(gap: 1.0em)
  set footnote.entry(separator: line(length: 32%, stroke: 0.5pt + rule))
  show footnote.entry: set text(size: 8.8pt)

  // title block
  align(center)[
    #block(width: 100%)[
      #set par(first-line-indent: 0em, justify: false)
      #text(size: 16pt, weight: "bold")[#title]
      #v(1.1em, weak: true)
      #text(size: 11pt)[#author]
      #v(0.3em, weak: true)
      #text(size: 9.5pt, fill: muted)[#date]
    ]
  ]
  v(1.4em)

  block(inset: (left: 1.2em, right: 1.2em))[
    #set par(first-line-indent: 0em, justify: true)
    #set text(size: 9.6pt)
    #text(weight: "bold")[Abstract.] #abstract
  ]
  v(1.4em)

  body
}

// Theorem-like blocks.  They are figures of kind "thmenv" so that `@label`
// works; the show rule below strips the usual figure chrome and prints
//   **Theorem 7 (name).** body
// One counter runs across all of them, numbered 1, 2, 3, ... through the paper.
#let thmbox(kind, body, name: none, slant: true) = figure(
  if slant { emph(body) } else { body },
  kind: "thmenv",
  supplement: kind,
  numbering: "1",
  caption: name,
  outlined: false,
)

#let thmrules(doc) = {
  show figure.where(kind: "thmenv"): it => align(left, block(
    width: 100%, above: 1.0em, below: 1.0em,
  )[
    #set align(left)
    #set par(first-line-indent: 0em, justify: true)
    #text(weight: "bold")[
      #it.supplement #context it.counter.display(it.numbering)#{
        if it.caption != none [ (#it.caption.body)]
      }.
    ]
    #h(0.35em)#it.body
  ])
  show figure.where(kind: "thmenv"): set block(breakable: true)
  doc
}

#let theorem(body, name: none) = thmbox("Theorem", body, name: name)
#let lemma(body, name: none) = thmbox("Lemma", body, name: name)
#let prop(body, name: none) = thmbox("Proposition", body, name: name)
#let corollary(body, name: none) = thmbox("Corollary", body, name: name)
#let definition(body, name: none) = thmbox("Definition", body, name: name, slant: false)
#let remark(body, name: none) = thmbox("Remark", body, name: name, slant: false)

#let proof(body, of: none) = block(width: 100%, above: 0.8em, below: 1.0em)[
  #set par(first-line-indent: 0em)
  #if of == none [#emph[Proof.]] else [#emph[Proof of #of.]] #h(0.2em)#body #h(0.3em)#box(height: 0.72em, width: 0.72em,
    stroke: 0.6pt + ink)
]
