// Figure 1: the order diagram of N7.
// Drawn from the meet table in Defs.lean / REPORT.md section 3: a <= b iff a & b = a.
// Circuit atlas style: white ground, charcoal ink, one flat teal accent,
// designated values distinguished by FILL as well as colour so the figure
// reads in grayscale.  Labels in Avenir Next, per FIGURE-STYLE.md.

#import "preamble.typ": ink, teal, muted, rule

// node positions in mm, y measured downward
#let NODES = (
  (name: "Nn", x: 66, y: 2,  des: true),
  (name: "Tb", x: 18, y: 17, des: true),
  (name: "Nt", x: 54, y: 17, des: false),
  (name: "Nf", x: 80, y: 17, des: true),
  (name: "Bb", x: 10, y: 32, des: true),
  (name: "Nb", x: 42, y: 32, des: false),
  (name: "Fb", x: 26, y: 47, des: false),
)

// covering pairs (lower, upper)
#let EDGES = (
  ("Fb", "Bb"), ("Fb", "Nb"),
  ("Bb", "Tb"), ("Nb", "Tb"),
  ("Nb", "Nt"), ("Nb", "Nf"),
  ("Nt", "Nn"), ("Nf", "Nn"),
)

#let pos(n) = {
  let f = NODES.filter(d => d.name == n).first()
  (f.x * 1mm, f.y * 1mm)
}

#let n7diagram = {
  let R = 3.8mm           // node radius
  let W = 92mm
  let H = 52mm
  box(width: W, height: H)[
    // edges first, so the nodes sit on top of them
    #for (a, b) in EDGES {
      let (ax, ay) = pos(a)
      let (bx, by) = pos(b)
      place(line(start: (ax, ay), end: (bx, by), stroke: 0.65pt + ink))
    }
    #for d in NODES {
      let (x, y) = pos(d.name)
      place(dx: x - R, dy: y - R,
        if d.des {
          circle(radius: R, fill: teal, stroke: none)
        } else {
          circle(radius: R, fill: white, stroke: 0.59pt + ink)
        })
      place(dx: x - R, dy: y - R,
        box(width: 2 * R, height: 2 * R)[
          #align(center + horizon)[
            #text(font: "Avenir Next", size: 8.4pt,
                  fill: if d.des { white } else { ink })[#d.name]
          ]
        ])
    }
    // diamond annotations, placed in the two empty corners so that no leader
    // line is needed: the FDE copy fills the lower left, the AC2 copy the
    // upper right.
    #place(dx: 0mm, dy: 42.5mm,
      text(font: "Avenir Next", size: 8.4pt, fill: muted)[copy of FDE])
    #place(dx: 75mm, dy: 1mm,
      text(font: "Avenir Next", size: 8.4pt, fill: muted)[copy of AC#sub[2]])
  ]
}

#let fig-n7 = figure(
  n7diagram,
  caption: [
    The seven values of $upright(N)_7$. A line goes up from $a$ to $b$ when $a$ is
    just below $b$ in the order given by $a and b = a$. Filled discs are
    designated and open discs are not. The lower left diamond is a copy of FDE and
    the upper right diamond is a copy of AC#sub[2]. They share only the value
    $"Nb"$. In the upper right copy, "or" is the same operation as "and". To see why two passing sentences can have a failing "and", start at
    the filled discs $"Bb"$ and $"Nf"$ and move down. The only value below both is
    $"Fb"$, and it is open.
  ],
)
