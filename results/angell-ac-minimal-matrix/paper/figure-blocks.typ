// Figure 2: the blocks of NC and of N7, side by side.
// Block contents and order computed from the tables (code/check_handproofs.py).
// Circuit atlas style: flat teal fill = designated, open disc = undesignated.

#import "preamble.typ": ink, teal, muted, rule

#let R = 3.6mm       // disc radius
#let STEP = 9mm      // distance between disc centres in one box
#let BH = 9.6mm      // box height
#let PW = 72mm       // panel width
#let ROWS = (5mm, 22mm, 39mm)   // centre heights: top, middle, bottom

#let bwidth(n) = (n - 1) * STEP + 2 * R + 3mm

#let block-box(cx, cy, vals, size-dx: none) = {
  let w = bwidth(vals.len())
  place(dx: cx - w / 2, dy: cy - BH / 2,
    rect(width: w, height: BH, radius: 2.2mm, fill: white, stroke: 0.65pt + ink))
  for (i, d) in vals.enumerate() {
    let x = cx - (vals.len() - 1) * STEP / 2 + i * STEP
    place(dx: x - R, dy: cy - R,
      circle(radius: R, fill: if d.at(1) { teal } else { white },
        stroke: if d.at(1) { none } else { 0.59pt + ink }))
    place(dx: x - R, dy: cy - R, box(width: 2 * R, height: 2 * R,
      align(center + horizon, text(font: "Avenir Next", size: 8.2pt,
        fill: if d.at(1) { white } else { ink })[#d.at(0)])))
  }
}

#let size-label(x, y, n) = place(dx: x - 3mm, dy: y - 2.4mm,
  box(width: 6mm, height: 4.8mm, align(center + horizon,
    text(font: "Avenir Next", size: 10pt, weight: "bold", fill: ink)[#n])))

// vals: (name, designated)
#let panel(title, top, left, right, bottom) = box(width: PW, height: 53mm)[
  #let mid = PW / 2
  #let off = 18mm
  #let (y1, y2, y3) = ROWS
  #for (a, b) in (((mid, y1), (mid - off, y2)), ((mid, y1), (mid + off, y2)),
                  ((mid - off, y2), (mid, y3)), ((mid + off, y2), (mid, y3))) {
    place(line(start: a, end: b, stroke: 0.65pt + ink))
  }
  #block-box(mid, y1, top)
  #block-box(mid - off, y2, left)
  #block-box(mid + off, y2, right)
  #block-box(mid, y3, bottom)
  #size-label(mid + bwidth(top.len()) / 2 + 4mm, y1, top.len())
  #size-label(mid - off - bwidth(left.len()) / 2 - 4mm, y2, left.len())
  #size-label(mid + off + bwidth(right.len()) / 2 + 4mm, y2, right.len())
  #size-label(mid + bwidth(bottom.len()) / 2 + 4mm, y3, bottom.len())
  #place(dx: 0mm, dy: 47.5mm, box(width: PW,
    align(center, text(font: "Charter", size: 10pt)[#title])))
]

#let fig-blocks = figure(
  placement: auto,
  grid(columns: 2, column-gutter: 6mm,
    panel([NC: #h(0.2em) $4 + 2 + 2 + 1 = 9$],
      (("uu", false),),
      (("ut", false), ("uf", false)),
      (("fu", false), ("tu", true)),
      (("ft", false), ("ff", false), ("tt", true), ("tf", true))),
    panel([$upright(N)_7$: #h(0.2em) $4 + 1 + 1 + 1 = 7$],
      (("Fb", false), ("Nb", false), ("Bb", true), ("Tb", true)),
      (("Nt", false),),
      (("Nf", true),),
      (("Nn", true),))),
  caption: [
    The blocks of NC (left) and of $upright(N)_7$ (right). Each box is one block,
    and the number beside it is its size. Filled discs are designated values.
    A line joins a block to the next one above it in the order of @sec:step2. The box
    with four values is at the bottom for NC and at the top for $upright(N)_7$.
    Negation swaps the left and right boxes of each picture and sends the top box
    and the bottom box to themselves. In each picture, add the four sizes to get
    the number of values.
  ],
)
