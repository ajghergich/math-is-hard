"""Build the four-page order-eight symmetric matrix preprint."""

import argparse
from itertools import combinations, permutations
from math import hypot
import os
from pathlib import Path
from xml.sax.saxutils import escape

from reportlab.lib.colors import HexColor, white
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import Paragraph


TITLE = "The maximum squared inverse norm of an 8 × 8 symmetric binary matrix"
PAPER_NAME = "symmetric-binary-matrices-order-eight.pdf"
AUTHOR = "AJ Ghergich"
LEFT, RIGHT = 57, 555
WIDTH = RIGHT - LEFT
MID = (LEFT + RIGHT) / 2

INK = HexColor("#202324")
TEAL = HexColor("#005B55")
MUTED = HexColor("#4A5151")
RULE = HexColor("#B3BABB")
SERIF = "LiberationSerif-Regular"
ITALIC = "LiberationSerif-Italic"
BOLD = "LiberationSerif-Bold"
SANS = "LiberationSans-Regular"
SANS_BOLD = "LiberationSans-Bold"
MONO = "LiberationMono-Regular"

GRAPH = "GCRdrs"
MASKS = (15, 23)
SWAPS = ((0, 1), (3, 4), (6, 7))
VERTICES = tuple(range(8))
# Keep the drawing symmetric under the same permutation as the graph.
VERTEX_POSITIONS = ((-86, 21), (86, 21), (0, 31), (-84, 112),
                    (84, 112), (0, 0), (-25, 63), (25, 63))
# A straight drawing of this graph has one crossing at these positions.
CROSSING = ((3, 7), (4, 6))

# This is the exact inverse of GCRdrs with diagonal mask 15.
# See the winning-matrix certificate in the computational supplement.
INVERSE = (
    (6, -4, -2, -10, 9, -2, 7, -3),
    (-4, 3, 1, 7, -6, 2, -5, 2),
    (-2, 1, 1, 3, -3, 1, -2, 1),
    (-10, 7, 3, 18, -16, 4, -12, 5),
    (9, -6, -3, -16, 14, -4, 11, -4),
    (-2, 2, 1, 4, -4, 1, -3, 1),
    (7, -5, -2, -12, 11, -3, 8, -3),
    (-3, 2, 1, 5, -4, 1, -3, 1),
)
MAXIMUM = 2670

GRAPH_DIGEST = "546a249902101c97d3aa590f93e53366854bd0a6f405aa59bdb32d25c57f845a"
MATRIX_DIGEST = "417f6ec60f4dd36c3c85e6627020e92423149df31bd4d26f7b141222c2f5a37f"
SCORE_DIGEST = "24aac76b1567d97c307009f00e7fe5d5ed4eee6a8d2c150cd274dc11265efb67"
ORIGINAL = "https://www.neilsloane.com/doc/RLG/anti.pdf"
DOI = "https://doi.org/10.1016/0024-3795(84)90090-9"
MAHAJAN = (
    "https://github.com/Siddhartha-Mahajan/oeis-sequences-audit/blob/"
    "1417faaafff62c81b9a2df184a211275cf54a47c/entries/bound_progress/A005312"
)
IRVINE = (
    "https://github.com/archmageirvine/joeis/blob/"
    "dc1ef87d120b1baeb8d345ae7e3de8b3f38b707e/src/irvine/oeis/a005/A005312.java"
)
MCKAY = "https://users.cecs.anu.edu.au/~bdm/data"
OEIS = "https://oeis.org"
SUPPLEMENT = "https://github.com/ajghergich/math-is-hard/tree/main/results/symmetric-binary-inverse-8"


def register_fonts():
    folder = Path(__file__).with_name("fonts")
    for font in (SERIF, ITALIC, BOLD, SANS, SANS_BOLD, MONO):
        pdfmetrics.registerFont(TTFont(font, folder / f"{font}.ttf"))
    pdfmetrics.registerFontFamily(SERIF, normal=SERIF, italic=ITALIC, bold=BOLD)


def decode_edges(record):
    bits = "".join(f"{ord(ch) - 63:06b}" for ch in record[1:])
    if record[0] != "G" or len(bits) != 30 or bits[28:] != "00":
        raise ValueError("Expected a graph6 record for eight vertices")
    pairs = ((i, j) for j in VERTICES for i in range(j))
    return tuple(pair for pair, bit in zip(pairs, bits) if bit == "1")


def diagonal_vertices(mask):
    return tuple(i for i in VERTICES if mask & (1 << i))


def matrix(edges, mask):
    marked = diagonal_vertices(mask)
    return tuple(tuple(int(i in marked) if i == j
                       else int((min(i, j), max(i, j)) in edges)
                       for j in VERTICES) for i in VERTICES)


def edge_image(edges, vertex_order):
    return {tuple(sorted((vertex_order[i], vertex_order[j]))) for i, j in edges}


def permutation_from_swaps():
    swap = list(VERTICES)
    for i, j in SWAPS:
        swap[i], swap[j] = swap[j], swap[i]
    return tuple(swap)


def check_figure_data(edges, winner):
    swap = permutation_from_swaps()
    automorphisms = {p for p in permutations(VERTICES)
                     if edge_image(edges, p) == set(edges)}
    if automorphisms != {VERTICES, swap}:
        raise ValueError("The displayed graph automorphisms do not match the source")
    if {swap[i] for i in diagonal_vertices(MASKS[0])} != set(diagonal_vertices(MASKS[1])):
        raise ValueError("The displayed permutation does not exchange the masks")
    for a, b in ((winner, INVERSE), (INVERSE, winner)):
        for i in VERTICES:
            for j in VERTICES:
                if sum(a[i][k] * b[k][j] for k in VERTICES) != int(i == j):
                    raise ValueError("The displayed inverse product is incorrect")
    row_squares = [sum(value * value for value in row) for row in INVERSE]
    if sum(row_squares) != MAXIMUM:
        raise ValueError("The displayed inverse does not attain the maximum")
    return row_squares


def line(c, x1, y1, x2, y2, color=RULE, weight=0.6):
    c.setStrokeColor(color)
    c.setLineWidth(weight)
    c.line(x1, y1, x2, y2)


def text(c, x, y, content, *, font=SERIF, size=11, color=INK, align="left"):
    c.setFont(font, size)
    c.setFillColor(color)
    if align == "center":
        c.drawCentredString(x, y, content)
    elif align == "right":
        c.drawRightString(x, y, content)
    else:
        c.drawString(x, y, content)


def paragraph(c, top, content, *, x=LEFT, width=WIDTH, size=11.5,
              leading=15.2, font=SERIF, alignment=0, color=INK):
    style = ParagraphStyle(
        "paper", fontName=font, fontSize=size, leading=leading,
        textColor=color, alignment=alignment, splitLongWords=False,
    )
    block = Paragraph(content, style)
    _, h = block.wrap(width, 700)
    block.drawOn(c, x, top - h)
    return top - h


def display(c, top, content, number):
    bottom = paragraph(c, top - 4, content, size=14, leading=24, alignment=TA_CENTER)
    text(c, RIGHT, bottom + 10, f"({number})", size=10, align="right")
    return bottom - 2


def heading(c, y, title):
    text(c, LEFT, y, title, size=17, font=BOLD)
    return y - 13


def link(url, label):
    return f'<link href="{escape(url)}" color="{TEAL.hexval()}">{escape(label)}</link>'


def start_page(c, topic, key, *, first=False):
    c.bookmarkPage(key)
    c.addOutlineEntry(topic, key)
    text(c, LEFT, 750, "MATH IS HARD", font=SANS_BOLD, size=9, color=TEAL)
    text(c, RIGHT, 750, "RESEARCH NOTE" if first else topic, font=SANS,
         size=9, color=MUTED, align="right")
    line(c, LEFT, 738, RIGHT, 738)
    line(c, LEFT, 57, RIGHT, 57)
    text(c, LEFT, 40, "A. Ghergich", font=SANS, size=8.5, color=MUTED)
    text(c, RIGHT, 40, str(c.getPageNumber()), font=SANS, size=8.5,
         color=MUTED, align="right")


def end_page(c, y):
    if y < 74:
        raise ValueError(f"Text reaches the footer on page {c.getPageNumber()} at {y:.1f}")
    c.showPage()


def draw_matrix(c, center_x, label_y, rows, label, col_step):
    paragraph(c, label_y + 5, label, x=center_x - 60, width=120, size=15,
              leading=18, alignment=TA_CENTER)
    left_col = center_x - 3.5 * col_step
    top_row = label_y - 30
    row_step = 17
    for i, row in enumerate(rows):
        for j, value in enumerate(row):
            content = str(value).replace("-", "−")
            text(c, left_col + j * col_step, top_row - row_step * i, content,
                 align="center", size=12)
    bracket_left = left_col - 14
    bracket_right = left_col + 7 * col_step + 14
    top = top_row + 12
    bottom = top_row - 7 * row_step - 5
    for x, direction in ((bracket_left, 1), (bracket_right, -1)):
        line(c, x, bottom, x, top, INK, 0.72)
        line(c, x, top, x + direction * 4, top, INK, 0.72)
        line(c, x, bottom, x + direction * 4, bottom, INK, 0.72)
    return bottom


def segment_intersection(a, b, c, d):
    """Return the interior intersection of two drawing segments, if any."""
    abx, aby = b[0] - a[0], b[1] - a[1]
    cdx, cdy = d[0] - c[0], d[1] - c[1]
    area = abx * cdy - aby * cdx
    if area == 0:
        return None
    acx, acy = c[0] - a[0], c[1] - a[1]
    t = (acx * cdy - acy * cdx) / area
    u = (acx * aby - acy * abx) / area
    if 0 < t < 1 and 0 < u < 1:
        return a[0] + t * abx, a[1] + t * aby
    return None


def crossing_point(edges):
    crossings = {}
    for e, f in combinations(edges, 2):
        if set(e) & set(f):
            continue
        point = segment_intersection(*(VERTEX_POSITIONS[i] for i in e + f))
        if point:
            crossings[tuple(sorted((e, f)))] = point
    if crossings.keys() != {CROSSING}:
        raise ValueError("The crossing gap does not match the drawing")
    return crossings[CROSSING]


def draw_graph(c, center_x, bottom_y, edges, mask, crossing):
    pos = [(center_x + x, bottom_y + y) for x, y in VERTEX_POSITIONS]
    mark = diagonal_vertices(mask)
    for i, j in edges:
        x1, y1 = pos[i]
        x2, y2 = pos[j]
        if (i, j) == CROSSING[1]:
            x, y = center_x + crossing[0], bottom_y + crossing[1]
            length = hypot(x2 - x1, y2 - y1)
            dx, dy = 3.15 * (x2 - x1) / length, 3.15 * (y2 - y1) / length
            line(c, x1, y1, x - dx, y - dy, INK, 0.69)
            line(c, x + dx, y + dy, x2, y2, INK, 0.69)
        else:
            line(c, x1, y1, x2, y2, INK, 0.69)
    for i, (x, y) in enumerate(pos):
        filled = i in mark
        color = TEAL if filled else INK
        c.setStrokeColor(color)
        c.setLineWidth(0.75)
        c.setFillColor(TEAL if filled else white)
        c.circle(x, y, 6.65, stroke=1, fill=1)
        text(c, x, y - 2.9, str(i), font=SANS_BOLD, size=8.5,
             align="center", color=white if filled else INK)


def draw_masks(c, top, edges):
    crossing = crossing_point(edges)
    bottom = top - 150
    centers = (LEFT + 103, RIGHT - 103)
    for center, mask in zip(centers, MASKS):
        text(c, center, top - 13, f"Mask {mask}", font=SANS_BOLD,
             size=10, color=INK, align="center")
        draw_graph(c, center, bottom, edges, mask, crossing)
    arrow_y = top - 87
    for dx in (-20, 20):
        direction = 1 if dx < 0 else -1
        line(c, MID + dx, arrow_y, MID + dx + direction * 5, arrow_y + 3, TEAL, 0.8)
        line(c, MID + dx, arrow_y, MID + dx + direction * 5, arrow_y - 3, TEAL, 0.8)
    line(c, MID - 20, arrow_y, MID + 20, arrow_y, TEAL, 0.8)
    text(c, MID, arrow_y + 11, "Relabel", font=SANS_BOLD, size=8.5,
         align="center", color=TEAL)
    cycles = "".join(f"({i} {j})" for i, j in SWAPS)
    text(c, MID, arrow_y - 16, cycles, font=SANS, size=8.5, align="center")
    return paragraph(
        c, bottom - 16,
        "<b>Figure 1.</b> The two maximizing masks on the same off-diagonal graph. "
        "Filled circles mark diagonal ones. The filled vertices are {0, 1, 2, 3} "
        "at left and {0, 1, 2, 4} at right. The gap keeps edges 3–7 and 4–6 "
        "separate at the crossing.",
        size=10.5, leading=13.5,
    )


def draw_counts(c, top):
    headers = ("Counting unit", "Total", "Invertible", "Singular", "Maximizing")
    rows = (
        ("Graph and diagonal pairs", "3,160,576", "2,007,914", "1,152,662", "2"),
        ("Labeled matrices", "68,719,476,736", "49,970,930,912", "18,748,545,824", "40,320"),
    )
    positions = (LEFT, LEFT + 224, LEFT + 323, LEFT + 422, RIGHT)
    line(c, LEFT, top, RIGHT, top, TEAL, 0.8)
    for index, (x, header) in enumerate(zip(positions, headers)):
        text(c, x, top - 15, header, font=SANS_BOLD, size=9, color=MUTED,
             align="right" if index else "left")
    line(c, LEFT, top - 22, RIGHT, top - 22)
    for row_num, row in enumerate(rows, 1):
        for index, (x, value) in enumerate(zip(positions, row)):
            text(c, x, top - 20 - row_num * 17, value, font=SANS, size=9.6,
                 color=TEAL if index == 4 else INK, align="right" if index else "left")
    line(c, LEFT, top - 62, RIGHT, top - 62)
    return top - 62


def first_page(c, winner, row_squares):
    start_page(c, "Statement and witness", "statement", first=True)
    text(c, LEFT, 694, "The maximum squared inverse norm", font=BOLD, size=28.5)
    text(c, LEFT, 660, "of an 8 × 8 symmetric binary matrix", font=BOLD, size=28.5)
    text(c, LEFT, 628, AUTHOR, size=13)
    text(c, LEFT, 609, "Math is Hard  ·  December 4, 2026", font=SANS, size=9.5,
         color=MUTED)
    y = paragraph(
        c, 581, "<b>Abstract.</b> The largest sum of squared inverse entries of an "
        "invertible symmetric binary matrix of order eight is 2,670. Siddhartha "
        "Mahajan exhibited a matrix with this score in August 2026. An exhaustive "
        "exact computation proves the upper bound and shows that all 40,320 labeled "
        "maximizers form one class under a common permutation of rows and columns.",
    )
    y = heading(c, y - 24, "1. Statement and witness")
    y = paragraph(c, y,
        "For an invertible <i>A</i>, let <i>s</i>(<i>A</i>) be the sum of the squares "
        "of all entries of <i>A</i><super>−1</super>, the squared Frobenius norm of "
        "the inverse. In Table 1, Graham and Sloane marked the symmetric order-eight "
        "score 2,646 as a lower bound they believed exact. Their matrix (8.2) attains "
        f"that bound. This is the maximization problem behind OEIS A005312. "
        f"{link(ORIGINAL + '#page=5', '[1]')} {link(OEIS + '/A005312', '[5]')}")
    y = paragraph(
        c, y - 11,
        "<b>Theorem.</b> For every invertible real symmetric 8 × 8 matrix <i>A</i> "
        "with entries in {0, 1}, <i>s</i>(<i>A</i>) ≤ 2,670. Equality holds precisely "
        "when <i>A</i> is obtained by applying the same permutation to the rows "
        "and columns of <i>W</i> below.",
    )
    matrix_bottom = draw_matrix(c, LEFT + 110, y - 22, winner, "<i>W</i>", 18)
    draw_matrix(c, RIGHT - 123, y - 22, INVERSE, "<i>W</i><super>−1</super>", 23)
    y = paragraph(
        c, matrix_bottom - 17,
        "The displayed <i>W</i> is Mahajan’s matrix with rows and columns put in "
        "the order (1, 7, 8, 5, 2, 6, 4, 3), using his one-based indices. "
        f"Its determinant is −1. Both products of the displayed arrays give "
        f"the identity. {link(MAHAJAN + '/MANUSCRIPT.md', '[2]')}",
    )
    squares = ", ".join(str(count) for count in row_squares[:-1])
    y = paragraph(c, y - 8,
        f"The eight inverse rows have squared sums {squares}, and {row_squares[-1]}. "
        "Their sum is 2,670, which exceeds 2,646 by 24.")
    end_page(c, y)


def coverage_page(c):
    start_page(c, "Coverage and integer scoring", "coverage")
    y = heading(c, 700, "2. Covering every symmetric binary matrix")
    y = paragraph(
        c, y,
        "Label the vertices from 0 to 7. The off-diagonal entries of a symmetric "
        "binary matrix <i>A</i> give a simple graph <i>G</i> on these vertices. Put "
        "an edge between <i>i</i> and <i>j</i> exactly when <i>A</i><sub>ij</sub> = 1 "
        "for <i>i</i> ≠ <i>j</i>. The diagonal gives a set <i>S</i> of vertices "
        "with diagonal one. In the integer mask, each marked vertex <i>i</i> contributes "
        "2<super>i</super>. This pairs each matrix with one labeled graph and one of "
        "256 masks.",
    )
    y = paragraph(
        c, y - 8,
        "If <i>P</i> is a permutation matrix, relabeling sends <i>A</i> to "
        "<i>PAP</i><super>T</super>. It preserves singularity and sends "
        "<i>A</i><super>−1</super> to <i>PA</i><super>−1</super><i>P</i><super>T</super> "
        "when the inverse exists, so the score is unchanged. Any relabeling that "
        "sends a graph to its representative sends its diagonal to one of that "
        "representative’s 256 masks. Testing those masks on one graph of each "
        "type suffices.",
    )
    y = paragraph(
        c, y - 8,
        "<b>Checking the graph file.</b> We use McKay’s eight-vertex graph6 list. "
        "For each decoded graph, order the vertices by increasing degree and try every ordering "
        "within each group of equal degree. Encode the upper triangle in each such "
        "ordering and keep its smallest value as the key. An isomorphism preserves "
        "degrees and transports the tested orderings, so isomorphic graphs have the "
        "same key. Conversely, matching vertex orders at a common key gives an "
        f"isomorphism. {link(MCKAY + '/graphs.html', '[4]')}",
    )
    y = paragraph(
        c, y - 8,
        "Let <i>a</i> count the orders that give a graph’s key. Then <i>a</i> also counts "
        "its automorphisms, the permutations that preserve its edges. Fix one order "
        "that gives the key. Each automorphism sends it to an order with that key, "
        "and the permutation matching it to any other such order is an automorphism. "
        "Each labeled copy occurs <i>a</i> times among all 8! orders, giving "
        "8!/<i>a</i> distinct copies.",
    )
    y = paragraph(
        c, y - 8,
        "The checker found 12,346 distinct keys, including those of 1,229 "
        "disconnected graphs. The disjoint sets of labeled copies have total size "
        "268,435,456 = 2<super>28</super>. The 28 unordered vertex pairs allow "
        "exactly that many labeled simple graphs. This verifies full coverage with "
        "all 256 diagonals, or 2<super>36</super> labeled matrices in all.",
    )
    y = paragraph(
        c, y - 8,
        "To count labeled matrices with a given score or with zero determinant, "
        "multiply each graph’s labeled count by its number of qualifying masks "
        "and add these products. A relabeling gives a bijection between the masks "
        "of each labeled copy and those of its representative.",
    )
    y = heading(c, y - 24, "3. Exact scores from two methods")
    y = paragraph(
        c, y,
        "<b>Determinant derivatives.</b> For a fixed graph, let <i>B</i> be its "
        "adjacency matrix with zero diagonal and set "
        "<i>F</i>(<i>x</i>) = det(<i>B</i> + diag(<i>x</i>)). "
        "The coefficient of the product of the variables indexed by <i>T</i> "
        "is the principal minor of <i>B</i> on the complement of <i>T</i>. "
        "In the determinant expansion, choosing those diagonal variables fixes "
        "the corresponding positions of the permutation. The remaining terms sum "
        "to the complementary minor. The empty minor has determinant one.",
    )
    y = paragraph(
        c, y - 8,
        "At a Boolean input, sum the coefficients of the monomials that equal one. "
        "Initialize each mask entry with its monomial coefficient. For each bit in turn, "
        "add to each mask with that bit set the entry with the bit cleared. "
        "To score a diagonal <i>x</i>, put "
        "<i>A</i> = <i>B</i> + diag(<i>x</i>) and <i>g</i>(<i>t</i>) = "
        "det(<i>A</i> + <i>tI</i>). Then <i>g</i>′(0) is the sum of the partial "
        "derivatives of <i>F</i> at <i>x</i>. Since <i>F</i> is affine in each "
        "variable separately, the partial derivative is the difference of the "
        "values at 1 and 0 in that variable, with the other entries fixed. The "
        "sum of partial derivatives is again affine in each variable. Apply the "
        "same rule to that sum to obtain <i>g</i>″(0). Both steps use only integers.",
    )
    end_page(c, y)


def census_page(c, edges):
    start_page(c, "The maximum and all equality cases", "census")
    y = paragraph(
        c, 710,
        "Put <i>d</i> = <i>g</i>(0) = det(<i>A</i>). If <i>d</i> = 0, record a "
        "singular case. Otherwise, let λ<sub><i>i</i></sub> be the nonzero eigenvalues "
        "of <i>A</i>. Differentiating <i>g</i>(<i>t</i>) = "
        "<i>d</i> ∏<sub><i>i</i></sub>(1 + <i>t</i>/λ<sub><i>i</i></sub>) gives",
    )
    y = display(c, y,
        "<i>g</i>′(0) = <i>d</i> ∑<sub><i>i</i></sub> "
        "λ<sub><i>i</i></sub><super>−1</super> &nbsp;&nbsp; and &nbsp;&nbsp; "
        "<i>g</i>″(0) = <i>d</i> ∑<sub><i>i</i>≠<i>j</i></sub> "
        "(λ<sub><i>i</i></sub>λ<sub><i>j</i></sub>)<super>−1</super>,<br/>"
        "<i>H</i> = <i>g</i>′(0)<super>2</super> − <i>g</i>(0)<i>g</i>″(0)"
        " = <i>d</i><super>2</super> ∑<sub><i>i</i></sub> "
        "λ<sub><i>i</i></sub><super>−2</super>.",
        1)
    y = paragraph(
        c, y,
        "The second derivative sums over ordered pairs. In (1), "
        "<i>d</i><i>g</i>″(0) cancels the terms with distinct indices of "
        "<i>g</i>′(0)<super>2</super>. Orthogonal diagonalization gives "
        "<i>s</i>(<i>A</i>) = <i>H</i>/<i>d</i><super>2</super>.",
    )
    y = paragraph(
        c, y - 8,
        "<b>Independent modular elimination.</b> The second program computes "
        "<i>d</i> and, for invertible inputs, <i>A</i><super>−1</super> by "
        "Gauss–Jordan elimination modulo the prime 65,537. Multiplying the "
        "modular inverse by <i>d</i> gives the adjugate modulo 65,537. "
        "Hadamard’s inequality gives |<i>d</i>| ≤ 8<super>4</super> = 4,096 "
        "and bounds each cofactor by 7<super>7/2</super> &lt; 908. Both bounds "
        "are below half the modulus, so centered residues recover the signed "
        "determinant and each adjugate entry uniquely. In particular, a zero "
        "determinant residue certifies singularity. For every nonsingular input "
        "the program checks <i>A</i> adj(<i>A</i>) = <i>dI</i> over the integers "
        "and computes <i>H</i> as the sum of squared adjugate entries.",
    )
    y = heading(c, y - 23, "4. The maximum and all equality cases")
    y = paragraph(
        c, y,
        "Both programs compare scores by integer cross multiplication. The largest "
        "score is 2,670. Both attaining pairs use graph6 record "
        f"<font name='{MONO}'>{GRAPH}</font> (file line 7,200), with diagonal "
        "masks 15 and 23.",
    )
    y = draw_counts(c, y - 9)
    y = paragraph(
        c, y - 10,
        "The graph has two automorphisms. In addition to the identity, it has "
        "the permutation that swaps 0 with 1, 3 with 4, and 6 with 7. That "
        "permutation exchanges the two diagonals in Figure 1, so all maximizers "
        "are relabelings of <i>W</i>. Only the identity preserves both "
        "the graph and the diagonal of <i>W</i>. Therefore all 8! = 40,320 "
        "relabelings give different matrices.",
    )
    y = draw_masks(c, y - 5, edges)
    end_page(c, y)


def reference(c, top, number, citation, links):
    text(c, LEFT, top - 12, f"[{number}]", size=10.5, color=MUTED)
    targets = "  ·  ".join(link(url, label) for url, label in links)
    return paragraph(c, top, f"{citation} {targets}", x=LEFT + 23,
                     width=WIDTH - 23, size=10.8, leading=14)


def reproduction_page(c):
    start_page(c, "Verification and sources", "reproduce")
    y = heading(c, 700, "5. Reproducing the computation")
    y = paragraph(
        c, y,
        "Use Python 3 and a C++17 compiler. The release README links the computational "
        "supplement and gives instructions for the optional Lean witness check. "
        f"{link(SUPPLEMENT, '[Code and evidence]')}",
    )
    y = paragraph(c, y - 8, "Run this command from the release root.")
    text(c, LEFT + 17, y - 18, "python3 -B evidence/replay.py", font=MONO, size=11)
    y = paragraph(
        c, y - 32,
        "The replay verifies graph coverage and recomputes both score streams, "
        "which agree byte for byte. Its controls include the identity, singular "
        "matrices, a corrupted graph list, and the published matrix (8.2). "
        "In file order and increasing mask order, the stream records "
        f"<font name='{MONO}'>S</font> for a singular case and the comma-separated "
        "integers <i>d</i> and <i>H</i> for an invertible case.",
    )
    for label, digest in (
        ("Input graph6 file", GRAPH_DIGEST),
        ("Decoded matrix stream  ·  25,284,608 bytes", MATRIX_DIGEST),
        ("Uncompressed score stream  ·  14,931,327 bytes", SCORE_DIGEST),
    ):
        text(c, LEFT, y - 17, label, font=SANS, size=9, color=MUTED)
        text(c, LEFT, y - 32, digest, font=MONO, size=9.6)
        y -= 36
    text(c, RIGHT, y + 91, "SHA-256", font=SANS_BOLD, size=8.5, color=TEAL, align="right")
    y = paragraph(
        c, y - 13,
        "Lean formalizes only the existence of an admissible real matrix with "
        "score 2,670, in the theorem "
        f"<font name='{MONO}'>GrahamSloane.exists_score_2670</font>. "
        "The upper bound and uniqueness at order eight follow from the "
        "exhaustive computation and its coverage proof.",
    )
    y = paragraph(
        c, y - 8,
        "Sean A. Irvine published a general exhaustive algorithm in 2019 "
        "that examines labeled symmetric binary matrices and inverts them "
        "over the rationals. In the sources we checked through December 4, 2026, "
        "we found no earlier proof of the order-eight upper bound or "
        f"classification of maximizers. {link(IRVINE, '[3]')}",
    )
    y = paragraph(
        c, y - 8,
        "<b>Credit.</b> AJ Ghergich directed the research. Codex assisted with "
        "the implementation, exact checks, Lean witness proof, and manuscript.",
        size=10.8, leading=14.2,
    )
    y = heading(c, y - 23, "References")
    y = reference(
        c, y, 1,
        "R. L. Graham and N. J. A. Sloane. “Anti-Hadamard Matrices.” "
        "<i>Linear Algebra and its Applications</i> 62 (1984), 113–137.",
        [(DOI, "DOI"), (ORIGINAL + "#page=5", "Table 1"), (ORIGINAL + "#page=9", "Matrix (8.2)")],
    )
    y = reference(
        c, y - 5, 2,
        "S. Mahajan. “A symmetric order-eight anti-Hadamard witness.” August 13, 2026.",
        [(MAHAJAN + "/MANUSCRIPT.md", "Note"),
         (MAHAJAN + "/certificates/n8_witness_2670.txt", "Certificate")],
    )
    y = reference(
        c, y - 5, 3, "S. A. Irvine. <i>A005312</i>. jOEIS source code, 2019.",
        [(IRVINE, "Java implementation")],
    )
    y = reference(
        c, y - 5, 4,
        "B. D. McKay. “Graphs.” <i>Combinatorial Data</i>, simple graphs on eight vertices.",
        [(MCKAY + "/graphs.html", "Graph collection"), (MCKAY + "/formats.txt", "graph6 format")],
    )
    y = reference(
        c, y - 5, 5, "The On-Line Encyclopedia of Integer Sequences.",
        [(OEIS + "/A005312", "A005312 (scores)"), (OEIS + "/A351984", "A351984 (counts)")],
    )
    end_page(c, y)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, default=Path(__file__).with_name(PAPER_NAME),
        help="Path of the generated PDF",
    )
    args = parser.parse_args()
    edges = decode_edges(GRAPH)
    winner = matrix(edges, MASKS[0])
    row_squares = check_figure_data(edges, winner)
    register_fonts()
    # Set the reproducible publication timestamp to noon UTC on December 4, 2026.
    os.environ["SOURCE_DATE_EPOCH"] = "1796385600"
    c = Canvas(str(args.output), pagesize=letter, invariant=1,
               pageCompression=1, initialFontName=SERIF, lang="en")
    c.setTitle(TITLE)
    c.setAuthor(AUTHOR)
    c.setSubject("Exact order-eight maximum and classification of all attaining matrices")
    c.setCreator("Math is Hard")
    c.setKeywords("symmetric binary matrices, anti-Hadamard matrices, A005312, inverse Frobenius norm")
    c.setViewerPreference("DisplayDocTitle", "true")
    first_page(c, winner, row_squares)
    coverage_page(c)
    census_page(c, edges)
    reproduction_page(c)
    c.save()


if __name__ == "__main__":
    main()
