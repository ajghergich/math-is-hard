# Threefold and fivefold tilings with G7

Can copies of the seven-square G7 tile cover the whole plane exactly three times? Can they cover it exactly five times? Kota Chida, Hiro Ito and their coauthors asked both questions in Section 5 of their 2023 paper. Each point off all tile boundaries must have the stated number of covers. [Original question, p. 976](https://erikdemaine.org/papers/MultiTiling_TJM/paper.pdf#page=20) · [Tile and definition, Figure 3 and Definition 2.1](https://erikdemaine.org/papers/MultiTiling_TJM/paper.pdf#page=4)

We give a repeating arrangement for each count. For three layers, repeat the row every 14 squares and shift it three squares right in each row above. For five layers, repeat the row every seven squares and shift it one square left in each row above. The drawings specify the position and orientation of every tile. [Illustrated proof and coverage table](g7-tilings.pdf)

The companion drawing shows one repeat of each pattern. Line up the dots on the individual tiles to see how they cover the same square. [How to place the tiles](g7-repeat-cells.pdf)

The Lean 4.27.0 files check the coverage of every point off the tile boundaries for both arrangements. The note identifies the pieces with the G7 in the original figure. To reproduce the check, extract the archive and follow the enclosed README. [Download the Lean files](g7-lean.zip)

AJ Ghergich used AI tools to find and check the constructions. The authors already gave a twofold tiling. Combining it with the threefold arrangement gives every integer multiplicity from two onward. Independent review and references to any earlier solution are welcome.
