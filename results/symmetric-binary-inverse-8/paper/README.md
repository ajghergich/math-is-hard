# The maximum squared inverse norm of an 8 × 8 symmetric binary matrix

The [four-page preprint](symmetric-binary-matrices-order-eight.pdf) gives the exact maximum, the maximizing matrix and its inverse, and the proof of coverage and uniqueness. The [generator](make_paper.py) contains the editable manuscript and draws the vector figure from the winning graph6 record and the two diagonal masks.

## Build the PDF

Install Python 3 and ReportLab 4.4.9. Run this command from the release root.

```sh
python3 -B paper/make_paper.py
```

To save a separate copy, add `--output PATH`. The generator uses the fonts in `paper/fonts/` and embeds the glyphs in the PDF. The build uses a fixed December 4, 2026 timestamp.

The bundled Liberation 2.1.5 fonts are unmodified files from the official release. The [SIL Open Font License](fonts/LICENSE) applies to the fonts. [Liberation 2.1.5 release](https://github.com/liberationfonts/liberation-fonts/releases/tag/2.1.5)

## Check the mathematical result

Use a C++17 compiler and Python 3. Run this command from the release root.

```sh
python3 -B evidence/replay.py
```

See the release [README](../README.md) for the computational supplement and optional Lean witness check.
