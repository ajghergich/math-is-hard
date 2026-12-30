# Bounding the end of the Shastry–Sutherland dimer phase

**Manuscript revision 2 · December 29, 2026 · AJ Ghergich**

Under the [numerical assumptions](https://github.com/ajghergich/math-is-hard/tree/shastry-sutherland-2026-12-29/results/shastry-sutherland#how-the-two-arguments-work), the dimer state minimizes energy per spin through a coupling ratio of **0.657072465**. At **0.677630** a competing state has lower energy. The exact boundary in the infinite spin-½ model remains open.

[Four-page note](shastry-sutherland-bounds-v2.pdf) · [Nine-page preprint](shastry-sutherland-preprint-v2.pdf) · [LaTeX source for the preprint](shastry-sutherland-source-v2.zip) · [Code, data and checks](https://github.com/ajghergich/math-is-hard/releases/tag/shastry-sutherland-2026-12-29)

## When does another state win?

In this [1981 model](https://doi.org/10.1016/0378-4363%2881%2990838-X), the energy of the paired state stays fixed as the interactions between pairs grow stronger. A rival state can still overtake it. The model is now 45 years old. In 1999, [measurements](https://doi.org/10.1103/PhysRevLett.82.3168) and [theory](https://doi.org/10.1103/PhysRevLett.82.3701) connected it to the copper spins in SrCu₂(BO₃)₂. [Neutron scattering under pressure](https://doi.org/10.1038/nphys4190) found evidence for four-spin singlets. The bounds constrain the coupling ratio in the ideal model. They do not give a transition pressure for the crystal.

[Corboz and Mila](https://doi.org/10.1103/PhysRevB.87.115144) estimated the transition at 0.675(2) in 2013. They also reported a variational upper bound of 0.6768 using an approximate tensor contraction. That number is lower than our upper endpoint. Our contribution is a pair of bounds with explicit numerical assumptions and calculations that readers can check.

The [December 29 comparison](https://github.com/ajghergich/math-is-hard/tree/shastry-sutherland-2026-12-29/results/shastry-sutherland/comparison) uses the strongest then-open Left to Solve proposals from other authors, [magnusbjorklof](https://github.com/lefttosolve2/open-math-agents/pull/324850) and [green87945](https://github.com/lefttosolve2/open-math-agents/pull/383949). The width falls from 0.02690065 to 0.020557535. That closes **23.6% of the remaining gap**. The **72.6%** reduction from the original LTS range of 0.63 to 0.7050 counts everyone's work. These percentages compare widths only.

## What changed in revision 2?

The two openings now explain the crystal experiments, the competition on a triangle and what each endpoint excludes. The note distinguishes the trial state's energy at zero edge coupling from the singlet energy and explains which run supplies the estimate. The numerical argument, inputs and result are unchanged.

The [original note](https://github.com/ajghergich/math-is-hard/blob/shastry-sutherland-2026-12-29/results/shastry-sutherland/shastry-sutherland-bounds.pdf) and [numerical package](https://github.com/ajghergich/math-is-hard/tree/shastry-sutherland-2026-12-29/results/shastry-sutherland) remain at commit `f624615dcb2682c79f9660ce9f1890ed86044771`. The package's [file index](https://github.com/ajghergich/math-is-hard/blob/shastry-sutherland-2026-12-29/results/shastry-sutherland/SHA256SUMS) has SHA-256 `21cda49fb1a599452291dd440116334c6e57734e4cd0717a7dd16d0d18307405`. The [two compact submissions](https://github.com/ajghergich/math-is-hard/tree/shastry-sutherland-2026-12-29/results/shastry-sutherland/lts) passed the hosted physics checks for the wider interval 0.65506 to 0.6785. They awaited review on December 29.

## Read or reproduce the result

1. Start with the four-page note. For the assumptions and warnings, see page 8 of the preprint. Whether the original matrix warnings affected retained values remains unknown.
2. To check the files in this directory, run `shasum -a 256 -c SHA256SUMS`. To build the preprint, extract the ZIP into an empty folder. Run `pdflatex -no-shell-escape main.tex` twice there with TeX Live, including Charter.
3. To check the scientific result, follow the [calculation instructions](https://github.com/ajghergich/math-is-hard/tree/shastry-sutherland-2026-12-29/results/shastry-sutherland#check-the-evidence). The quick check uses saved records. The large lower replay also needs the separate witness from the original release.

AJ Ghergich directed the work. OpenAI GPT-6.3 Astra in Codex helped develop the mathematics and code, run and check the calculations, and write and edit the papers. Independent human verification and peer review remain open.
