# Dark Geometry, Book One: Informational Relativity

This repository holds the second volume of the **Dark Geometry** series by Hugo Hertault: *Informational Relativity. The Conformal Mode and Information*.

Einstein's theory has ten equations. Nine of them, the trace-free ones, govern the shape of spacetime; the tenth, the trace, governs its volume, and its variable is the conformal mode of the metric. The thermodynamic derivations of gravity give the nine and leave the tenth to an integration constant. The book asks what leaves that equation free and what its release produces (a vacuum energy, a pressureless dust, and in the early universe the scalaron). It proves a trace identity for comoving causal diamonds, which gives the dark clock a closed form in one dimensionless function, the trace ratio of the Hubble diamond, $\mathcal{I}=(1-3w_{\rm tot})/10$. It then states, as conjectures, the principle that would read this ratio as a fraction of entanglement entropy and the monotonic growth of the ratio, says what speaks against the first, and tests the second on DESI DR2, Pantheon+ and Planck distance priors. It separates what is computed from what is guessed:

* `*` marks a numerical coincidence, kept because it is suggestive, not because it is derived;
* `†` marks a conjecture.

With a constant potential the dark clock is ΛCDM. The trace identity does not determine the cosmological constant, and the book does not predict the abundance of dark matter. It says so.

## Contents

| Path | What it is |
|---|---|
| `Dark_Geometry_Book1.pdf` | The compiled book (6 × 9 in, colour, 204 pages) |
| `book/main.tex` | LaTeX master file |
| `book/*.tex` | Front matter, eighteen chapters in five parts, the epilogue, two appendices and the bibliography |
| `book/derivations/` | Python scripts that check the algebra (SymPy) and redo the numbers quoted in the text; Appendix B of the book lists them chapter by chapter |
| `cover/` | KDP paperback full cover (LaTeX and PDF), Kindle front cover (JPEG), back-cover text and Zenodo description |

## Building the book

```sh
cd book
pdflatex main && pdflatex main && pdflatex main
```

The bibliography is written by hand (`thebibliography`), so no BibTeX run is needed. A standard TeX Live installation is enough.

## Running the checks

```sh
pip install numpy scipy sympy mpmath
cd book/derivations
python3 b1_ch6_identity.py      # and the other b1_*.py scripts
```

Three lattice scripts take their parameters on the command line; the usage is at the head of each file:

```sh
python3 b1_ch6_modular_interval.py 20 1.0 120          # n  m  [dps]
python3 b1_ch6_modular_ball.py 12 1.0 60 60 1.5        # n  m  dps  NT  s  [l]
python3 b1_ch6_modular_desitter.py 10 2.0 0.5 60 50 1.5   # n  m  R/L  dps  NT  s
```

The lattice tables of Chapter 6 are those of the paper *Modular energy of massive scalar fields in large Minkowski and de Sitter diamonds* ([doi:10.5281/zenodo.25008808](https://doi.org/10.5281/zenodo.25008808)), whose code is at [github.com/hugohertault/massive-modular-energy](https://github.com/hugohertault/massive-modular-energy).

`b1_ch7_iclock.py` tests the monotonicity of the dark-sector share of the trace ratio, and of its variants with a weight for cold matter, on the three posterior chains of the paper *Closing the dark clock* ([doi:10.5281/zenodo.24894299](https://doi.org/10.5281/zenodo.24894299)). It imports the package `closure` of the companion code, [github.com/hugohertault/dark-clock-closure](https://github.com/hugohertault/dark-clock-closure), and reads the chains archived there:

```sh
git clone https://github.com/hugohertault/dark-clock-closure
pip install -e dark-clock-closure
python3 b1_ch7_iclock.py
```

The summary quoted in the book is stored in `b1_ch7_iclock.json`.

## Links

* Author: [github.com/hugohertault](https://github.com/hugohertault)
* Companion code for Chapter 6: [github.com/hugohertault/massive-modular-energy](https://github.com/hugohertault/massive-modular-energy)
* Companion code for Chapter 7: [github.com/hugohertault/dark-clock-closure](https://github.com/hugohertault/dark-clock-closure)
* Paperback edition: ISBN 9798155869887
* This book on Zenodo (all versions): [doi:10.5281/zenodo.25543785](https://doi.org/10.5281/zenodo.25543785)
* Previous volume, *Book Zero*, on Zenodo (all versions): [doi:10.5281/zenodo.25508673](https://doi.org/10.5281/zenodo.25508673)
* The Dark Geometry series on Zenodo: [zenodo.org/communities/dark_geometry](https://zenodo.org/communities/dark_geometry)

## Licence

Text, LaTeX sources, cover and scripts: [MIT License](LICENSE).

© Hugo Hertault, 2026.
