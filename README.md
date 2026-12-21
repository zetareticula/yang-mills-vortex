# yang-mills-vortex

LaTeX source, numerics code and compiled release of the manuscript

**Spectral Isolation, Area-Law Decay, and the Continuum Limit of a Class of Compact Non-Abelian Lattice Field Theories in Four Dimensions**
Karl Whitford-Pollard, Independent Researcher, San Francisco, CA

Working version v35, release r10 (2026-12-21), 644 pages.

## Status

The manuscript keeps proved results, conditional results and open problems separate, and labels each statement accordingly. **It does not claim a proof of the Yang–Mills mass gap or of confinement.** The conditional theorems reduce both to named open hypotheses, listed in the paper (see the roadmap, the ledger section, and Section 16, "Shadows, stochastic quantization, and topology").

## Layout

| Path | Contents |
|---|---|
| `manuscript/` | Full LaTeX source: `main.tex` and the `n_*.tex`, `w_s*.tex` section files, figures |
| `manuscript/numerics/` | Numerical scripts, data and logs used in the numerics tables |
| `manuscript/anc/` | Ancillary computations (Python) |
| `manuscript/cert/` | Certification script for the heat-kernel constants |
| `release/yang-mills-v35-r10.pdf` | Compiled manuscript |
| `release/yang-mills-v35-r10-flat.tex` | Single-file LaTeX version (all `\input` files expanded) |
| `release/SHA256SUMS.txt` | Checksums of the release files |

## Building

From `manuscript/`, run `pdflatex main.tex` three times. A standard TeX Live installation is sufficient; the bibliography is inline. The flattened file in `release/` builds the same way next to a copy of `manuscript/figs/` and the two `fig_*.pdf` files.

## Running the numerics

The scripts are plain Python 3 with NumPy and SciPy. Each script in `numerics/` and `anc/` is self-contained; logs of the runs reported in the paper are kept beside them.
