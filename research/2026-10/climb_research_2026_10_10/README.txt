CLIMB MONOTONICITY RESEARCH PACKAGE
10 October 2026

STATUS
The universal all-capacity radial/log-radial conjecture is NOT proved here.
The note proves a strongly-Rayleigh/Gale-association reduction and several
local special cases. Exact certificates prove strict ordinary radial
monotonicity for finite-cache CLIMB capacities C <= 5, for every N > C.
The earlier working fork records local certificates through C=7; these
direct C<=5 certificates are an independent alternative, not a capacity record.

READ
climb_monotonicity_note.pdf    Typeset research note with proofs and references
climb_monotonicity_note.tex    Complete editable LaTeX source

VERIFY THE THEOREM (Python standard library only)
  python verify_independent.py
  python verify_saved_certificates.py

The first program reconstructs the whole radial derivative by multiplying
injective monomial sums using partial matchings. It audits C=2,3,4,5.
The second uses power sums and set-partition Mobius inversion. It audits
C=3,4,5 and the exact obstruction to an ordinary Muirhead-cone proof at C=5,N=36.
These are independent algebraic reconstructions, not tests at sampled x or N.

Both programs check every coefficient with integers and fractions, every
partition dominance relation, the C5 averaged square, and the symbolic
dependence on catalogue size. They are executable proof certificates,
not formal Lean/Coq proofs or independent peer review.

OTHER FILES
orbit_algebra.py                         Independent injective-orbit algebra
general_radial.py                        Power-sum certificate construction
c3_radial_certificate.json              Full exact C3 certificate
c4_radial_certificate.json              Full exact C4 certificate
c5_complete_radial_certificate.json     Full exact C5 certificate, including square
c5_muirhead_cone_obstruction.json        Exact dual upper-ideal obstruction
verify_c2_radial.py                      Additional exact-value C2 diagnostics
thermal_diagnostics.py                  Numerical evidence only (NumPy/SciPy)

NUMERICAL EXPLORATION (optional)
  python thermal_diagnostics.py
This prints the one-variable tied-rest minima and a small deterministic
sample of full thermal gradients. It does not prove the universal inequality.

BUILD THE NOTE
  pdflatex -interaction=nonstopmode -halt-on-error climb_monotonicity_note.tex
Run twice to resolve references. Requires a standard LaTeX installation
with amsmath, amsthm, mathtools, lmodern, microtype, geometry, booktabs,
xcolor, hyperref, and fancyhdr.

MODEL
The finite cache has C ordered distinct items; hits promote one position,
misses replace the bottom item. Stationary slot exponents are C,C-1,...,1.
These are not the prefix exponents of a full TRANS list when C < N-1.

SOURCE AND VALIDATION BOUNDARY
The note cites the prior working fork, original caching paper, relevant
arXiv work, the user's repository, and inspected OpenAI manuscript sections.
All code and certificates in this archive were produced for this research
attempt; no external repository was modified.
