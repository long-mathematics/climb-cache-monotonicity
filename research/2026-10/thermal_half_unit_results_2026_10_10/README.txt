THERMAL HALF-UNIT RESULTS FOR CLIMB
10 October 2026

STATUS
The all-capacity thermal inequality is still open in this investigation.
The main exact result is D_i(a)>1/2 for every real log-weight profile,
every tag, and capacities 1 through 5. All tagged rank marginals are
proved log-concave in every capacity. The note includes an analytic
all-profile C=3 proof and identifies the remaining entropy covariance.

READ FIRST
thermal_half_unit_note.pdf: complete mathematical report.
thermal_half_unit_note.tex: editable source of the report.

EXACT VERIFICATION -- PYTHON STANDARD LIBRARY ONLY
python3 verify_half_unit.py --max-c 5
python3 verify_obstruction.py

The first command generates the auxiliary polynomials, shifts each
variable by one using integer additions, and checks every coefficient.
It certifies all profiles, including ties; it is not a parameter scan.
independent_certificate_results.json records the output of this run.

The second verifies the exact rational C=7 failure of the stronger
dropped-positive polynomial lower bound. This is NOT a counterexample
to the thermal half-unit target. independent_obstruction_results.json
records its output.

thermal_finite_certificate.py and thermal_finite_certificate_results.json
are the independent discovery implementation and matching results.
That implementation requires NumPy; all coefficient operations use
Python arbitrary-precision integers via NumPy object arrays.

STANDALONE PROOFS
deleted_rank_logconcavity.tex
c3_softmax_proof.tex
competitor_collision_obstruction.tex

Each can be compiled separately with pdflatex. The complete report
contains all three arguments.

NUMERICAL DIAGNOSTICS -- OPTIONAL, NOT INEQUALITY CERTIFICATES
Build the subset dynamic program:
g++ -O3 -std=c++17 -shared -fPIC thermal_dp.cpp -o thermal_dp_kernel.so

Run its independent factorial-enumeration checks:
python3 thermal_dp.py

The Python wrapper requires NumPy and, for its diagnostic main block,
SciPy. evaluate(a,tag) returns the full thermal gradient, the Hessian
row for the tag, rank probabilities, and conditional rank entropies.
All internal sums use long-double log-domain recursions; outputs are
converted to doubles. Floating-point evidence is not an exact theorem.

search_profiles.py and optimization_results.json retain exploratory
optimization configurations and outcomes. These are local searches;
reported minima are not certified global minima.

CYCLE AND ENTROPY WORK
climb_core_thermal_entropy_lemmas.txt records the auxiliary variance
proof, entropy decomposition, exact alternating-cycle cancellation,
and a signed cycle-collapse identity. The two cycle programs support
the reported numerical diagnostics:
climb_core_cycle_Q.cpp
climb_core_cycle_Q_mc10.cpp

The first enumerates all replica pairs; the second samples iid Gibbs
replicas. The improved negative-part lower bound also has a numerical
obstruction at C=10. Only the C=7 obstruction for the original bound
is certified with exact rational arithmetic.

last_attack_notes.txt records additional unproved ideas and a failed
local interpolation. None is an assumed lemma in the proved results.

BUILD THE MAIN NOTE
latexmk -pdf -interaction=nonstopmode -halt-on-error thermal_half_unit_note.tex

VALIDATION SCOPE
The root verifier independently reconstructed the finite polynomial
certificate using explicit permutation pairs and a different Taylor
shift algorithm. Both implementations give identical coefficient
counts, minima, and maxima for every tag through C=5.
The independent C=7 checker uses a different histogram summation from
the discovery script and reproduces the full rational value.
Rank log-concavity, its equality condition, and the C=3 analytic proof
were checked independently against their definitions.

Primary external ingredients are cited in the mathematical note.
No claim of literature priority is made for any auxiliary inequality.
