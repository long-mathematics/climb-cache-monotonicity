# Primitive CLIMB kernels: structural progress

This package establishes two mathematical results for all capacities:

1. Every maximal-support kernel (m = 2C + 1) has nonnegative additive-gap coefficients. The note gives an explicit positive decomposition, also for arbitrary positive integer row and request exponents.
2. For every allowed support size, all coefficients of non-baseline gap degree one and two are positive (with the elementary capacity-one cases stated separately).

The full primitive-kernel conjecture is NOT proved here. At capacity five,
full exact certificates were completed only for m = 6 and 7. The maximal
support m = 11 follows from the mathematical theorem; m = 8, 9 and 10 remain.

## Files

- `primitive_kernel_structural_progress.tex`: definitions, proofs, the matching/orbit identity, a failed per-shape strengthening, and exact computational status.
- `primitive_orbits.py`: exact matching/orbit generator.
- `verify_structural.py`: comparison with the original generator, exact checks of the maximal-support identity, and checks of the first/second gap-layer formulas.
- `verify_climb_support_lift.py`: the preceding verifier, included as an independent reference implementation.
- `check_capacity5.py`: complete exact gap expansions for the specified capacity-five support sizes.
- `structural_checks.json` and `.log`: completed structural implementation checks.
- `capacity5_results.json` and `capacity5.log`: 11 completed certificates, 4,841,628 nonzero coefficients checked, zero negative coefficients; canonical polynomial SHA-256 digests are recorded.

## Reproduce

Use Python 3 and only its standard library. From this folder:

```sh
python verify_structural.py
python check_capacity5.py 6 7
```

The second command overwrites `capacity5_results.json` in the current directory.
All sign checks use arbitrary-precision integers. Timing entries are descriptive
and are not part of the certificates. Finite tests check the implementations;
the all-capacity statements rely on the mathematical proofs in the note.
