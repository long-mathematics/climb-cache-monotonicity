# Audit of the exploratory permanent DPs

The separate C++ programs `entropy_dp_probe.cpp` and `entropy_group_dp.cpp` are exploratory floating-point tools. They are not required by any exact certificate in this directory.

## General subset DP

For a subset of assigned columns, the forward table sums assignments of the first k rows, and the backward table sums assignments of the remaining rows. Both tables retain the log partition sum and the weighted mean energy. Joining a forward state, a specified row-column edge, and the matching backward state counts each full permutation with that edge exactly once. Summing these joins gives every tagged rank probability and its conditional expected energy.

The implementation sorts fields before assigning row indices. Its output tags therefore follow sorted fields, rather than preserving input label order. Equal fields are exchangeable.

## Energy normalization

After sorting x_1<=...<=x_C, let v_(r+1)-v_r=(x_r+x_(r+1))/2 and u_i=x_i*i-v_i, using one-based rank values. Replace x_i*r by

w_(i,r)=x_i*r-u_i-v_r.

The rearrangement inequality gives w_(i,r)<=0 and w_(i,i)=0. Every permutation loses the same constant sum_i u_i+sum_r v_r, equal to the maximum original energy. This normalization changes neither probabilities nor any energy covariance.

For a specified tagged edge, conditional entropy is log(Z_edge_normalized)-E[normalized energy | edge]. The common energy shift cancels exactly. The same cancellation validates computing D through the normalized energy.

## Repeated-field DP

With multiplicities m_g, the state records how many ranks have been assigned to each field class. Color allocations receive their exact exponential weights; labeled permutations contribute the common factor product_g m_g!. For a tag in group g,

q_r=Pr(color g at rank r)/m_g.

The conditional labeled entropy equals the conditional color entropy plus log(product_h m_h!)-log(m_g). This constant is independent of r, so it cancels from the covariance and the entropy differences. The implementation includes it in reported H_r values.

## Checks and limitations

The subset DP was checked against direct permutation enumeration through C=7. The grouped DP was checked against the subset DP on several repeated-field profiles. The exact finite verifier supplied here uses neither C++ program and independently confirms the core formulas.

Both exploratory programs now reject invalid dimension or nonfinite field inputs. The subset DP allows 1<=C<=22. The grouped DP rejects more than 20 groups, nonpositive multiplicities, total C>2000, or more than 20 million states, checking the state-product bound before multiplication.

Floating-point cancellation can affect tiny probabilities, small covariances, and differences between exactly tied-field derivatives. No near-zero sign from either exploratory DP should be promoted to a theorem. The exact certificates avoid this issue entirely.
