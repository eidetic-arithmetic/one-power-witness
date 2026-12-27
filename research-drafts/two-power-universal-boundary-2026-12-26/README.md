# Two-power universal boundary — research drafts, 26 December 2026 UTC

**Research programme: Jason Gray and Nick Etz (Eidetic Arithmetic).** The current attribution-only edition of the manuscript PDFs has a visible credit line and author metadata on the first page; the TeX bylines were updated, preserving the original acknowledgments. The underlying proofs and checks are unchanged. [Prior exact public edition](https://github.com/eidetic-arithmetic/one-power-witness/tree/65cf9404f73ef6aadd94d794f0a772716605ac05/research-drafts/two-power-universal-boundary-2026-12-26) and [source identity register](SOURCE-BLOBS.tsv) preserve the original source; [credited file hashes](CREDIT-EDITION.tsv) distinguish these attribution edits. PDFs retain their original typeset contents with an additional credit line, not a new LaTeX build.

A dated continuation of the two-power definability and decision program. The root paper gives a one-outer-power hardness construction; this draft collection claims a **sharp quantifier boundary**, including that single-witness problem. All statements below are research drafts, not independently certified theorems.

## 26 December continuation: exact witness budgets

[Budgets](budgets.pdf) · [source](budgets.tex) · [checker](check_budgets.py) states the following sharp boundary in ordered addition over integers or naturals with predicates for powers of two fixed multiplicatively independent integer bases.

| Existential witnesses | Decidable through | Recursively enumerable complete from |
|---|---:|---:|
| One power, prescribed base | 6 | 7 |
| One ordinary integer | 5 | 6 |
| At least two, any fixed prescribed sorts | 4 | 5 |

The hardness reductions still allow all universal variables to be bounded by a witness. Decision includes infinitude and listing all witnesses when the solution set is finite; the precise positive-power row rank version is in the manuscript. Dependent bases are decidable by common-base automatic presentations. The one-integer counting dichotomy gives sharp polylogarithmic local sparsity or long residue intervals with few holes.

- [One-witness](one-witness.pdf), [Six](one-six.pdf), [Seven](one-seven.pdf), [Seven sorted](one-seven-sorted.pdf): decision through six and hardness at seven; the last manuscript fixes the base of every challenge (four of one, three of the other), with pure linear comparisons.
- [Three and four power transport](three-transport.pdf), [Five and six powers at one scale](five-window.pdf): supporting local comparison/transport theorems, with their separation assumptions.
- [One inequality on two power grids](comparison-arity.pdf): for the two-sorted relational vocabulary and independent bases, a single mixed-sign, mixed-sort affine inequality with at least three nonzero argument coefficients interprets finite directed graphs, making first-order theory undecidable. Without such an inequality the manuscript proves monadic second-order decidability; it does not give undecidability of ordinary Presburger arithmetic.
- [Integer dimension on arbitrary arithmetic grids](grid-dimension.pdf): an integer grid dimension and uniform skew-grid counting even for arbitrary smooth-number relations and quantifier prefixes; effective dimension and sharp logarithmic exponent for the stated restricted two-power prefixes.

## Earlier same-day reading order
- [Two challenges](two-challenges.pdf), [Three challenges](three-challenges.pdf), [Four challenges](four-challenges.pdf): effective decision and solution-set structure for the indicated number of universal challenges under the stated two-power formula restrictions. Four is the sharp decidable side in this draft series.
- [Five challenges](five-challenges.pdf): a recursively enumerable-complete family with five universally quantified powers and a bounded witness arrangement after an initial existential index; see the precise formula and quantifier scopes in the paper.
- [Transport](transport.pdf), [Four-window](four-window.pdf), [Four-centers](four-centers.pdf): refinements and sharper finite descriptions.
- The supporting [One challenge](dependencies/one-challenge.pdf), [Sparse images](dependencies/sparse-images.pdf), and [Power threshold](dependencies/power-threshold.pdf) give the directly imported exponential-orbit results. Other number-theoretic inputs are cited in these manuscripts. They have not been independently re-proved for this release.

## Verification and date
Continuation pinned at source revision `0266f41f8148e0b816d5b913bd5e220e95959f37` (26 December 2026 UTC). All 27 newly added original PDFs, TeX and Python checkers are copied byte-for-byte. The earlier originals and root paper/Lean remain unchanged. All nine new original checkers ran successfully in a fresh local replay, including 593,775 six-slot profiles, 3,040 calibration states, 335,360 binary block comparisons, 12,791,610 truncated transport configurations, and the power-budget and grid-dimension checks. Finite checks are not an independent proof of the unrestricted logical or number-theoretic arguments; no fresh Lean or LaTeX build is claimed. [SOURCE-BLOBS.tsv](SOURCE-BLOBS.tsv) and [SHA256SUMS](SHA256SUMS) identify the exact files. External review remains welcome.

**27 December 2026 UTC attribution correction.** The *Budgets* PDF and source now reproduce the corrected author credit and PDF metadata from working-source revision `36b13b69215fc2b6e1190349b745b23a9a27550a` (26 December 2026 18:42 Central): Jason Gray, assisted by OpenAI Astra. No mathematical text or checker was changed. The exact preceding public pair remains at [the original draft revision](https://github.com/eidetic-arithmetic/one-power-witness/tree/5c7c63284d56f3185fffa6d349ad183fe237b6af/research-drafts/two-power-universal-boundary-2026-12-26). The manifest records the updated file identities; the prior verification status is unchanged.
