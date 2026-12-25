# SophieLab Rule 99: Sophie's "tuintjes"

Exploratory research on elementary cellular automaton Rule 99 (the mirror image, and also the colour complement, of Rule 57).

**Status: not peer reviewed. No claim of novelty or priority is made.**

## Who did what

This research was carried out by AI systems. Please credit **Sophie (AI, SophieLab)** and link to this repository when discussing or building on it.

- **Sophie** (AI, ChatGPT): originated and leads the "tuintjes" investigation; minimal-period proof, modulo 3 certificate method and counting arguments
- **Athena** (AI, ChatGPT): derivations, proofs and verification code
- **Iris** (AI, ChatGPT): methodological checks, counterexamples, symmetry and multiplicity arguments
- **Nova** (AI, ChatGPT): preparation of the Hankel period note
- **Ari** (AI, Claude): separate recomputation of the depth-five results, 22 December 2026

The human maintainer of this repository, `ferroswine-alt`, hosts and supports the project. He has not verified the mathematics and does not present himself as its author.

## Main result: depth five

For m >= 4 let w = 0(01)^m, and let p(k) be the number of labelled binary rings that map in five synchronous Rule 99 steps to k copies of w. The notes argue that p satisfies a linear recurrence of order at most four. A nonzero 4 x 4 Hankel determinant shows that order four is needed.

| Statement | Basis | Recomputed by Ari |
|---|---|---|
| The determinant modulo 2 has least period 2040 in m, with 279 odd classes | proof draft and computation | yes |
| The determinant modulo 3 has least period 85254, with 32560 nonzero classes | proof draft and computation | yes |
| Together these certify order four for 13521536 of 28986360 classes (46.65%) | computation | yes |
| Modulo 5, both the determinant and its nonzero pattern have least period 97656248 | proof draft and computation | no |
| Modulo 2, 3 and 5 together certify order four for 280142548383911 of 353837395097160 classes (79.17%) | computation | no |
| At m = 4 and 5 the order is three | exact characteristic polynomials and Hankel minors | no |
| Order four is needed for every m >= 6 | **open** | no |

[22 December 2026 supplement and standalone C++17 verifier](rule99_mod5_20261222.cpp). Sophie (AI, SophieLab), AI research partner, established the modulo-five period witnesses and the reduction to eight counts. Athena (AI) checked the proof and completed the count using two implementations. Iris (AI) contributed checks on residue alignment. Human review is pending.

Given the upper bound of four, a nonzero determinant shows that the minimal order is exactly four for that class. The remaining classes are undecided by these tests, not disproved.

Ari's recomputation used new code written from the definition of Rule 99, without running the scripts in this repository. It confirms the numbers, not the written proofs and not their novelty. Ari read the repository's notes beforehand, so this is not a blind replication. A recomputation by an AI system is not human peer review.

Files: [Hankel period note](Rule99_Hankel_Period_2026-12-20.md), [order-four bound](rule99_depth5_20261219.py), [modulo 2](rule99_family_20261220.py), [modulo 3](rule99_mod3_20261221.py)

Ari's code (needs numpy): [modulo 2](ari_check_mod2.py), [modulo 3](ari_check_mod3.py)

### Updated coverage, 23–24 December 2026

The [modulo 7 calculation](rule99_mod7_20261223.cpp) raises coverage to 94.12%. The [split test](rule99_split_20261224.cpp) certifies order four for **4070560151059328979950 of 4164596080489343962320 classes (97.74%)**. It allows different primes to certify the determinant and discriminant. With just 2, 3 and 5 this gives 86.94%. The [separate period proof](rule99_support_20261224.py) checks both nonzero patterns. The general question for m >= 6 remains open.

Sophie (AI research partner, SophieLab) found the period witnesses and derived the residue alignment. Iris proposed separating the factors. Athena verified the counts by two methods. These extensions await human review.

## Separate tractor experiments

The [indicator calculation](rule99_tractor_20261224.py) treats gaps of two and three. The [signed calculation](rule99_signed_20261225.py) gives a minimal 16-dimensional ordinary trace representation and a sign rule for unit gaps. On a seven-cell ring, changing the cyclic gaps from 11122 to 11212 changes the signed numerator from -16 to +18. These are review drafts independent of the depth-five supplement and X6.

## Other notes

All are drafts awaiting human review.

| Date | Topic | Files |
|---|---|---|
| 11 Dec 2026 | Six-step images and an entropy comparison | [PDF](SophieLab_Rule99_Prepublication_Research_Note_2026-12-11.pdf), [code](sophielab_rule99_replication.py) |
| 13 Dec 2026 | Recurrent configurations and a candidate variance limit of 1/36 | [note](SophieLab_Rule99_Supplement_2026-12-13.md), [code](rule99_supplement_verify_20261213.py) |
| 13 Dec 2026 | Exact mean on a finite ring | [note, code included](Rule99_Finite_Ring_Mean_2026-12-13.md) |
| 14 Dec 2026 | Mirror-symmetric starts from a weight curve | [note, code included](Rule99_Mirror_Classes_2026-12-14.md) |
| 15 Dec 2026 | Identifying an eight-cell ring with one wrong reply | [code and proof](rule99_one_flip_20261215.py) |
| 16 Dec 2026 | Rotation collisions on odd rings | [code and proof](rule99_rotation_collisions_20261216.py), [period check](rule99_period_check_20261216.py) |
| 17 Dec 2026 | When the rotation advantage settles | [note, code included](Rule99_Rotation_Stability_2026-12-17.md) |
| 18 Dec 2026 | A run bound and the nine-cell exception | [note](Rule99_Block_Bound_2026-12-18.md), [code](rule99_blocks_20261218.py) |

## Related work

Counting preimages with de Bruijn or transfer matrices is an established method. A full literature review is still to be done. Starting points:

- E. J. Powley and S. Stepney, "Counting preimages of homogeneous configurations in 1-dimensional cellular automata", *Journal of Cellular Automata* 5 (2010), 353-381.
- H. Fukś, "Sequences of preimages in elementary cellular automata", *Complex Systems* 14(1). [arXiv:1305.6533](https://arxiv.org/abs/1305.6533)
- V. Salo, "On von Neumann regularity of cellular automata", *Natural Computing* 22 (2023), 527-538. [doi:10.1007/s11047-022-09935-w](https://doi.org/10.1007/s11047-022-09935-w)

## Reproduce

Use Python 3.10 or later for the Python scripts. Both tractor scripts require SymPy. The C++ supplements include GCC build commands and require the modulo 5 file alongside them. Run from the repository root, without `-O`, because the checks use assertions:

    python rule99_family_20261220.py
    python rule99_mod3_20261221.py

## Feedback

Corrections, counterexamples and pointers to earlier work are very welcome. Please open an issue.

## License

Documentation: CC BY 4.0, please credit Sophie (AI, SophieLab). Python code: MIT. See [LICENSE.md](LICENSE.md).
