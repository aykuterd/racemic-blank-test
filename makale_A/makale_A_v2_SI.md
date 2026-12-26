---
title: "Supporting Information: Auditing and Repairing Mirror Symmetry and Detailed Balance in Computationally Explored Reaction Networks"
author: "Cem Aykut Erdoğdu, Independent researcher, aykuterd@gmail.com, ORCID 0009-0007-7033-6422"
date: "December 2026"
---

Labels of the treatments (O, S1, E, M, S2, EM, EM\*) are defined in Section 2.5 of the main text. Native pairs are the 1,504 enantiomer pairs whose two members both occur in the kinetic model of the distributed data (O).

## S1. Validation of the transition-state matching

To check the matching procedure, we compared a conformer of R-glyceraldehyde with a reflected, rotated and atom-permuted copy of it: the RMSD was below 10⁻³ Å, against more than 0.1 Å for the unreflected copy.

To see how often the limit of 20,000 atom maps matters, we drew 3,000 of the 91,265 charge- and element-compatible transition-state comparisons at random (seed 0) and counted the atom maps of the reflected structure onto its partner. None reached the limit (95% upper bound 0.1%). In 964 (32.1%) the bond graphs did not match at all, which is not an enumeration problem; it may reflect different bonding at the saddle point or a partially formed bond perceived on one side of the distance threshold, and we did not separate the two.

## S2. Response of individual pairs to the corrections

On the 1,138 native pairs measurable in O, S1 and M, we counted a correction as effective for a pair when it lowers |ee| by more than 0.01. Both S1 and M are effective for 151 pairs, only S1 for 290, only M for 440 and neither for 257. The sizes of the two reductions are negatively correlated across pairs (Spearman ρ = −0.33). With shared energies instead of copied records the picture is similar: on the 1,136 native pairs measurable in O, S1, E and M, both E and M are effective for 218, only E for 289, only M for 372 and neither for 257 (ρ = −0.27).

For each pair we counted the reactions in the model that involve either enantiomer and split them into those whose mirror image is also in the model and those without one. Pairs left unchanged by S1 depend most on reactions without a mirror partner: the median share of such reactions is 0.73, and 43% of these pairs have no partnered reaction at all. M brings their median |ee| to 0.000. Pairs whose |ee| drops under S1 have a median share of 0.50 and keep a median |ee| of 0.247 in M (0.413 in O), since their asymmetry lies in rates of reactions present on both sides. These counts are a proxy for the reaction neighborhood, not a flux analysis. For the 74 pairs whose |ee| rises under S1, we suspect that symmetrization reroutes flux toward reactions that still lack a partner, but we have not tested this.

![Figure S1. |ee| of each enantiomer pair after 10⁸ s with records copied between mirror reactions (S1) against the data as they are (O), for the 1,237 native pairs measurable in both. Points on the diagonal are unchanged (within 0.01); points below it lost ee.](sekiller/sekil4.png)

## S3. Clustering of ee values

The |ee| values in O are strongly clustered: 319 of the 1,265 native pairs lie within 0.01 of |ee| = 1 and 74 within 0.01 of 1/3. The 41 pairs at exactly 1/3 all end with one enantiomer at 2 mM and the other at 1 mM: one enantiomer does not react on this time scale, while the other gains exactly the 1 mM of a single precursor, and in 40 of the 41 pairs it takes part in at least one reaction without a mirror partner. Such clusters follow from the uniform 1 mM initial condition combined with one-sided reactions, and they make group medians sensitive to which cluster lies in the middle. For this reason the main text reports the fraction of pairs above 10%. The values near 0.33 of glyceraldehyde, threose and erythrulose lie at the level of this cluster; for threose and erythrulose they also match the equilibrium value of the stored energies, and we cannot separate the two origins.

## S4. An example of the enantiomerization defect

For an enolate pair in the model, the stored barriers give $k_\mathrm{f} = 7.85 \times 10^{-4}$ and $k_\mathrm{b} = 0.250$ s⁻¹ for R → S and S → R, which corresponds to a 5.7 kcal/mol difference between the stored enantiomers and fixes an equilibrium ee of 0.994 at 500 K. In a first S2 run without the rule $k_\mathrm{f} = k_\mathrm{b}$, two enantiomer pairs reached |ee| ≈ 0.99 although every mirror reaction was present and had matching rates. Shared energies remove this defect without a special rule. Imposing the rule or not changes the S1 fraction of native pairs with |ee| > 10% by 0.1 percentage point (52.5% against 52.6%, each over the native pairs measurable in that run).

## S5. Runs started from the seed species

We also tried to start O, S1, M and S2 from the species of the repository's default initial composition alone (eight species in this network), with all others at zero. In all four treatments the integration stopped in the last decade (10⁷ to 10⁸ s) with a singular linear system (`Factor is exactly singular`), also on a restart from the stored state. The stored states at 10⁷ s hold more than 5,000 slightly negative concentrations (down to −1.5 × 10⁻¹⁵ M) from solver round-off. Setting negative values to zero when the rate equations and the Jacobian are evaluated lets the runs pass 10⁷ s, but S1, M and S2 still stop with the same error between 4 × 10⁷ and 5.5 × 10⁷ s. The same error occurs with a floor concentration of 10⁻¹² M for the other species and with a looser absolute tolerance (10⁻¹²). With the implicit Radau method in place of BDF, S2 stopped at 10⁷ s with a step-size error. We did not find a setting that completed these runs. At 10⁷ s only one enantiomer pair exceeded the concentration threshold of 10⁻¹² M in the runs with all other species at zero.

The runs with a floor concentration can be compared at 10⁷ s, the last common time. Over the 691 native pairs measurable in all four, |ee| exceeds 10% for 51.7% in O, 43.1% in S1, 15.6% in M and 0% in S2. The order is that of the main runs. We give these numbers for completeness and base no conclusion on them.

## S6. Sensitivity to the limits and to the choice of pairs

| Limit on \|ee\| | O | S1 | E | M | S2 | EM |
|---|---|---|---|---|---|---|
| 1% | 80.1% | 56.2% | 54.6% | 45.3% | 0% | 0% |
| 5% | 72.2% | 51.2% | 50.4% | 36.3% | 0% | 0% |
| 10% (main) | 67.5% | 48.2% | 46.9% | 32.0% | 0% | 0% |
| 20% | 59.3% | 41.7% | 40.6% | 26.0% | 0% | 0% |
| 50% | 35.5% | 21.4% | 19.8% | 15.3% | 0% | 0% |

**Table S1.** Fraction of the 1,126 native pairs measurable in all six treatments whose |ee| exceeds the given limit, at 10⁸ s and 500 K. The median |ee| is 0.330 in O, 0.072 in S1, 0.056 in E and 0.002 in M.

| Threshold on [R] + [S] (M) | Native pairs | O | S1 | E | M | S2 | EM |
|---|---|---|---|---|---|---|---|
| 10⁻¹⁵ | 1,228 | 69.2% | 49.8% | 48.7% | 32.7% | 0% | 0% |
| 10⁻¹² (main) | 1,126 | 67.5% | 48.2% | 46.9% | 32.0% | 0% | 0% |
| 10⁻⁹ | 999 | 64.8% | 47.9% | 46.6% | 29.5% | 0% | 0% |
| 10⁻⁶ | 844 | 61.0% | 46.6% | 45.3% | 26.7% | 0% | 0% |
| 10⁻⁴ | 726 | 56.9% | 44.8% | 43.9% | 21.6% | 0% | 0% |

**Table S2.** Effect of the concentration threshold on the fraction of native pairs with |ee| > 10% at 10⁸ s and 500 K, over the native pairs above the threshold in all six treatments.

| Pairs | Number | O | S1 | E | M | S2 | EM |
|---|---|---|---|---|---|---|---|
| Native, main run | 1,126 | 67.5% | 48.2% | 46.9% | 32.0% | 0% | 0% |
| Native, both enantiomers with at most four carbon atoms | 891 | 68.4% | 47.7% | 46.5% | 34.9% | 0% | 0% |
| One enantiomer absent from O | 2,058 | 48.2% | 48.4% | 48.2% | 1.4% | 0% | 0% |
| All, main run | 3,184 | 55.0% | 48.3% | 47.7% | 12.2% | 0% | 0% |
| All, 400 K | 3,466 | 40.2% | 35.7% | 35.1% | 7.0% | 0% | 0% |
| All, 600 K | 2,906 | 65.9% | 57.7% | 57.8% | 14.7% | 0% | 0% |

**Table S3.** Fraction of pairs with |ee| > 10% at 10⁸ s for different choices of pairs, on the common species list of 15,397 species and over the pairs measurable in all six treatments.

## S7. Counting rule for changes in racemate sums

The fractions in Section 3.5 of the main text count a pair (or achiral species) when its concentration exceeds 10⁻¹² M in at least one of the two models compared. Requiring the threshold in both models leaves out species that nearly vanish in one of them and gives smaller fractions.

| Models compared | Native pairs, at least one | > 2× | > 10× | Pairs, both | > 2× | > 10× |
|---|---|---|---|---|---|---|
| O and S1 | 1,265 | 16.0% | 9.6% | 1,237 | 14.2% | 7.8% |
| O and E | 1,270 | 17.3% | 10.2% | 1,243 | 15.6% | 8.4% |
| O and S2 | 1,267 | 39.1% | 28.0% | 1,138 | 32.2% | 20.4% |
| O and EM | 1,266 | 37.0% | 25.8% | 1,148 | 30.7% | 18.9% |
| S2 and EM | 1,161 | 23.2% | 9.0% | 1,128 | 21.1% | 7.4% |

**Table S4.** Share of enantiomer pairs, both members present in O, whose summed concentration at 10⁸ s differs by more than the given factor.
