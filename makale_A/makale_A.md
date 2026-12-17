---
title: "A racemic blank test for chiral kinetics on a machine-learned formose reaction network"
author: "Cem Aykut Erdoğdu, Independent researcher, aykuterd@gmail.com"
date: "Draft, 17 December 2026"
---

## Abstract

Automatically explored reaction networks now resolve stereochemistry, and they are beginning to be proposed as the starting point for studies of biological homochirality. Such a study needs a blank test first. In an achiral environment nothing can tell two enantiomers apart, so a kinetic model started from a racemic mixture has to stay racemic. We ran this test on ReactionAtlas, a formose network of 12,542 compounds and 47,987 reactions explored with a machine-learned force field and refined with PBE0 single points. Of its 6,324 chiral compounds, 52% have no mirror image in the network, and 31.6% of the reactions whose mirror image could be built from existing compounds were never found. Where both mirror-related reactions exist, their lowest barriers differ by a median of 2.15 kcal/mol (MD-ET) and 2.63 kcal/mol (PBE0). Matching transition-state geometries shows that most of this difference comes from incomplete exploration, since only 27% of transition states have their mirror image on the other side. A smaller part, about 0.2 kcal/mol, comes from the force field, which is only approximately invariant under reflection and rotation. In a microkinetic simulation at 500 K that follows the ReactionAtlas model construction, a racemic start gives |ee| > 10% for 71% of enantiomer pairs after 10⁸ s. Symmetrising the energies of existing mirror pairs lowers this to 53%, adding only the missing mirror reactions lowers it to 13%, and doing both brings |ee| down to floating-point zero. The two corrections act largely on different enantiomer pairs, so each leaves part of the artefact in place. We suggest that stereo-resolved networks be mirror-closed and energy-symmetrised before they are used for chiral kinetics, and we provide scripts that do both.

## 1. Introduction

Automated exploration of chemical reaction networks has grown from tens of reactions to tens of thousands.[^unsleber] Much of this growth comes from machine-learned force fields, which propose and screen transition states at a cost that density functional theory cannot match; a smaller set of DFT single points then refines the energies.[^gugler] The networks obtained in this way feed microkinetic models, which convert barriers into rate constants and integrate the mass-action equations to find out which species accumulate.

ReactionAtlas is a recent and large example.[^gugler] Starting from eight small seed molecules, its authors explored a formose network of about 12,000 compounds and 47,000 reactions, with charge and stereochemistry resolved, and they present it as a map of the chiral chemistry from which any account of biological homochirality has to start. The proposal is an appealing one. Homochirality remains an open problem of prebiotic chemistry,[^blackmond] and most theoretical work on it relies either on small hand-built schemes, starting with Frank's model of autocatalysis and mutual inhibition,[^frank] or on random networks in which mirror-related reactions are given equal rate constants by construction.[^laurent] A network derived from first principles would make it possible to ask whether chiral symmetry breaking can arise from realistic chemistry, with no rate constant chosen by hand.

Before a network can carry such a study, one may ask whether it passes a much simpler check. In an achiral environment two enantiomers have the same energy, and every reaction has a mirror image with the same barrier. A kinetic model built on a mirror-symmetric network and started from a racemic mixture therefore remains racemic at all times. A symmetry-breaking instability could in principle amplify fluctuations, but a deterministic integration started _exactly_ at the racemic point has none to amplify. Any enantiomeric excess (ee) that shows up in such a run must come from the input data or from the numerics. We call this check the racemic blank test.

Networks found by exploration have no reason to be mirror-symmetric. Exploration samples reactions, and the mirror image of a reaction that was found may simply not have been sampled. Conformer and transition-state searches are stochastic, so the two members of a mirror pair can end up in different local minima and saddle points. On top of this, a force field that is not exactly equivariant can assign slightly different energies to a structure and to its reflection.[^langer] Each of these effects breaks the symmetry on which the blank test relies.

In this work we run the blank test on ReactionAtlas and trace where it fails. As a first step we count the missing mirror compounds and reactions and compare the barriers of mirror-related reactions. We then separate exploration gaps from force-field error, by matching transition-state geometries and by evaluating the force field on reflected and rotated structures. Finally, we integrate the network kinetics under four data treatments arranged as a 2 × 2 design (energies of existing mirror pairs symmetrised or not, missing mirror reactions added or not), which tells us how much of the spurious ee each source produces and also checks that the solver itself conserves chirality.

## 2. Data and methods

### 2.1 Dataset

We used the public ReactionAtlas PostgreSQL dump (file `reaction-atlas-public-20260714.sql.gz`, Zenodo record 21358136, CC BY 4.0)[^zenodo] together with the ReactionAtlas code repository at commit d8e0ea2.[^repo] Four tables (compounds, reactions, reaction reactants and reaction products) were streamed from the compressed dump into tab-separated files, without restoring the database. The network contains 12,542 compounds and 47,987 reactions made of C, H and O with at most 10 heavy atoms. Compound energies are PBE0/def2-TZVPP single points on the lowest conformer found with the ML force field, and transition-state energies are PBE0/def2-TZVPP single points on the ML transition-state geometries (repository file `packages/cpu-worker/dft_runner.py`). The force field is MD-ET, a transformer potential with no built-in rotational equivariance, which learns the symmetry from rotated and reflected training structures.[^mdet]

### 2.2 Mirror operation and classification

For every compound we parsed the stored SMILES with RDKit,[^rdkit] inverted all tetrahedral centres to obtain the mirror image, and compared canonical SMILES; a compound is chiral when the two differ. For every reaction we mirrored all reactants and products and assigned the reaction to one of three classes: self-mirror (all participants achiral), constructible (all mirrored participants exist in the network) or not constructible (at least one mirrored participant is missing). For the constructible reactions we then searched the network for a reaction with the mirrored reactant and product sets, in either direction.

Many reactant and product sets are connected by several transition states. The ReactionAtlas kinetic model keeps only the lowest barrier of each set, so we compared mirror pairs through their lowest separated barriers, $\Delta E^\ddagger = E(\mathrm{TS}) - \sum E(\mathrm{reactants})$, both for the ML and for the PBE0 energies. Records with negative barriers were dropped.

### 2.3 Transition-state geometry matching

A barrier difference between two mirror-related reactions can come from different saddle points or from different energies of the same saddle point. To tell the two apart, we reflected every transition state on one side of a mirror pair ($x \to -x$) and computed its atom-mapped RMSD to every transition state on the other side with RDKit `GetBestRMS`, using bonds perceived from interatomic distances and allowing only proper rotations. Only transition states with the same total charge were compared. As a sanity check, a conformer of R-glyceraldehyde and a reflected, rotated and atom-permuted copy of it gave an RMSD below 10⁻³ Å, while the unreflected copy gave more than 0.1 Å. We report the energy difference between each transition state and its closest mirrored partner as a function of this RMSD.

### 2.4 Symmetry error of the force field

We installed MD-ET v0.1.0 with the `md-et-v2` weights and the settings used in ReactionAtlas (`variant="12l"`, `filter_forces=False`). For 500 randomly chosen transition states we evaluated the energy of the stored geometry, of its reflection and of a randomly rotated copy. The recomputed energies of the stored geometries reproduce the database values to a median of 0.013 kcal/mol.

### 2.5 Kinetic model

We rebuilt the ReactionAtlas microkinetic model from the extracted tables, following the selection rules of the repository function `build_model_from_db`. Each reaction uses the PBE0 separated barriers when they are available and the ML barriers otherwise. Reactions involving encounter complexes are excluded, and so are records with a barrier below −0.05 eV or with both barriers above 10 eV. Reactant and product sets are merged irrespective of direction, and the record with the lowest $\min(\Delta E^\ddagger_\mathrm{f}, \Delta E^\ddagger_\mathrm{b})$ is kept. Rate constants are obtained from the Eyring equation at 500 K,[^eyring]

$$k = \min\!\left(\frac{k_\mathrm{B} T}{h}\, e^{-\Delta E^\ddagger / k_\mathrm{B} T},\; 10^{10}\right),$$

and the four manual equilibria of the repository are kept as given. The resulting model has 12,195 species and 20,391 reactions, plus these four. All species start at 1 mM, so every enantiomer pair starts exactly racemic. We integrated the mass-action equations up to $t = 10^8$ s with the ReactionAtlas Numba kernels for the right-hand side and the Jacobian and with the SciPy BDF integrator (rtol 10⁻⁶, atol 10⁻¹⁴). The only change we made was to pass the Jacobian as a sparse matrix, since with the dense 12,195 × 12,195 form the integration did not finish in practice.

For each enantiomer pair (R, S) present in a model we computed

$$\mathrm{ee} = \frac{[R] - [S]}{[R] + [S]}, \qquad \overline{|\mathrm{ee}|}_c = \frac{\sum_\mathrm{pairs} \lvert [R]-[S] \rvert}{\sum_\mathrm{pairs} ([R]+[S])},$$

where only pairs with $[R]+[S] > 10^{-12}$ M at the time considered are counted.

### 2.6 Four data treatments

O uses the data as they are. S1 symmetrises the energies: when a reaction and its mirror image are both in the model, both receive the lower-barrier record of the two (mirrored as needed), while reactions without a mirror partner are left unchanged. M closes the mirror set: the mirror image of every reaction is added when it is missing, together with any missing enantiomer, and existing pairs keep their original energies. S2 does both. In this 2 × 2 design S2 plays the role of a positive control, because it is mirror-symmetric by construction and its ee must vanish.

Our first S2 run still left two enantiomer pairs with |ee| close to 0.99. In both cases the reactions of the pair included an enantiomerisation, R ⇌ S. Such a reaction is its own mirror image, and the symmetrisation step had therefore treated it as achiral, yet its forward and backward rate constants were unequal (for an enolate pair, for instance, $k_\mathrm{f} = 7.85 \times 10^{-4}$ and $k_\mathrm{b} = 0.250$ s⁻¹), which fixes an equilibrium ee of $(1-K)/(1+K) \approx 0.994$. Since two enantiomers have equal energies, $K$ must equal 1. In S1 and S2 we therefore set $k_\mathrm{f} = k_\mathrm{b} = \sqrt{k_\mathrm{f} k_\mathrm{b}}$ for all 46 enantiomerisation reactions. M leaves them as they are, because the asymmetry they carry is an energy asymmetry.

## 3. Results

### 3.1 Missing mirror images

Of the 12,542 compounds, 6,324 are chiral, and 3,286 of these (52.0%) have no mirror image in the network. The gap widens with molecular size: the mirror image is missing for 17% of the chiral C2 compounds, 27% of C3, 42% of C4 and 72% of C5 (Fig. 1a). The ReactionAtlas authors describe the network as covering small carbohydrate chemistry up to C4H8O4,[^gugler] so the C5 compounds lie at the edge of the explored region, and their incompleteness is expected. One missing compound blocks every reaction that would need it. Of the 47,987 reactions, 21,347 (44.5%) are self-mirror, 18,986 (39.6%) are constructible, 6,781 (14.1%) cannot be mirrored because a participant is missing, and 873 (1.8%) lack reactant or product records. Among the constructible reactions, the mirror image was found in the same direction for 10,903, only in the reverse direction for 517, and in both directions for 1,558. For the remaining 6,008 (31.6%) it was never found, even though every compound it requires is in the network.

The compound energies tell a similar story. For the 1,519 enantiomer pairs with both energies available, the PBE0 energy difference has a median of 0.38 kcal/mol, a 90th percentile of 3.39 kcal/mol and a maximum of 18.2 kcal/mol, and only 98 pairs agree to within 0.01 kcal/mol. Since the two members of a pair should have equal energies, these differences mean that the lowest conformers found for the two enantiomers are usually not mirror images of each other.

![Figure 1. (a) Fraction of chiral compounds whose mirror image is absent from the network, by number of carbon atoms (C2: n = 12; C3: 411; C4: 3,616; C5: 2,285). (b) Distribution of the absolute difference between the lowest barriers of mirror-related reactions, for MD-ET and PBE0 energies. The dashed line marks 2.29 kcal/mol, a tenfold rate difference at 500 K.](sekiller/sekil1.png)

### 3.2 Barrier asymmetry between mirror-related reactions

For reactions whose mirror image is present, the lowest barriers of the two sides differ by a median of 2.15 kcal/mol with ML energies (2,102 pairs, 90th percentile 10.4 kcal/mol) and by 2.63 kcal/mol with PBE0 energies (2,112 pairs, 90th percentile 15.9 kcal/mol), as shown in Fig. 1b. At 500 K a difference of 2.29 kcal/mol changes a rate constant by a factor of ten, and 48% of the ML pairs and 53% of the PBE0 pairs exceed it. DFT refinement does not reduce the asymmetry, which suggests that its origin lies in the geometries and not in the energy method.

### 3.3 Exploration gaps and force-field error

Geometry matching supports this reading. Of the 12,871 transition states on either side of 2,099 mirror pairs, 27.1% have a mirrored partner within 0.1 Å RMSD on the other side, and 2.9% within 0.01 Å. For 8.5%, no transition state on the other side even has the same bond graph. The lowest-energy transition state of a side has its mirror image on the other side in only 23% of the cases. Most barrier differences therefore compare different saddle points, one side having found a lower transition state that the other side missed.

Where matched geometries are nearly identical, the remaining energy difference isolates the error of the energy method (Fig. 2). Between 0.001 and 0.01 Å RMSD, the median PBE0 difference is 0.037 kcal/mol, consistent with the small residual difference in geometry, whereas the median ML difference is 0.19 kcal/mol, five times larger. Above 0.1 Å both methods give differences of several kcal/mol, which are then dominated by the geometries.

The direct test on MD-ET gives a consistent picture. Reflecting a transition state changes its predicted energy by a median of 0.23 kcal/mol (90th percentile 0.67, maximum 2.1 kcal/mol), and a proper rotation changes it by a median of 0.30 kcal/mol (90th percentile 0.89, maximum 1.8 kcal/mol). The largest force component changes by a median of 0.049 eV/Å under reflection. The force field thus carries an orientation error of a few tenths of a kcal/mol, of similar size for reflections and rotations. Langer et al. found the corresponding error of an approximately invariant potential to be negligible for bulk water and noticeable in extrapolative gas-phase tests;[^langer] isolated transition states of small molecules are closer to the second situation. Still, this error accounts for only about a tenth of the median barrier asymmetry. The rest comes from transition states and conformers that were found on one side of a mirror pair and not on the other.

![Figure 2. Absolute energy difference between a transition state and its closest mirrored partner, binned by RMSD after reflection. Points are medians, bars the interquartile range. At nearly identical geometries the PBE0 differences approach zero, while the MD-ET differences level off near 0.2 kcal/mol.](sekiller/sekil2.png)

### 3.4 The racemic blank test

We now turn to the kinetics. Fig. 3 shows how ee develops from the racemic start. With the data as they are (O), the fraction of enantiomer pairs with |ee| > 10% rises from 22% at 1 μs to 71% at 10⁸ s, and the median |ee| reaches 0.35. Weighted by concentration, |ee| is 0.42, so the enriched pairs are not confined to trace species. Because the start is exactly racemic and the model is deterministic, all of this ee is an artefact of the input data.

S2, the mirror-closed and energy-symmetrised network (15,397 species and 29,576 reactions, 9,181 of them added mirror reactions), stays racemic to floating-point precision over the whole run. No pair exceeds |ee| = 1%, and the concentration-weighted |ee| remains below 5 × 10⁻¹⁶. The solver and the model construction therefore conserve chirality, and the ee observed in O comes from the data.

Symmetrising the energies of existing mirror pairs (S1) lowers the fraction of pairs above 10% to 52.5%, the median |ee| to 0.14 and the weighted |ee| to 0.28. Adding the missing mirror reactions while keeping the original energies (M) has a larger effect. The model then has the same 15,397 species and 29,576 reactions as S2, and at 10⁸ s only 12.9% of its 3,237 pairs exceed |ee| = 10%, with a median |ee| of zero and a weighted |ee| of 0.085. Part of this improvement comes from pairs that exist only in M, since closure adds enantiomers that were missing in O. On the 1,138 pairs measurable in O, S1 and M alike, the fraction above 10% is 67.8% in O, 48.7% in S1 and 32.2% in M, and the median |ee| is 0.332, 0.082 and 0.003. Unlike S2, M does not stay flat: its fraction of pairs above 10% grows steadily from 2.2% at 1 μs to 12.9% at 10⁸ s. Each correction thus removes a part of the artefact, and only their combination removes all of it.

![Figure 3. Development of the enantiomeric excess from an exactly racemic start at 500 K under four data treatments. (a) Fraction of enantiomer pairs with |ee| > 10%. (b) Concentration-weighted |ee|; the grey band marks values indistinguishable from floating-point zero. O: data as they are; M: missing mirror reactions added; S1: energies of existing mirror pairs symmetrised; S2: both.](sekiller/sekil3.png)

### 3.5 Which pairs respond to energy symmetrisation

The number of pairs above the concentration threshold differs slightly between treatments (1,265 in O and 1,237 in S1), because some pairs are consumed. One may wonder whether the drop from O to S1 simply reflects pairs leaving the count. Restricted to the 1,237 pairs measurable in both runs, O gives a median |ee| of 0.336, 70.2% of pairs above 10% and a weighted |ee| of 0.419, close to the values obtained for all pairs, so this is not the case.

Pair by pair, the response to symmetrisation is uneven (Fig. 4). Counting only changes in |ee| larger than 0.01, symmetrisation lowers |ee| for 447 pairs (36%), most of them down to zero (median 0.000), raises it for 74 pairs (6%) and leaves 716 pairs (58%) unchanged. To understand why, we counted for each pair the reactions in the model that involve either enantiomer, and split them into those whose mirror image is also in the model and those without one. The unchanged pairs depend most on reactions without a mirror partner: the median share of such reactions is 0.73, and 43% of these pairs have no partnered reaction at all, which leaves S1 nothing to symmetrise in their neighbourhood. For the pairs whose |ee| drops the median share is 0.50, and 7.4% of them involve no unpartnered reaction. Every pair whose |ee| rises involves at least one unpartnered reaction (median share 0.56). Our interpretation is that symmetrisation reroutes flux, and where a pair still depends on one-sided reactions the new route can bring more of the asymmetry to it.

The mirror-closed run M supports this reading and separates the groups more sharply. Pairs left unchanged by S1 have a median |ee| of 0.000 in M, so closure removes the ee that energy symmetrisation could not reach. Pairs whose |ee| dropped under S1 keep a median of 0.247 in M (0.413 in O), because their asymmetry lies in the barriers of reactions present on both sides, which M does not touch. Pairs whose |ee| rose under S1 fall to a median of 0.035 in M. The two sources of spurious ee therefore act largely on different pairs.

![Figure 4. |ee| of each enantiomer pair after 10⁸ s with energies symmetrised (S1) against the data as they are (O), for the 1,237 pairs measurable in both. Points on the diagonal are unchanged (within 0.01); points below it lost ee.](sekiller/sekil4.png)

## 4. Discussion

ReactionAtlas as distributed fails the blank test, and by a wide margin, since most enantiomer pairs develop double-digit ee from a racemic start. Two features of the data are responsible. Exploration found many reactions and compounds on one side of a mirror pair only, and where it found both sides it often found different lowest transition states. The force field adds a smaller orientation error on top. Of the two exploration effects, the missing mirror reactions produce more of the spurious ee than the barrier differences between reactions found on both sides (Section 3.4). Neither problem is specific to ReactionAtlas. Any exploration that samples reactions and saddle points will miss some mirror images, and any network that resolves stereochemistry contains chiral transition states even for achiral reactions (in this network, 96.7% of the 21,347 transition states of achiral reactions are chiral). For most chemical questions this goes unnoticed, because the missing mirror transition state of an achiral reaction has the same energy as the one that was found, and the kinetic model keeps only the lowest barrier per reaction. Chirality is different, since it depends on the difference between two quantities that the data treat independently.

Laurent et al. met the same gap in PubChem, where many chiral molecules appear without their enantiomers, and expanded the database so that every chiral molecule comes with all of them before counting chiral species.[^laurent] For a reaction network the remedy is equally cheap, because the symmetry is exact. Mirror closure (adding the mirror image of every reaction and compound) and energy symmetrisation (giving both members of a mirror pair the lower of their two barriers, and setting $K = 1$ for enantiomerisations) can be applied after exploration without any new quantum chemistry, and together they restore an exactly racemic blank. Taking the lower barrier is a choice. It assumes that the side with the higher barrier missed a transition state, which the geometry matching supports for most pairs. A database could also apply the closure during exploration, by mirroring every accepted reaction and transition state, so that the energy symmetry would hold for individual saddle points. On the force-field side, exact equivariance or averaging over improper as well as proper rotations removes the orientation error,[^langer] although at the barrier differences found here this is the smaller concern.

The results also suggest a simple reporting practice. Stereo-resolved networks could state the fraction of chiral species whose mirror image is present, the fraction of mirror-constructible reactions found on both sides, and the ee produced by a racemic blank run. These numbers take minutes to compute and tell a user whether the network can carry a chirality study.

Our observations are, of course, specific to one network. We used the default temperature of 500 K and the uniform 1 mM initial condition of the ReactionAtlas kinetic model; both choices affect which pairs accumulate, but neither can affect whether a symmetric model stays racemic. Our kinetic model reimplements the repository's selection rules from the exported tables and reproduces the reported network size, but small differences from the authors' own pipeline cannot be excluded. The transition-state matching relies on bonds perceived from distances, which may misread partially formed bonds and contribute to the 8.5% of unmatched graphs. Gas-phase energies and the absence of solvent are properties of the dataset that we did not change.

Once the mirror closure is in place, the network can be used for the question that motivated this work, namely whether a small ee seed in a first-principles formose network is amplified, conserved or erased. We will address this question in a follow-up study.

## Data and code availability

The ReactionAtlas data are available under CC BY 4.0.[^zenodo] All scripts used in this work (dump extraction, mirror classification, transition-state matching, force-field test, kinetic model with the four treatments, figure generation) and the derived tables are available at https://github.com/aykuterd/racemic-blank-test and archived on Zenodo, doi:10.5281/zenodo.25340964.

## Acknowledgements

We thank the ReactionAtlas authors for releasing their network, code and force field openly; this audit would not have been possible otherwise.

## Use of AI tools

The author used Claude (Anthropic; Claude Opus 5.5, through Claude Code) to write and run the analysis code, to search and read the literature and to draft and edit the manuscript. The author directed the study, checked the results and the text, and takes full responsibility for the content. No AI tool is listed as an author.

## References

[^unsleber]: J. P. Unsleber and M. Reiher, "The exploration of chemical reaction networks", *Annu. Rev. Phys. Chem.* **71**, 121–142 (2020), doi:10.1146/annurev-physchem-071119-040123.
[^gugler]: S. Gugler, M. Eissler, K. Kahouli and K.-R. Müller, "ReactionAtlas: Ab origine exploration of chemical reaction networks with machine learning", arXiv:2606.30778 (2026).
[^zenodo]: ReactionAtlas public database dump, Zenodo, doi:10.5281/zenodo.21358136 (CC BY 4.0).
[^repo]: ReactionAtlas code, https://github.com/mx-e/reaction-atlas (commit d8e0ea2).
[^mdet]: M. Eissler, T. Korjakow, S. Ganscha, O. T. Unke, K.-R. Müller and S. Gugler, "How simple can you go? An off-the-shelf transformer approach to molecular dynamics", arXiv:2503.01431 (2025).
[^rdkit]: RDKit: Open-source cheminformatics, version 2026.09.3, https://www.rdkit.org.
[^blackmond]: D. G. Blackmond, "The origin of biological homochirality", *Cold Spring Harb. Perspect. Biol.* **2**, a002147 (2010), doi:10.1101/cshperspect.a002147.
[^frank]: F. C. Frank, "On spontaneous asymmetric synthesis", *Biochim. Biophys. Acta* **11**, 459–463 (1953).
[^laurent]: G. Laurent, D. Lacoste and P. Gaspard, "Emergence of homochirality in large molecular systems", *Proc. Natl. Acad. Sci. USA* **118**, e2012741118 (2021), doi:10.1073/pnas.2012741118.
[^langer]: M. F. Langer, S. N. Pozdnyakov and M. Ceriotti, "Probing the effects of broken symmetries in machine learning", *Mach. Learn.: Sci. Technol.* **5**, 04LT01 (2024), doi:10.1088/2632-2153/ad86a0.
[^eyring]: H. Eyring, "The activated complex in chemical reactions", *J. Chem. Phys.* **3**, 107–115 (1935).
