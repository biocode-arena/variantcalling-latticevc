# Design card: latticevc (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.639 | 0.536 |
| clair3 | 0.391 | 0.321 |
| deepvariant | 0.475 | 0.369 |
| gatk | 0.500 | 0.417 |
| freebayes | 0.688 | 0.524 |

bcftools explains the largest share of this tool's components alone (0.536).

## Outside the library

RUS is 0.083: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 5 unmapped items as explained gives RUS 0.073; counting them as unexplained gives 0.375.

The reference tools score 0.083 to 0.333 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.083, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| variant_filtering | `variant_filtering/rule_filters/strand_and_position_bias_tests/unlisted` | published_in_field | The GATK recalibration of DePristo et al. (2011) uses strand bias as an annotation, and the protocol of Van der Auwera et al. (2013) uses annotations such as FS, MQRankSum and ReadPosRankSum; Pinto et al. (2026) describe a samtools strand-bias filter and VarScan2 filters on strand support and read position; the VarScan manual lists a strand filter that ignores variants with more than 90 percent support on one strand. | src/realign_caller.hpp:812-815; src/realign_caller.hpp:1434-1453; src/realign_caller.hpp:54-61 |
| representation_and_merging | `representation_and_merging/allele_composition/primitive_decomposition/unlisted` | published_in_field | vcflib vcfallelicprimitives splits a record with several primitive events into single events (Garrison et al. 2022); bcftools norm -a decomposes complex variants, for example MNVs into SNVs (bcftools manual). | src/pairhmm.hpp:392-392; src/pairhmm.hpp:398-423 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_and_base_quality | Platform-adjusted substitution errors can be blended with empirical mismatch rates by raw quality bin, using low-mismatch sites selected from the input rather than known variant sites. | No family/method fits literally: empirical_base_quality_recalibration specifies exclusion of known variant sites, which this procedure does not use, and alignment_aware_base_quality requires an alignment HMM. The likelihood uses adjusted errors without replacing ordinary input quality bytes. |
| candidate_discovery | Clip breakpoints, indels, clustered SNVs and repeat context seed windows that are expanded and merged before haplotype evaluation. | No family/method fits this regional proposal rule: activity_score_regions requires a per-position chance-of-nonreference activity score, whereas these windows arise from discrete events and proximity/repeat rules. Allele thresholds are mapped separately. |
| local_haplotype_construction | The caller synthesizes individual and pairwise candidate edits plus support-selected backbones and add/remove-one alternatives, then ranks unique haplotypes by additive support to restrict the evaluated set. | No family/method fits synthetic edit-combination construction and its support shortlist: these sequences need not be literal observed read windows, and neither de Bruijn assembly nor MSA is used. The shortlist changes the candidates examined, so it is not merely an acceleration structure. |
| local_haplotype_construction | Illumina soft clips supply additional haplotypes through unique exact reference reanchoring or exact prefix/suffix overlap assembly. | No family/method fits: the local_assembly family lists only de Bruijn and MSA methods, and reanchored or overlap-assembled sequences are not direct aligned-read allele windows. No revised read alignments are described as the evidence subsequently counted. |
| phasing | The two winning local haplotypes determine consistent phased allele orientation for multiple edit spans and phased two-alternate genotypes, without a phase-set identifier or cross-window linkage. | No family/method fits literally: window_haplotype_phase_sets explicitly requires a window-tied phase-set identifier, which is absent. The procedure does not partition reads by MEC/max-cut, tag reads, or re-estimate genotypes from read haplotype assignments. |

Slots in which the mapping found no component: phasing.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 144 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
