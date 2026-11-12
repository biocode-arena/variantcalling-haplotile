# Design card: haplotile (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.766 | 0.690 |
| clair3 | 0.547 | 0.524 |
| deepvariant | 0.649 | 0.571 |
| gatk | 0.516 | 0.476 |
| freebayes | 0.586 | 0.452 |

bcftools explains the largest share of this tool's components alone (0.690).

## Outside the library

RUS is 0.048: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 7 unmapped items as explained gives RUS 0.031; counting them as unexplained gives 0.438.

The reference tools score 0.083 to 0.333 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.048, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| variant_filtering | `variant_filtering/rule_filters/strand_and_position_bias_tests/unlisted` | published_in_field | The GATK recalibration of DePristo et al. (2011) uses strand bias as an annotation, and the protocol of Van der Auwera et al. (2013) uses annotations such as FS, MQRankSum and ReadPosRankSum; Pinto et al. (2026) describe a samtools strand-bias filter and VarScan2 filters on strand support and read position; the VarScan manual lists a strand filter that ignores variants with more than 90 percent support on one strand. | caller.cpp:55-55; caller.cpp:57-57; caller.cpp:58-58; caller.cpp:59-59; caller.cpp:411-411; caller.cpp:327-327 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_and_base_quality | Within each genotype model, observations sharing a read-name hash are collapsed using model-specific quality or likelihood tie rules. | No family/method fits the full mechanism: overlapping_mate_reconciliation specifically requires agreement-dependent quality increases and disagreement-dependent decreases, which this winner-selection deduplication does not perform; alignment-quality filtering and coverage caps do not describe identity-based collapsing. |
| candidate_discovery | ONT homopolymer genotyping expands candidate run lengths around the reference and the observed indel lengths, including lengths without an exact candidate CIGAR allele. | No family/method fits enumerating additional length hypotheses: it is neither an allele-count threshold, an activity-score region nor learned candidate selection. |
| local_haplotype_construction | Local haplotypes are synthesized by applying compatible subsets of candidate edits to the reference, including combinations not required to occur literally in one read, and sequence-identical hypotheses are collapsed by description cost. | No construction method fits: read_allele_windows requires literal multibase sequences observed in reads, whereas this method also synthesizes compatible combinations; neither de Bruijn assembly nor multiple sequence alignment occurs. The subsequent realignment is mapped separately. |
| read_likelihood | Banded affine-gap dynamic programming maximizes a quality-weighted read-haplotype alignment score, which is normalized relative to the best candidate and mixed with mapping-error floors to produce likelihood-like weights. | No family/method fits this full-read maximum-score surrogate: alignment_likelihood and pair_hmm_read_haplotype require summing alignment paths, while base_quality_error_model describes products of fixed pileup observations rather than optimization over gapped alignments. An unlisted variant cannot override a method or family definition. |
| genotype_model | A long-read biallelic indel genotype and GQ can be replaced by a penalized two-state support-count likelihood comparison gated by support fractions and confidence. | No method fully fits this hybrid correction: allele_fraction_rule explicitly has no probability model, whereas this override compares likelihoods; site_genotype_posterior is closer statistically but does not describe the extra fraction-gated overwrite of an existing genotype while retaining its original QUAL and AD. It is recorded separately from the primary site and haplotype enumeration methods. |
| phasing | Local read linkage supports cis/trans choices in jointly scored haplotype pairs, and the selected pair determines composite allele sequences without explicit read haplotags or reported phase sets. | No phasing method fits literally: window_haplotype_phase_sets requires phased reporting with a window identifier, and joint_genotype_and_haplotype_inference specifies genotype re-estimation given read haplotype assignments, which is not demonstrated by pair enumeration and mixture scores alone. No error-minimizing read partition or read tagging is shown. The joint pair model itself is mapped under genotype_model. |
| variant_filtering | Local indel-cluster calls replace preliminary SNP calls, with quality- and overlap-dependent exceptions that retain or restore selected preliminary SNP results. | No family/method fits arbitration between separate model outputs with genotype restoration and deletion-overlap conditions; annotation and confidence thresholds describe some gates but not the replacement mechanism, and no learned rescoring is present. |

Slots in which the mapping found no component: phasing.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 211 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
