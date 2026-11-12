# Design card: posteriorloom (msa)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| muscle | 0.571 | 0.500 |
| famsa | 0.627 | 0.583 |
| mafft | 0.758 | 0.917 |
| clustalo | 0.462 | 0.500 |
| kalign | 0.562 | 0.542 |

mafft explains the largest share of this tool's components alone (0.917).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 6 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.317.

The reference tools score 0.083 to 0.357 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| pairwise_distance | Initial guide distances use cosine similarity of normalized reduced-alphabet dipeptide and tripeptide count vectors with a sequence-length-ratio modifier. | No family/method fits literally: word_matching/kmer_fraction requires a fraction of shared words, whereas this is a normalized count-vector dot product; embedding/seed_distance_embedding requires distances to seed sequences. A reduced alphabet alone cannot establish the kmer_fraction method. |
| pairwise_distance | The guide distance blends the initial composition distance with one minus identity weighted by the augmented, consistency-transformed residue library wherever sufficient library mass exists. | No family/method fits: this is neither a full pairwise alignment score or expected accuracy nor identity between rows of an existing multiple alignment. The library can support mutually incompatible residue pairs and is not a completed alignment. |
| sequence_weighting | Inverse Gaussian density in the blended sequence-distance matrix determines sequence weights used in profile frequencies, occupancy and cross-profile library contributions. | No family/method fits: the weights are computed directly from pairwise-distance density, not from tree branches or per-column residue diversity. |
| residue_scoring | Residue pairs on the local affine alignment path are inserted into the posterior library or raised to a fixed minimum evidence weight before consistency transformation. | No family/method fits this evidence-fusion operation: flooring or inserting local-path weights is not posterior inference, agreement scoring or support through a third sequence. The local alignment algorithm and subsequent consistency transform are already mapped, but do not describe this augmentation. |
| residue_scoring | For larger inputs, the residue library includes only the undirected union of nearest-neighbor sequence pairs, and consistency updates only initially nonempty pair libraries. | No family/method fits selection of sequence-pair candidates for a residue-scoring library. This changes available scoring evidence rather than merely accelerating an unchanged result; it is not a restricted alignment-matrix band or a vector-clustering guide tree. The numerical cutoffs are not separate components. |
| gap_model | Aligning two existing profile columns incurs an additional penalty proportional to their weighted residue-gap occupancy products. | No family/method fits this penalty on existing residue-gap pairs inside matched columns: it is not an opening or extension charge for a newly inserted gap, nor a position-specific opening or closing modifier. The affine and profile-derived opening costs are mapped separately. |

Slots in which the mapping found no component: pairwise_distance, sequence_weighting, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 174 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
