# Design card: codonbreeze (genecalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pyrodigal-gv | 0.000 | 0.000 |
| metagenemark2 | 0.407 | 0.467 |
| pyrodigal-meta | 0.571 | 0.667 |
| pyrodigal | 0.556 | 0.767 |
| fraggenescan | 0.229 | 0.267 |
| prodigal | 0.506 | 0.667 |
| phanotate | 0.308 | 0.400 |
| glimmer3 | 0.613 | 0.567 |
| balrog | 0.364 | 0.500 |

pyrodigal explains the largest share of this tool's components alone (0.767).

## Outside the library

RUS is 0.167: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.139; counting them as unexplained gives 0.417.

The reference tools score 0.000 to 0.500 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pyrodigal-gv 0.000, metagenemark2 0.056, pyrodigal-meta 0.000, pyrodigal 0.000, fraggenescan 0.000, prodigal 0.000, phanotate 0.333, glimmer3 0.250, balrog 0.500. Each reference is scored against the other 8 references and this tool against all 9, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.167, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| model_training | `model_training/self_training_on_input/cluster_then_retrain/unlisted` | published_in_field | Glimmer-MG groups metagenomic sequences by likely source organism and retrains its models within each cluster, as is done in iterative schemes for whole genomes. | codonbreeze.py:294-310; codonbreeze.py:296-296; codonbreeze.py:304-304; codonbreeze.py:310-310; codonbreeze.py:486-486 |
| gene_selection | `gene_selection/local_selection/greedy_overlap_resolution/length_score_rules` | published_in_field | Glimmer2 resolves overlaps with rules on ORF lengths, scores and the IMM score of the overlap (as quoted in the Glimmer3 paper), and Orphelia selects genes greedily with a maximal overlap of 60 bp. | codonbreeze.py:366-385; codonbreeze.py:369-371; codonbreeze.py:373-373; codonbreeze.py:375-375; codonbreeze.py:367-367; codonbreeze.py:385-385 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| translation_initiation | Fixed Shine-Dalgarno-like motif weights are modulated by a distance-to-start function, and the maximum upstream hit supplies the motif score. | No method fits literally: motif_bins_with_spacer requires log-likelihood weights learned from the input, while these motif weights and spacer function are fixed heuristics. The matrix and multi-class methods also require mechanisms absent here. A method/unlisted leaf cannot remove the learned-weight requirement. |
| translation_initiation | Start choice favors longer resulting genes through a logarithmic length term and penalizes distance downstream from the earliest usable start; only the length term remains in the stored initiation score. | No translation-initiation family or method covers a handcrafted length-and-position preference among starts. Its role is start choice, so mapping it solely as a coding-model length prior would miss that role; it is neither a codon-type weight nor a learned start classifier. |
| genetic_code_and_errors | Before training, a file-wide heuristic chooses standard stops or releases TGA or TAG according to their counts and rates inside long segments obtained when each tested codon is treated as sense. | The translation-table family fits but no method does: the stop set is inferred rather than declared, no competing gene-model scores select it, and no within-sequence recoding blocks are detected. The small-input standard-stop branch is part of this one heuristic, not an independent declared-table method. |

Slots in which the mapping found no component: genetic_code_and_errors, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 183 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 2992184645c8.
- Reference library: genecalling_sota_v1 (pyrodigal-gv, metagenemark2, pyrodigal-meta, pyrodigal, fraggenescan, prodigal, phanotate, glimmer3, balrog).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
