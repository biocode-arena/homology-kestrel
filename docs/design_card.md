# Design card: kestrel (homology)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| mmseqs-gpu | 0.442 | 0.396 |
| diamond-ultra | 0.349 | 0.333 |
| mmseqs | 0.478 | 0.458 |
| mmseqs-s75 | 0.500 | 0.500 |
| last | 0.300 | 0.250 |
| diamond-fast | 0.416 | 0.396 |
| blastp | 0.541 | 0.521 |

blastp explains the largest share of this tool's components alone (0.521).

## Outside the library

RUS is 0.271: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 4 unmapped items as explained gives RUS 0.254; counting them as unexplained gives 0.398.

The reference tools score 0.000 to 0.312 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: mmseqs-gpu 0.083, diamond-ultra 0.000, mmseqs 0.000, mmseqs-s75 0.000, last 0.250, diamond-fast 0.000, blastp 0.312. Each reference is scored against the other 6 references and this tool against all 7, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.271, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| seeding | `seeding/position_sampling/seed_position_sampling/unlisted` | published_in_field | The LAST manuals describe lastdb -W (initial matches only at positions that are minimum in a window of consecutive positions, under the seed letter order) and -w (every n-th position), and do not limit -W to DNA. These are documented current options, not the method of the original LAST paper. | src/seeding.hpp:188-194; src/main.cpp:262-262; src/seeding.hpp:189-191; src/main.cpp:878-884 |
| scoring_system | `scoring_system/profile_scoring/position_specific_score_matrix/iterated_alignment_pssm` | published_in_field | PSI-BLAST combines significant alignments into a position-specific score matrix (abstract), Gribskov et al. introduced profile analysis (abstract), MMseqs2 and MMseqs2-GPU build and align with profiles, and CS-BLAST derives context-specific profiles from a window around each query residue (abstract). | src/main.cpp:1013-1018; src/pssm.hpp:159-173; src/pssm.hpp:201-211; src/pssm.hpp:210-210; src/pssm.hpp:258-263 |
| statistics | `statistics/extreme_value_parameters/empirical_null_fit/shuffled_or_random_sequences` | published_in_field | HMMER3 fits the Gumbel location to scores of about 200 random sequences, and FASTA estimates E-values by regression on the scores of library sequences, from shuffled sequences for small libraries (guide), with the 1988 and 1998 papers (abstracts) using shuffling (RDF2) and the scores of unrelated sequences. | src/main.cpp:837-837; src/stats.hpp:85-98; src/stats.hpp:123-123; src/stats.hpp:138-138; src/stats.hpp:149-149 |
| search_strategy | `search_strategy/pass_structure/iterative_profile_search/unlisted` | published_in_field | PSI-BLAST, JackHMMER and HHblits iterate profile searches (abstracts), MMseqs2 iterates with profiles built from earlier results (full text), and a review covers profile-profile methods (abstract). | src/main.cpp:866-886; src/main.cpp:1013-1018; src/main.cpp:1026-1030 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| sequence_representation | Query repeat soft masking uses maximum residue counts and scores against short shifted copies, then limits neighborhood size and penalizes seed-start selection. | No family/method fits literally: the masking family fits, but neither an entropy-like window complexity score nor a probabilistic tandem-repeat model is described. |
| prefilter | The compact tier combines two consistent nonoverlapping ungapped segments on nearby diagonals using a gap penalty to decide whether to attempt gapped alignment. | No family/method fits literally: diagonal_segment_chaining specifies dynamic programming, which this two-segment combination does not show; diagonal_region_scoring specifies exact-word runs followed by banded alignment, whereas these segments are profile-scored extensions followed by full alignment. |
| scoring_system | Updated profiles vary gap-initiation costs by column using spanning-row coverage, internal deletion fractions and column scores. | No family/method fits this distinct scoring choice: the PSSM node describes residue scores, the fixed-matrix node does not describe profile-derived gap costs, and no profile-HMM probability model is present. |
| scoring_system | A reversed-profile alignment subtracts excess reverse score from a candidate's forward score before retention and profile inclusion. | No family/method fits a reversed-profile score correction; it neither rescales a matrix from pair compositions nor lowers residue scores using local query composition, and the reverse alignment does not fit a null distribution. |

No absent slots.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6, prompt version extraction_v2, 201 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ab7e79d3de0d.
- Reference library: homology_sota_v1 (mmseqs-gpu, diamond-ultra, mmseqs, mmseqs-s75, last, diamond-fast, blastp).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
