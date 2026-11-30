# Reproducing the mhcseqs signal-peptide benchmark

**Technical whitepaper · November 2026**

Catalog v2.41.0 · Protein dataset uniprot-2026_03-r3 · Regeneration workflow v2.41.1

### Abstract

Where does the mature MHC chain begin, and which parts form the peptide-binding groove? mhcseqs locates the signal-peptide cleavage site and extracts groove-forming domains from the mature sequence. This paper benchmarks the cleavage step. A change in the name parser dropped two archived human proteins and admitted 98 new labelled candidates, changing the denominator for comparisons across releases.

We reconstructed historical cohort membership and recovered both Class I assignments from archived records. The workflow now regenerates four tables and checks every field. The evaluator matched the annotated cleavage site exactly for 12,016 of 14,721 precursors. After removing each annotated leader, it still called a signal peptide in 42 of the 14,721 mature-only controls.

![Three MHC precursor chains run from N to C. Cleavage removes each signal peptide. In class I, teal α1 and purple α2 are on one heavy chain. In class II, teal α1 and purple β1 are on separate chains.](figures/benchmark/graphical-abstract.png)

**Graphical abstract.** mhcseqs locates signal-peptide cleavage and extracts the domains that form one peptide-binding groove. Class I supplies both domains (α1 and α2) on one heavy chain. Class II pairs α1 from the α chain with β1 from the β chain. The colors identify the extracted `groove1` and `groove2` regions in each sequence. The benchmark scores cleavage and checks for false signal calls on the mature chain. [Class I structure](https://www.rcsb.org/structure/1HLA) · [Class II structure](https://www.rcsb.org/structure/1DLH)

[Download the whitepaper (PDF)](whitepaper.pdf) · [Underlying figure counts (CSV)](figures/benchmark/figure-data.csv)

## Data sources and units of analysis

The released sequence catalog and the signal-peptide (SP) benchmark answer different questions. The catalog integrates named human alleles from IPD-IMGT/HLA, nonhuman alleles from IPD-MHC, and sequence references from UniProt and GenBank. Its raw export has 79,779 rows. After grouping and representative selection, its full export has 56,670 rows. The selected source on a representative identifies its provenance. Multiple raw records can contribute to the same allele group. The one reconstructed representative is mouse H2-K*bm8. [1](https://www.ebi.ac.uk/ipd/imgt/hla/) · [2](https://www.ebi.ac.uk/ipd/mhc/) · [3](https://github.com/pirl-unc/mhcseqs/releases/tag/v2.41.0)

The benchmark starts with a separate vertebrate protein collection. A UniProtKB 2026_03 query retrieved candidate MHC-related records using taxonomy, keywords and protein names. UniSave supplied versioned entries for preserved accessions missing from the query. The source bundle includes protein sequences, signal features, names, and a taxonomy table covering 1,405 taxa. A manifest pins the downloaded files by size and SHA-256. [4](https://github.com/pirl-unc/mhcseqs/releases/tag/data-mhc-proteins-uniprot-2026_03-r3)

![Catalog representative counts by selected source beside counts of UniProtKB and archived UniSave records in the candidate collection and benchmark.](figures/benchmark/sources.svg)

**Figure 1. Where the records came from.** Panel A counts representatives in the v2.41.0 full export. Bar lengths use all 56,670 representatives as the denominator. Panel B counts accessions. Archived records account for 203 of 55,719 candidates and 190 of 14,721 frozen positives. Adding counts across panels would double-count overlapping sources and mix units.

## Curation and the frozen cohort

Protein identity and eligibility for a cleavage benchmark require different evidence. The r3 protein dataset assigns an identity disposition to every candidate and preserves unresolved records. Curators recorded 22 accession-level decisions in r3, including three grouper proteins whose archived labels and domain evidence support Class II beta. A structural fit is retained as a separate parser observation even when the source-based identity decision excludes a record. [4](https://github.com/pirl-unc/mhcseqs/releases/tag/data-mhc-proteins-uniprot-2026_03-r3)

For the SP cohort, selection first excludes annotated fragments and sequences outside 100–500 residues. It requires an eligible Class I alpha, Class II alpha or Class II beta assignment. A positive must have a numeric source SIGNAL feature starting at residue 1 and ending before the sequence ends. Eligible proteins lacking a signal annotation can enter the unlabelled set when their sequence begins with methionine. These records have unknown cleavage status and stay outside the accuracy denominator.

![Protein identity dispositions beside a staged reduction from 55,719 candidates to 19,203 historical cohort members.](figures/benchmark/curation.svg)

**Figure 2. Two decisions on the same starting collection.** Panel A reports identity dispositions from the released protein table. Panel B replays the historical selection order. The fragment and length filters remove 26,600 and 4,017 records respectively. Class and chain eligibility removes 4,701 more. The final step removes 1,198 records with incomplete N-terminal evidence under the selection rule. Bar lengths in each panel use 55,719 as the denominator.

## Benchmark performance and interpretation

For each annotated precursor, the evaluator dispatches the production parser using the benchmark class and chain, refines the predicted cleavage boundary, and compares the predicted leader length with the source annotation. Exact agreement requires equality. Agreement within two residues includes exact calls. All 14,721 parents enter these denominators, including rows for which the evaluator returns zero.

![Per-chain exact and within-two cleavage counts and the three outcomes for mature-only negative controls.](figures/benchmark/benchmarks.svg)

**Figure 3. Boundary agreement and control outcomes.** The evaluator returned 12,016 exact boundaries (81.6%) and 12,808 within two residues (87.0%). The dark segment is the exact share and the lighter extension adds near matches. On leader-removed controls, 14,183 parsed with zero signal, 496 abstained with zero signal, and 42 produced a positive call (0.29%). Each control uses its parent’s class and chain and has an expected leader length of zero.

**Limits of interpretation.** Only 120 of the 14,721 positive records are reviewed UniProt entries. The source feature can itself be a computational prediction. The parent population spans 533 taxon IDs, with 5,121 nonhuman-primate and 3,335 fish records. The distributed boundary model’s training metadata identifies this enriched corpus. These pooled rates describe a regression benchmark with training overlap. A prospective estimate of generalization would require independent proteins, experimental cleavage evidence and a split that controls sequence relatedness. Mature-only controls test persistence of a positive call after leader removal and share sequence with their parents.

## What changed during regeneration

The reference reconstruction used the mhcseqs v2.6.12 generator, mhcgnomes 3.41.0 and the r3 source files and curation. It reproduced all 14,721 raw positives and 4,482 unlabelled rows. With mhcgnomes 3.100.0, unrestricted selection lost two positives, admitted 98 new positives and admitted eight new unlabelled records. Among the retained raw records, every field agreed. Re-enriching the original positive population exposed exactly two rejected accessions. Both have class I alpha-chain domain annotations IPR001039 and IPR010579 in their archived UniProt entries. [5](https://rest.uniprot.org/unisave/A0A4D6NYZ2?format=txt&versions=30) · [6](https://rest.uniprot.org/unisave/D0V0C4?format=txt&versions=88)

| Accession | Archived name | Entry version | Retained source detail |
|---|---|---:|---|
| A0A4D6NYZ2 | HLA-A2 SLU | 30 | Gene field empty |
| D0V0C4 | HLA-A11 antigen A11.2 | 88 | Raw gene label A1102 |

**Automatic verification.** From a source checkout with mhcseqs installed, run `python -m scripts.regenerate_sp_benchmark`. On first use it downloads the pinned bundle. Later runs can use a verified cache offline. The frozen roster supplies only accession and population. Source metadata, sequences, eligibility and control sequences are derived afresh. A lost member or a changed table fails verification. The check covers schema, order and every field of the raw positives, unlabelled rows, enriched positives and mature-only controls. GitHub Actions runs it on pull requests to main, pushes to main, weekly and on manual dispatch. To retain the verified tables, pass `--output-dir <directory>`.

**Reproducing the measurements.** Run `python -m scripts.evaluate_sp_ground_truth` and `python -m scripts.evaluate_sp_negative_controls` with default early shortcuts. Figure 3 groups positive predictions by source class and chain. The unrestricted discovery path remains available through `scripts.fetch_sp_ground_truth`. A newly eligible accession can be evaluated for a future cohort revision without changing the frozen denominator. [7](https://github.com/pirl-unc/mhcseqs/issues/229)

### Primary sources and release artifacts

1. [IPD-IMGT/HLA database](https://www.ebi.ac.uk/ipd/imgt/hla/)
2. [IPD-MHC database](https://www.ebi.ac.uk/ipd/mhc/)
3. [mhcseqs v2.41.0 catalog, manifest and validation report](https://github.com/pirl-unc/mhcseqs/releases/tag/v2.41.0)
4. [UniProt 2026_03 r3 protein records and source bundle](https://github.com/pirl-unc/mhcseqs/releases/tag/data-mhc-proteins-uniprot-2026_03-r3)
5. [UniSave A0A4D6NYZ2, entry version 30](https://rest.uniprot.org/unisave/A0A4D6NYZ2?format=txt&versions=30)
6. [UniSave D0V0C4, entry version 88](https://rest.uniprot.org/unisave/D0V0C4?format=txt&versions=88)
7. [Regeneration investigation and linked implementation](https://github.com/pirl-unc/mhcseqs/issues/229)
