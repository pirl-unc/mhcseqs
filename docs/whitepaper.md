# Aligning MHC class I and class II binding grooves across vertebrates

**mhcseqs technical whitepaper · November 2026**

### Abstract

Which residues occupy corresponding positions in the binding grooves of a fish MHC molecule and a human one? The comparison starts with sequences deposited as precursors, mature chains or fragments. mhcseqs curates these records, identifies the groove-forming domains and aligns them on a shared set of IMGT-based coordinates. A class I heavy chain supplies both groove domains. In class II, the α and β chains each supply one.

The v2.41.0 catalog contains 56,670 representative records. We aligned the 36,846 chains with a complete parse for their chain type and compared residue occupancy across classes. The alignment retains gaps, missing domains and insertions so that readers can distinguish a sequence difference from an unobserved position.

![Catalog sources lead to class-specific domain extraction, followed by alignment of the extracted groove regions to 100 first-half and 102 second-half positions.](figures/benchmark/graphical-abstract.png)

**Graphical abstract.** A column in the aligned groove refers to the same domain position across sequences, even when the precursors have different leader lengths. Signal-peptide cleavage is one boundary the parser may need to resolve. β2m denotes β2-microglobulin.

[Download the whitepaper (PDF)](whitepaper.pdf) · [Figure counts (CSV)](figures/benchmark/figure-data.csv) · [Alignment data (JSON)](figures/grooves/alignment-data.json)

## Sampling MHC diversity across vertebrates

The catalog integrates named human alleles from IPD-IMGT/HLA, nonhuman alleles from IPD-MHC, and sequence references from UniProt and GenBank. Its raw export has 79,779 rows. After grouping and representative selection, its full export has 56,670 rows. The selected source on a representative identifies its provenance. Multiple raw records can contribute to the same allele group. The one reconstructed representative is mouse `H2-K*bm8`. [1](https://www.ebi.ac.uk/ipd/imgt/hla/) · [2](https://www.ebi.ac.uk/ipd/mhc/) · [3](https://github.com/pirl-unc/mhcseqs/releases/tag/v2.41.0)

The catalog samples jawed vertebrates, from fish and amphibians to birds and mammals. A separate vertebrate protein collection supplies accession-level identity evidence and annotations for signal-peptide (SP) validation. A UniProtKB 2026_03 query retrieved candidate MHC-related records using taxonomy, keywords and protein names. UniSave supplied versioned entries for preserved accessions missing from the query. The source bundle includes protein sequences, signal features, names, and a taxonomy table covering 1,405 taxa. A manifest pins the downloaded files by size and SHA-256. [4](https://github.com/pirl-unc/mhcseqs/releases/tag/data-mhc-proteins-uniprot-2026_03-r3)

![Catalog representative counts by selected source beside counts of UniProtKB and archived UniSave records in the candidate collection and benchmark.](figures/benchmark/sources.svg)

**Figure 1. Where the records came from.** Panel A counts representatives in the v2.41.0 full export. Bar lengths use all 56,670 representatives as the denominator. Panel B counts accessions. Archived records account for 203 of 55,719 candidates and 190 of 14,721 frozen positives. Adding counts across panels would double-count overlapping sources and mix units.

**Evolutionary coverage.** The complete-parse set contains 2,027 fish records, 1,061 bird records and 429 records in the catalog’s other-vertebrate category, which includes amphibians. Human records alone account for 23,969 of 36,846. The 360 distinct species labels in this set are source strings and can include synonyms. Row totals reflect deposition and sampling intensity. They cannot establish how frequently a groove feature occurs in nature.

## Extracting the groove from a chain

A mature class I heavy chain carries two adjacent groove domains, α1 and α2. The following α3 domain supports the groove. In class II, α1 on the α chain and β1 on the β chain meet in the assembled molecule. Each chain also has its own support domain. These relationships let the parser extract corresponding sequence regions even though the domains occur on different numbers of polypeptides. [HLA-A2 structure](https://www.rcsb.org/structure/1HLA) · [HLA-DR1 structure](https://www.rcsb.org/structure/1DLH)

mhcseqs scores candidate domain boundaries against the architecture of the whole chain. Evidence includes conserved cysteine spacing, flanking residues, domain junctions and downstream support domains. An N-terminal leader, when present, contributes cleavage evidence. Mature deposits can start directly in the groove. Ambiguous cases can trigger a profile-alignment check. The exported groove strings retain their spans within the deposited sequence. [Parser methods and status definitions](https://pirl.unc.edu/mhcseqs/parsing/)

![Share and count of non-B2M representatives with a complete chain-level groove parse in six catalog groups.](figures/grooves/coverage.svg)

**Figure 2. What counts as a complete parse.** For class I, an `ok` row contains α1 and α2. For class II it contains the expected domain of one chain. The denominator is the number of representatives in each group after excluding β2m. These are parser outcomes on deposited material, which includes fragments. Whole class II grooves require compatible α/β pairs.

**Partial evidence remains usable.** The same release has 5,985 class I records with only α2 recovered and 870 with only α1. A fragment can therefore contribute an observed half without supplying the other half. Another 764 representatives are labelled `missing_groove`. The 270 β2-microglobulin representatives contribute no groove domain. Source-supported chain identity matters: reclassifying three grouper sequences as class II β places their recovered domain in the second half of the alignment. [Catalog and validation report](https://github.com/pirl-unc/mhcseqs/releases/tag/v2.41.0) · [Accession-level curation](https://github.com/pirl-unc/mhcseqs/pull/227)

## Comparing homologous groove positions

An index into the raw protein shifts whenever a leader, loop insertion or terminal segment changes length. mhcseqs aligns each extracted G-domain using the class-appropriate reference/profile and projects the result into a pan-class frame based on IMGT G-domain numbering. The first 100 slots compare class I α1 with class II α1. The next 102 compare class I α2 with class II β1. Positions are identified by half and IMGT column, including named insertion slots. [IMGT numbering](https://pubmed.ncbi.nlm.nih.gov/15936075/) · [mhcseqs alignment specification](https://pirl.unc.edu/mhcseqs/pan-class-alignment/)

![Selected aligned residue columns from zebrafish, frog, chicken, human and grouper, followed by the share of columns occupied in both classes.](figures/grooves/pan-class.svg)

**Figure 3. Reading across a column.** Panel A shows four class I heavy chains and two class II examples. The human DR1 row pairs DRA and DRB1 explicitly. The grouper row contains only a β chain, so its first half is unknown (`X`). A dash denotes an alignment gap. Panel B colors a slot when at least 5% of class I records and 5% of the corresponding class II chain records carry a known residue. **169 of 202 slots** meet this threshold, including 81 of 100 first-half and 88 of 102 second-half slots.

At first-half positions 57–60, human class I reads PEYW, chicken reads QQYW and zebrafish reads KEYD. Human DRA has four gaps there. At second-half positions 11 and 74, the displayed class I and class II β chains all carry cysteine. The same coordinates reveal both conserved landmarks and lineage-specific differences. [Example accessions, allele names and full alignments](figures/grooves/alignment-data.json)

## Using the aligned groove

For two molecules of different classes, the useful comparison is a residue at a named structural position. Looking up position 57 in the first half selects proline in the human class I example and a gap in HLA-DR1. The corresponding character index in each untrimmed precursor would depend on its leader and upstream insertions.

From a checkout with the v2.41.0 catalog installed, the public API reproduces that comparison:

```python
from mhcseqs import load_catalog

catalog = load_catalog()
class_i = catalog.pan_class_features("HLA-A*02:01")
dr1 = catalog.pan_class_features("HLA-DRA*01:01", "HLA-DRB1*01:01")
i = class_i["slots"].index(("HALF1", "57"))
assert class_i["slots"] == dr1["slots"]
assert (class_i["seq"][i], dr1["seq"][i]) == ("P", "-")
```

**What the frame retains.** A known residue, a gap at an aligned position, and a missing or unknown residue have different meanings. The fixed sequence uses `-` for gaps and `X` for unavailable or unknown residues. Per-slot insertion counts, overflow strings and terminal overhangs preserve additional sequence context. For an assembled class II comparison, record the identities of both partners. For a single-chain comparison, retain the missing half explicitly. [API and pairing rules](https://pirl.unc.edu/mhcseqs/python-api/)

**What the comparison supports.** Shared columns let researchers measure sequence variation at homologous positions and select a common set of 46 pocket-related positions for analysis. Occupancy measures how often rows supply a known residue there. Alignment accuracy across distant lineages requires independent structural comparisons. Peptide specificity also depends on the residues and geometry of each groove, particularly in divergent or nonclassical molecules.

**Reproducing Figures 2 and 3.** Download `mhc-full-seqs.csv.gz` from the [v2.41.0 release](https://github.com/pirl-unc/mhcseqs/releases/tag/v2.41.0). Run `python -m scripts.audit_whitepaper_grooves mhc-full-seqs.csv.gz` from the source checkout. Its JSON output supplies the chain and catalog-group counts, per-column occupancy and example alignments. The occupancy calculation gives each catalog row one vote.

## Supporting validation of signal-peptide cleavage

For each annotated precursor, the evaluator dispatches the production parser using the benchmark class and chain, refines the predicted cleavage boundary, and compares the predicted leader length with the source annotation. Exact agreement requires equality. Agreement within two residues includes exact calls. All 14,721 parents enter these denominators, including rows for which the evaluator returns zero.

![Per-chain exact and within-two cleavage counts and the three outcomes for mature-only negative controls.](figures/benchmark/benchmarks.svg)

**Figure 4. Boundary agreement and control outcomes.** The evaluator returned 12,016 exact boundaries (81.6%) and 12,808 within two residues (87.0%). The dark segment is the exact share and the lighter extension adds near matches. On leader-removed controls, 14,183 parsed with zero signal, 496 abstained with zero signal, and 42 produced a positive call (0.29%). Each control uses its parent’s class and chain and has an expected leader length of zero.

**Limits of interpretation.** Only 120 of the 14,721 positive records are reviewed UniProt entries. The source feature can itself be a computational prediction. The parent population spans 533 taxon IDs, with 5,121 nonhuman-primate and 3,335 fish records. The distributed boundary model’s training metadata identifies this enriched corpus. These pooled rates describe a regression benchmark with training overlap. A prospective estimate of generalization would require independent proteins, experimental cleavage evidence and a split that controls sequence relatedness. Mature-only controls test persistence of a positive call after leader removal and share sequence with their parents.

## Reproducing the cleavage validation cohort

Protein identity and eligibility for a cleavage benchmark require different evidence. The r3 protein dataset assigns an identity disposition to every candidate and preserves unresolved records. Curators recorded 22 accession-level decisions in r3, including three grouper proteins whose archived labels and domain evidence support Class II beta. A structural fit is retained as a separate parser observation even when the source-based identity decision excludes a record. [4](https://github.com/pirl-unc/mhcseqs/releases/tag/data-mhc-proteins-uniprot-2026_03-r3)

For the SP cohort, selection first excludes annotated fragments and sequences outside 100–500 residues. It requires an eligible Class I alpha, Class II alpha or Class II beta assignment. A positive must have a numeric source SIGNAL feature starting at residue 1 and ending before the sequence ends. Eligible proteins lacking a signal annotation can enter the unlabelled set when their sequence begins with methionine. These records have unknown cleavage status and stay outside the accuracy denominator.

![Protein identity dispositions beside a staged reduction from 55,719 candidates to 19,203 historical cohort members.](figures/benchmark/curation.svg)

**Figure 5. Two decisions on the same starting collection.** Panel A reports identity dispositions from the released protein table. Panel B replays the historical selection order. The fragment and length filters remove 26,600 and 4,017 records respectively. Class and chain eligibility removes 4,701 more. The final step removes 1,198 records with incomplete N-terminal evidence under the selection rule. Bar lengths in each panel use 55,719 as the denominator.

**Reproducibility.** Replaying the historical selection recovered 14,721 positives and 4,482 unlabelled accessions. A later name parser lost two archived Class I entries and admitted 98 additional positives. The frozen roster records accession and population. Regeneration rederives sequences, annotations and mature-only controls from pinned evidence and checks every field of all four tables. [Archived HLA-A2 entry](https://rest.uniprot.org/unisave/A0A4D6NYZ2?format=txt&versions=30) · [Regeneration audit](https://github.com/pirl-unc/mhcseqs/issues/229)

Run `python -m scripts.regenerate_sp_benchmark` to verify the frozen tables. The first run downloads the source bundle. A verified cache works offline. Run `python -m scripts.evaluate_sp_ground_truth` and `python -m scripts.evaluate_sp_negative_controls` for the cleavage measurements in Figure 4.
