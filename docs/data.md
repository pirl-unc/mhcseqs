# Datasets and columns

This page describes what a build contains, what each exported column means,
and the separately versioned `mhc-proteins` record layer. Read it before
filtering rows or comparing the two datasets, which are deliberately not the
same population.

## Current data summary

All sources (IMGT/HLA, IPD-MHC, curated mouse H2 / rat RT1 references in
`mouse_h2_sequences.csv` and `rat_rt1_sequences.csv`, and curated UniProt/GenBank
references) are merged into a single dataset (~56,800 representatives across 558+
species; ~36,700 complete `status="ok"` grooves; 99.3%+ groove parse rate on
IMGT/IPD-MHC entries). Representative breakdown from a recent release build:

| Category | Class I | Class II | Other | Total |
|---|---:|---:|---:|---:|
| human | 18,040 | 8,196 | 25 | 26,261 |
| nhp | 4,475 | 2,414 | 0 | 6,889 |
| murine | 964 | 566 | 73 | 1,603 |
| ungulate | 650 | 1,132 | 6 | 1,788 |
| carnivore | 174 | 330 | 2 | 506 |
| other_mammal | 2,312 | 1,265 | 248 | 3,825 |
| bird | 5,974 | 3,337 | 163 | 9,474 |
| fish | 1,264 | 3,594 | 72 | 4,930 |
| other_vertebrate | 471 | 665 | 28 | 1,164 |
| **total** | **34,324** | **21,499** | **617** | **56,440** |

Covering 558+ species. Groove parse success rate on IMGT/IPD-MHC
entries: 99.3%.

## Key columns

| Column | Description |
|---|---|
| `two_field_allele` | Canonical mhcgnomes-parseable allele name at two-field resolution (or whitespace-free accession-backed `<SpeciesPrefix>-<Gene>*uniprot:<ACC>` / `<SpeciesPrefix>-uniprot:<ACC>` for uncurated UniProt rows) |
| `gene` | MHC gene (e.g., A, DRB1, BF, UA) |
| `mhc_class` | I or II |
| `chain` | alpha, beta, or B2M |
| `species` | Latin binomial from source |
| `species_category` | One of the 9 [species categories](#species-categories) |
| `source` | Origin of the protein, including `imgt`, `ipd_mhc`, `ipd_mhc_cdna`, `uniprot`, `genbank` and `ensembl` |
| `source_id` | Database accession for provenance |
| `groove_status` | See [groove status values](parsing.md#groove-status-values) |
| `is_functional` | True if groove parsed and not null/pseudogene |

## All columns

`mhcseqs build` writes two CSVs. `mhc-seqs-raw.csv` has one row per source
sequence record; `mhc-full-seqs.csv` has one representative row per two-field
allele, with the structural decomposition added.

### `mhc-full-seqs.csv`

| Column | Description |
|---|---|
| `two_field_allele` | Canonical mhcgnomes-parseable allele name at two-field resolution (or whitespace-free accession-backed `<SpeciesPrefix>-<Gene>*uniprot:<ACC>` / `<SpeciesPrefix>-uniprot:<ACC>` for uncurated UniProt rows) |
| `representative_allele` | Full-resolution allele chosen as the representative |
| `protein_seq_selection` | How the representative was chosen (`unique`, `nested_longest`, ...) |
| `registry_id`, `nucleotide_id` | For `deposited_translation`, the original IPD accession and the versioned nucleotide record. The translated protein accession is in `source_id`. Blank for other selection methods. |
| `gene`, `mhc_class`, `chain`, `species`, `species_category`, `species_prefix`, `source`, `source_id` | As in [key columns](#key-columns); `species_prefix` uses the canonical source-attested MHC prefix (e.g. `HLA`, `H2`, `Gaga`, `Mamu`, `Saha`, `FLA`, `BoLA`, `DLA`, `SLA`) or full binomial alias when no attested prefix exists |
| `seq_len`, `sequence` | Length and sequence of the full protein |
| `mature_start` | Offset where the mature protein begins (signal peptide length) |
| `mature_sequence` | Protein with the signal peptide removed |
| `groove1`, `groove2` | The two groove halves (see [structural decomposition](parsing.md)) |
| `groove_seq` | `groove1` followed by `groove2` |
| `groove1_len`, `groove2_len` | Lengths of the groove halves |
| `ig_domain`, `ig_domain_len` | Ig-like support domain and its length |
| `tail`, `tail_len` | Linker, transmembrane and cytoplasmic region, and its length |
| `domain_architecture` | Typed domain grammar, e.g. `signal_peptide|g_alpha1|g_alpha2|c1_alpha3|tail_linker|transmembrane|cytoplasmic_tail` |
| `domain_spans` | 1-based domain coordinates in `sequence`, e.g. `signal_peptide:1-24;g_alpha1:25-114;...` |
| `groove_status` | Parse outcome; see [groove status values](parsing.md#groove-status-values) |
| `groove_flags` | Comma-separated parser flags (empty for a clean parse) |
| `anchor_type` | Which Cys pair anchored the parse (`alpha2_cys`, `alpha3_cys`, `beta1_cys`, `beta2_cys`, `raw_fragment`) |
| `is_null`, `is_questionable`, `is_pseudogene` | Allele status flags |
| `is_functional` | True if groove parsed and not null/pseudogene |

### `mhc-seqs-raw.csv`

| Column | Description |
|---|---|
| `allele_raw` | Allele token or accession from the source record |
| `allele_normalized` | Full-resolution name normalized by mhcgnomes |
| `two_field_allele` | Truncated to two-field resolution |
| `gene`, `mhc_class`, `chain`, `species`, `species_category`, `species_prefix`, `source`, `source_id` | As in [key columns](#key-columns) |
| `seq_len`, `sequence` | Length and sequence of the full protein |
| `has_signal_peptide` | True when the sequence starts with Met and the parsed mature start is plausible |
| `signal_peptide_len` | Mature start offset from the groove parser |
| `signal_peptide_seq` | Residues before the mature start |
| `is_null`, `is_questionable`, `is_pseudogene` | Allele status flags |

B2M signal boundaries come from exact-sequence UniProtKB 2026_04 signal annotations.
An empty raw signal field on a B2M reference means the curated boundary is unknown.
For B2M both catalog CSVs preserve the `SIGNAL` feature evidence in `source_signal_evidence`
(e.g. `ECO:0000269` for experimental PubMed annotations such as human `P61769`,
`ECO:0000256` for automatic SignalP predictions) and `source_signal_evidence_source`
(e.g. `PubMed`, `SAM:SignalP`). Validation keeps all non-methionine B2M leaders
visible with their original coordinates while distinguishing predicted boundaries
on UniProt fragments from unflagged entries such as bat `G1P4M9`.
The mouse `H2-K*bm8` precursor is reconstructed from UniProt P01901 with the four
mature-chain substitutions recorded in `mouse_h2_sequences.csv`. PDB 2CLZ
supports residues 22–300 of the precursor.

Both CSVs preserve the curated source's `is_fragment` value as
`source_is_fragment`. An explicit `True` marks a fragment, `False` means
the source did not flag one, and a blank means unknown. In the representative
CSV this refers to the selected source. A blank is common for registry FASTA
records. Archived records can still have an explicit annotation. Use
`CatalogEntry.is_complete_groove` for domain coverage and
`NetMHCProjection.is_complete_pseudoseq` for the 34 features. A fragment
can cover both, as GenBank BAI44723.1 does.

Both catalog CSVs record the UniProtKB release used for accession reconciliation
in `source_status_release`. The 2026_04 snapshot distinguishes `active`,
`deleted`, and `merged` accessions in `source_status`. An empty status means
this snapshot has no audit for that row. Historical records retain their
accession and sequence. `source_uniparc_id` identifies the archived sequence
and `source_successor` records the primary accession after a merge.
`source_sequence_match` compares the exported protein with the audited
primary or archived sequence. `source_successor_sequence_match` separately
compares it with the successor. Both comparisons use the complete sequence
and report `exact` or `different` when evidence is available. Ambiguous
residue normalization can produce a difference.

## Species categories

`mhcseqs.normalize_species()` assigns a fine-grained class and
`mhcseqs.normalize_mhc_species()` maps it to one of nine `species_category`
values:

| Category | Fine-grained classes |
|---|---|
| `human` | human |
| `nhp` | macaque, chimpanzee, gorilla, orangutan, baboon, other_nhp |
| `murine` | mouse, rat |
| `ungulate` | cattle, pig, horse, sheep, goat |
| `carnivore` | dog, cat |
| `other_mammal` | rabbit, bat, marsupial, monotreme, cetacean, other_mammal |
| `bird` | chicken, other_bird |
| `fish` | salmon, zebrafish, shark, other_fish |
| `other_vertebrate` | reptile, amphibian, other_vertebrate |

## Species prefixes

mhcseqs emits canonical source-attested `mhcgnomes` MHC species prefixes such as
`HLA-A*02:01`, `H2-K*b`, `Gaga-BF2*21:01`, `Mamu-A1*001:01`, `Saha-I*27`, and
`FLA-E*003:01`, falling back to full-binomial aliases such as
`AnasPlatyrhynchos-UAA*01` and `CyanistesCaeruleus-DAB1` for species without an
attested MHC prefix. Its input registry accepts 476 current, historical, and
external-database prefix assignments—including all 137 designation tokens in
the current 125-organism IPD-MHC taxonomy register—and records an evidence URL
for every one. Colliding short codes require explicit species context. mhcseqs
does not invent abbreviated species prefixes, and mechanically generated
2+2/4+4/5+5 aliases are rejected unless that exact spelling has external
evidence. See the [prefix audit](https://github.com/pirl-unc/mhcseqs/blob/main/data/species_prefix_audit_20260831.md).
The audit includes a versioned UniProtKB/UniSave provenance snapshot for all
239 records behind the 21 historical pairs that previously lacked raw inputs.

## Curated reference tables bundled with the package

In addition to the built MHC catalog CSVs, the `mhcseqs` package ships curated
offline CSV tables that power `resolve_ectodomain`, `lookup_b2m`, and
`resolve_coreceptor`.

### `b2m_sequences.csv` (288 species)

Curated vertebrate beta-2-microglobulin (B2M) precursors and signal-peptide
cleavage coordinates verified against UniProtKB 2026_04 across all nine MHC
species categories (1 human, 9 NHP, 2 murine, 5 ungulate, 3 carnivore, 16 other
mammal, 160 bird, 69 fish including cartilaginous fish, and 23 reptile /
amphibian / other vertebrate species). Used by `mhcseqs.lookup_b2m()` and by
`resolve_ectodomain()` to supply `stalk2` for MHC Class I complexes.

### `coreceptor_sequences.csv` (450 entries, 155 species)

Curated UniProt mature extracellular ectodomains for MHC-docking adaptive
coreceptors and innate receptors across 155 jawed-vertebrate species.
The table includes 45 reviewed Swiss-Prot and 405 TrEMBL entries, with
381 Type I and 69 Type II transmembrane proteins.

| Receptor | Entries | Topology | Lineage scope |
|---|---:|---|---|
| `CD8A` | 111 | Type I | Jawed vertebrates |
| `CD8B` | 73 | Type I | Jawed vertebrates |
| `CD4` | 97 | Type I | Jawed vertebrates (absent in Gadiformes) |
| `LAG3` | 90 | Type I | Jawed vertebrates |
| `KLRD1` (CD94) | 49 | Type II | Eutherian mammals |
| `KLRC1` (NKG2A) | 10 | Type II | Eutherian mammals |
| `KLRC2` (NKG2C) | 10 | Type II | Eutherian mammals |
| `LILRB1` (ILT2) | 3 | Type I | Primates |
| [`KIR2DL2`](https://www.uniprot.org/uniprotkb/P43627/entry) | 1 | Type I | Human |
| [`KIR2DL3`](https://www.uniprot.org/uniprotkb/P43628/entry) | 1 | Type I | Human |
| [`KIR2DS2`](https://www.uniprot.org/uniprotkb/P43631/entry) | 1 | Type I | Human |
| `KIR3DL1` | 2 | Type I | Primates |
| `KIR3DS1` | 2 | Type I | Primates |

Every entry is audited for ectodomain boundary consistency (signal cleavage to
transmembrane start for Type I; transmembrane end to C-terminus for Type II),
absence of ambiguous `X` residues, all-vs-all BLOSUM62 nearest-neighbor
orthology, and receptor-specific signaling invariants (short N-terminal stem on
`KLRD1`, cytoplasmic ITIM on inhibitory `KLRC1`, activating TM basic residue
without ITIM on `KLRC2`, and long vs short cytoplasmic tails on `KIR3DL1` vs
`KIR3DS1`).

### `ipd_mhc_translations.csv`

For [19 reviewed fragments](https://github.com/pirl-unc/mhcseqs/issues/312)
the representative comes from a full coding sequence linked by IPD-MHC.
The raw CSV preserves the registry protein. All three accessions resolve
to the same representative in the full catalog.

```python
from mhcseqs import load_catalog

catalog = load_catalog()
entry = catalog.get("BoLA-DQB*013:01")
assert entry is catalog.get("BOLA03060") is catalog.get("D37954.1")
assert entry.source_id == "BAA07171.1"
assert entry.is_complete_groove
```

Use `mhcseqs lookup BOLA03060 --all` to compare both records when the raw
and full CSVs are installed. For the mouse Q4 protein, the two accessions
identify distinct records. Use `Q8HWB2` for the complete 354-residue protein
and `Q0WXH7` for the 171-residue fragment.

### `curated_genbank_sequences.csv`

The curated references include the [FVB/NJ mouse H2-K1 translation](https://www.informatics.jax.org/sequence/ENSMUSG00205047450).
Look up `H2-K*ensembl:ENSMUSP00205064455.1` or `ENSMUSP00205064455.1` for that strain.
The unqualified `H2-K*q` still resolves to the historical fragment P14428.

Other curated references cover alleles
where upstream IPD-MHC submissions are truncated, carry an exon-3 deletion, or
are absent from IPD-MHC, including full-length UniProt replacements for
`BoLA-DRB3*001:01` (`Q8MHP0`, replacing the 183-aa IPD entry `BOLA03100` which
lacks 35 residues of exon 3), `BoLA-DRB3*002:01` (`A0A873AHY0`),
`BoLA-DRB3*011:01` (`A0A8T9EEP0`), `BoLA-DRB3*012:01` (`Q9TVC5`),
`DLA-88*501:01` (`A0A6S4Q314`), seven Tasmanian devil (*Sarcophilus harrisii*)
references, and ten gibel carp (*Carassius gibelio*) references.
The little brown bat heavy chain `MyotisLucifugus-B*67:01`
([`XP_006107180.2`](https://www.ncbi.nlm.nih.gov/protein/XP_006107180.2))
is the wild-type sequence reported by [Wang et al.](https://doi.org/10.1038/s42003-024-06292-5).

## Full UniProt protein records

The independently versioned `mhc-proteins` dataset preserves all 55,719
current and historical records from the release-pinned UniProt Vertebrata MHC
candidate query. It is a source-complete record layer, distinct from both the
56,440 representative IMGT/IPD build summarized above and the smaller
signal-peptide benchmark derived from it.

Install the default data version (`uniprot-2026_03-r3`) with:

```bash
mhcseqs data install mhc-proteins
mhcseqs data path mhc-proteins
```

Code releases and data releases are deliberately independent. Pin a data
version in automated work:

```bash
mhcseqs data install mhc-proteins --version uniprot-2026_03-r3
```

See [Python API](python-api.md#full-uniprot-protein-records) for streaming and
eager loading.

### Column provenance

The columns are intentionally separated by provenance:

- `source_*` plus organism, sequence, lineage, name, and gene columns are
  UniProtKB, UniSave, or taxonomy-snapshot facts. An empty source annotation
  means "not annotated," never "biologically absent."
- `inferred_*` columns contain normalized MHC class, chain, type, gene, and
  candidate-disposition decisions derived from source metadata and explicit
  accession curation.
- `parsed_*`, `mature_sequence`, `groove1`, `groove2`, `ig_domain`, `tail`,
  boundary, span, score, and state columns are outputs from the mhcseqs
  sequence parser. Partial parts can remain populated when `parse_ok` is false;
  inspect `parse_status` before treating them as a complete decomposition.

The broad source query deliberately retains contaminants and ambiguous hits so
that the source population is reproducible. `inferred_disposition` is the MHC
identity decision; `parse_ok` only reports whether the structural parser
produced a usable decomposition and is not an independent identity label.
Known non-MHC genes are excluded; insufficient or conflicting identity
evidence stays `retain_unresolved`. The
[r2 release notes](https://github.com/pirl-unc/mhcseqs/blob/main/data/mhc_protein_dataset_uniprot_2026_03-r2.md)
describe the corrected labels. Historical `r1` remains available unchanged.
These full-dataset identity rules are separate from the stored SP benchmark's
selection policy, so they do not silently change benchmark membership or prevent
its offline enrichment.

Revision r3 applies 22 accession-level identity decisions using the r2
generator (mhcseqs 2.6.12 and mhcgnomes 3.41.0). It retains all 55,719 source
records. It assigns the three grouper chains to Class II beta and excludes
the Ly49I receptor and transactivator-like fragment from the MHC population.

### Reproducing the artifact offline

To reproduce the records artifact offline, install the source bundle too:

```bash
mhcseqs data install mhc-proteins --version uniprot-2026_03-r3 --with-sources
python scripts/build_mhc_protein_dataset.py \
  --data-dir ~/.cache/mhcseqs/source-bundles/mhc-proteins/uniprot-2026_03-r3 \
  --label-curation ~/.cache/mhcseqs/source-bundles/mhc-proteins/uniprot-2026_03-r3/sp_ground_truth_label_curation.csv \
  --revision 3
```

The builder publishes records and their manifest together. By default they go
under `<source-root>-generated/mhc-proteins/<data-version>/`, a sibling tree
outside the replaceable source bundle. Custom `--output` and `--manifest-output`
paths must be distinct files in the same dedicated directory outside the source
tree, containing no unrelated files. Source reinstallation therefore cannot
delete generated outputs or their staging directory. Failed builds preserve the previous
pair, and interrupted swaps are recovered on the next access. To reproduce a
release exactly, use its generator and mhcgnomes versions recorded in the
manifest as well as its pinned source bundle.

The release manifest pins source queries, releases, byte counts, SHA-256
digests, model hashes, schema, and output distributions. UniProt-derived data
is redistributed under [CC BY 4.0](https://www.uniprot.org/help/license/) with
attribution to the UniProt Consortium.

## Frozen benchmark regeneration

From a source checkout, run `python -m scripts.regenerate_sp_benchmark` to install the pinned r3 evidence and check all four tables using the current parser. See the [MHC groove whitepaper](whitepaper.md#reproducing-the-cleavage-validation-cohort) for cohort definitions, figures and reproduction instructions.
