# mhcseqs Technical Report

**Package version:** `2.69.0`
**Last updated:** `2026-12-29`
**Repository:** [pirl-unc/mhcseqs](https://github.com/pirl-unc/mhcseqs)

> This document is the living technical report for `mhcseqs`. It tracks the
> current architecture, scientific methods, curated datasets, quality-control
> invariants, and design decisions across releases. The frozen November 2026
> (`v2.41.0`) benchmark snapshot remains preserved unchanged in
> [whitepaper.md](whitepaper.md) and [whitepaper.pdf](whitepaper.pdf).

---

## 1. Scope and Position in the OpenVax Stack

`mhcseqs` is the protein-sequence and structural-domain layer for Major
Histocompatibility Complex (MHC) molecules and their direct docking partners
across jawed vertebrates (Gnathostomata). Within the OpenVax ecosystem:

- [mhcgnomes](https://github.com/pirl-unc/mhcgnomes) handles MHC allele name
  parsing, species provenance, gene classification, and mutant syntax.
- [datacache](https://github.com/openvax/datacache) manages local caching,
  offline enforcement, and checksummed downloads of external datasets.
- `mhcseqs` turns parsed MHC identifiers into curated full-length proteins,
  explicit domain decompositions, unified pan-class IMGT (International
  ImMunoGeneTics information system) groove alignments, four-domain ectodomain
  assemblies, vertebrate beta-2-microglobulin (B2M) chains, and MHC-docking
  coreceptor and innate-receptor ectodomains.

All core sequence decomposition, alignment, B2M lookup, and coreceptor lookup
operations run locally in Python without BLAST, external aligners, or 3D
structure databases.

---

## 2. System Architecture

`mhcseqs` separates upstream catalog construction from fast O(1) runtime
queries and offline reference tables:

```mermaid
flowchart LR
    IMGT["IMGT/HLA & IPD-MHC FASTAs"] --> Pipe["pipeline.py (build)"]
    Cur["Curated overrides (mouse H2, rat RT1, GenBank/UniProt)"] --> Pipe
    Pipe --> FullCSV["mhc-full-seqs.csv (~56.4k reps, 558+ species)"]
    FullCSV --> Cat["catalog.py (AlleleCatalog O(1) index)"]
    B2M["b2m_sequences.csv (288 species)"] --> B2MMod["b2m.py"]
    Cat --> Ecto["ectodomain.py (4-domain assembly)"]
    B2MMod --> Ecto
    Cat --> IMGTMod["imgt.py (5 nested tiers: 46/72/87/100/201)"]
    CorecCSV["coreceptor_sequences.csv (450 entries, 155 species)"] --> CorecMod["coreceptors.py"]
    Cat --> CLI["mhcseqs CLI & Python API"]
    Ecto --> CLI
    B2MMod --> CLI
    CorecMod --> CLI
```

Key architectural choices:

1. **Lazy imports and snappy CLI startup.** Both `mhcseqs.__init__` and
   `mhcseqs.__main__` resolve heavy modules (`pandas`, `biotite`, `mhcgnomes`,
   `datacache`) lazily so `mhcseqs --help` and `argcomplete` shell completion
   run without importing scientific dependencies.
2. **Prebuilt catalog releases plus reproducible local builds.** GitHub
   releases attach prebuilt `mhc-full-seqs.csv` artifacts installed via
   `mhcseqs data install catalog`, while `mhcseqs build` reproduces the full
   index locally from upstream IMGT/HLA and IPD-MHC FASTAs.
3. **Separate data versioning.** The full 55,719-record UniProt Vertebrata
   candidate layer (`mhc-proteins`) is versioned and checksummed independently
   of Python library releases (default `uniprot-2026_03-r3`).
4. **Catalog lookup after name normalization.** Exact rows take priority.
   For a single three-digit field with a leading zero, the resolver also
   checks the two-digit spelling against the MHCgnomes alias table.
   It accepts a more specific target only within the same species, gene
   and group. This lets `Mamu-B*017` use the recorded `Mamu-B*17` alias
   for `Mamu-B*017:01` without assigning a default subtype to other groups.
   The original spelling remains significant for historical reassignments
   such as `Mamu-B*20` to `Mamu-B*068:06`.

---

### Fragment provenance

The raw and representative catalogs retain the source fragment annotation
separately from allele status and groove coverage. A missing annotation stays
blank. The [2.68.1 audit](https://github.com/pirl-unc/mhcseqs/issues/308)
compared bundled records with UniProtKB 2026_04 by accession and exact
protein sequence. It restored explicit fragment annotations for 464 accessions
in the supplemental bundle, four of which are also in the rat RT1 collection.
Existing positive curation was retained when UniProt lacked a flag. A source
may contain a short domain or a truncated splice form without a fragment
annotation. The absence of that flag alone cannot establish full length.

The mouse [Q31124](https://www.uniprot.org/uniprotkb/Q31124/entry) record has
a nonterminal residue at 247. Its named H2-Eb1*u and accession-based entries
both retain the same partial protein. In contrast, the macaque fragment
BAI44723.1 includes all 34 predictor sites. The H2-K*q fragment P14428 lacks
the first two. A longer record must be checked for agreement across the
observed sequence and for independent allele identity before replacing a
representative.

### Reviewed deposit translations

Of the [20 candidates for complete grooves](https://github.com/pirl-unc/mhcseqs/issues/312),
19 come from [IPD-MHC 3.17.0.0](https://github.com/ANHIG/IPDMHC/blob/23598004a4209aca1526a8036bb1ea6d31f718f4/MHC.xml).
For each one, the registry links the nucleotide deposit directly. Its entire
registered cDNA occurs once in the deposited coding sequence. Translating
that sequence through its stop codon reproduces the accessioned protein,
including one exact copy of the registry fragment. The four bovine records
are from *Bos taurus*. GenBank's historical DRB and E labels differ from
some current primate names. IPD supplies the allele names. No additional
alias follows from a shared protein sequence.

The raw catalog preserves the registry records. For a unique representative,
the IPD source, record ID, allele and digest of the original fragment must
match the review. A new registry sequence takes precedence. The full CSV
retains the registry and nucleotide accessions alongside the GenBank protein
accession. The parser recomputes the mature boundary and all domains.
All 19 now cover both IMGT boundaries with every previously observed residue
in its original column. Four BoLA-DQB chains gain 13 projected positions in
total. Patr-DOB gains one. Both `Mane-DRB*W002:01` and `Mane-DRB*W002:02`
retain the internal deletion at projected beta-chain position 14 and
therefore cover 18 of 19 sites. A projection alone does not establish
model support.

The remaining candidate, mouse H2-Q4, already has a separate full record.
[Q8HWB2](https://www.uniprot.org/uniprotkb/Q8HWB2/entry) matches the
354-residue product of [NM_001143689.1](https://www.ncbi.nlm.nih.gov/nuccore/NM_001143689.1).
Q0WXH7 retains its own 171-residue sequence.

### Mouse H2-K1 by strain

The [FVB/NJ gene model](https://www.informatics.jax.org/sequence/ENSMUSG00205047450)
on FVB_NJ_v3 yields ENSMUSP00205064455.1 from ENSMUST00205100924.1.
The 368-residue protein contains [AAH54430.1](https://www.ncbi.nlm.nih.gov/nuccore/BC054430.1)
at residues 18–368 and matches the catalog's P03991 protein for `H2-K*w28`.
The [original study](https://pubmed.ncbi.nlm.nih.gov/3838967/) compared
closely related q and w28 genes. Protein identity does not establish
haplotype identity.

[M14827.1](https://www.informatics.jax.org/sequence/M14827) identifies q
without a strain. Its translation P14428 aligns at residues 41–368 with
one difference. The historical codon TTG encodes L at fragment residue 14.
FVB/NJ has TTC encoding F at residue 54, independently supported by BC054430.1.
The catalog keeps the historical lookup and exposes the strain-specific
translation by Ensembl accession. See [the source review](https://github.com/pirl-unc/mhcseqs/issues/311).

The same review identified a spurious terminal arginine in H2-Q7*b.
[P14429](https://www.uniprot.org/uniprotkb/P14429/entry) and the
[X03210 translation](https://www.ebi.ac.uk/ena/browser/view/X03210) both
end at residue 334. The named and gene records now agree. By contrast,
the [FVB/NJ H2-K1 model](https://www.informatics.jax.org/sequence/ENSMUSG00205047450)
agrees with Q7TN03 but differs from P14428 at one overlapping residue.
Both original sources remain available pending [strain-specific review](https://github.com/pirl-unc/mhcseqs/issues/311).

## 3. Structural Domain Decomposition

`mhcseqs.domain_parsing` decomposes any MHC heavy chain or Class II chain into
a typed domain grammar using conserved immunoglobulin-fold (Ig-fold) disulfide
cysteine pairs, signal-peptide cleavage scoring, hydrophobic transmembrane
detection, and groove length constraints (detailed in [parsing.md](parsing.md)):

- **MHC Class I heavy chain:**
  `signal_peptide|g_alpha1|g_alpha2|c1_alpha3|tail_linker|transmembrane|cytoplasmic_tail`
- **MHC Class II alpha chain:**
  `signal_peptide|g_alpha1|c1_alpha2|tail_linker|transmembrane|cytoplasmic_tail`
- **MHC Class II beta chain:**
  `signal_peptide|g_beta1|c1_beta2|tail_linker|transmembrane|cytoplasmic_tail`

On the IMGT/HLA and IPD-MHC build (~56,440 two-field representatives across
558+ species), the alignment-free parser achieves a 99.3% groove parse rate.
Every row records an explicit `groove_status`, `anchor_type`, and
`groove_flags` so partial fragments (for example exon-2/3-only submissions) are
never silently confused with complete sequences.

Signal-peptide cleavage validation against the frozen Swiss-Prot / UniProt
experimental cohort (`uniprot-2026_03-r3`) is preserved in
[whitepaper.md](whitepaper.md) and remains reproducible offline via
`python -m scripts.regenerate_sp_benchmark`.

---

## 4. Pan-Class IMGT Groove Alignment

`mhcseqs.imgt` aligns individual groove domains (`G-ALPHA1`, `G-ALPHA2`,
`G-ALPHA`, `G-BETA`) and complete grooves to IMGT G-DOMAIN coordinates using
multi-clade position-specific scoring matrices (PSSMs) and structural
loop-aware gap penalties (detailed in
[pan-class-alignment.md](pan-class-alignment.md)).

A single alignment call (`align_groove_to_imgt`) yields four synchronized
representations:

1. **Lossless A3M and token sequence** (`a3m_seq`, `residues`), preserving
   internal insertions, N/C-terminal overhangs, and explicit terminal
   truncations (`n_term_missing`, `c_term_missing`).
2. **Class-specific fixed frames** (`fixed_seq`): 204 slots for Class I and 192
   slots for Class II, using a 22-token alphabet that distinguishes structural
   deletions (`'-'`) from missing/truncated residues (`'X'`).
3. **Unified 201-slot all-species peptide-presenting pan-class 3D-homologous frame** (`pan_class_fixed_seq`):
   103 `HALF1` slots (`G-ALPHA1` / `G-ALPHA`) plus 98 `HALF2` slots
   (`G-ALPHA2` / `G-BETA`) aligned across both MHC classes. In `v2.59.0`–`v2.62.0`,
   both Class I and Class II PSSM profiles were retrained strictly on
   peptide-presenting MHC families (excluding `DMA`/`DMB`/`DOA`/`DOB` chaperones
   and non-peptide-binding MHC-like proteins) with BLOSUM62-floored log-odds
   (`beta=12.0`, mismatch floor `-4.0`), `gap_ext=-1.5`, rigid strand/helix
   gap-open penalties (`-18.0`, tightened to `-24.0`/`-26.0` inside rigid
   α1/α2 helices so teleost `DAA`/`DDA`/`DXA` 2–3 aa insertions land cleanly in
   `54A–54C` and passerine songbird kinks land cleanly in `61B`), and the
   ancestral `G-ALPHA` AB-turn (`15 -> 16–19`, matching chicken `Gaga-BLA`
   `GPDK` in PDB `6KVM`). In `v2.61.0`–`v2.62.0`, all 14 groove-facing
   multi-species vertebrate and MS immunopeptidomics hitlist insertion slots
   (`7A–7C`, `51A–51E` including `Ptal` `MDL`, `Myotis` `MQQPW` PDB `8HSM`,
   `Rhinolophus` `MEGPW`, `54A–54C` including Tasmanian devil `Saha-UA` `VKD`,
   pig `SLA-3*07` `EGQ`, and teleost `DAA`/`DDA`/`UBA`, `61B–61C` including
   `Xela-UAA` `EV` PDB `6A2B`, and `65A` canine `DLA-88*508:01` `L155` PDB
   `5F1I`) were promoted into `groove_core` through `groove` (with underside
   `HALF2:13A–13C` and avian `HALF1:16–19` in full `groove`), achieving zero
   overflow across all 39 crystallographic and reference vertebrate controls
   spanning 14 species while preserving ultra-long tails and non-peptide-binders
   losslessly in `insertions`, `pan_class_insertion_counts`, and `a3m_seq`.
4. **Unified categorical `Region` × `Scope` registry (`mhcseqs.pseudosequences`)**:
   five strictly nested groove regions (`Region.POCKET`, `Region.GROOVE_CORE`,
   `Region.BINDING_GROOVE`, `Region.GROOVE_SURFACE`, `Region.GROOVE`, plus
   `Region.ECTODOMAIN` and `Region.CHAIN` for catalog alignment) separated by
   `>= 12` columns across three `Scope` values (`Scope.PAN_CLASS`,
   `Scope.CLASS_I`, `Scope.CLASS_II`), with exact `pan_class == class_i ∪ class_ii`
   for every groove region, accessed via `list_pseudoseqs()`,
   `get_pseudoseq()`, `pseudoseq()`, `pseudoseqs()`, `pseudoseqs_dataframe()`
   (single-pass DataFrame with full allele metadata, semicolon-delimited
   `aliases` from `allele_aliases()`, all five groove regions, and applicable
   `PseudoseqBaseline` baselines), `align_catalog(region=..., scope=...)`, and
   `mhcseqs pseudoseq` / `mhcseqs align`:
   - `pocket`: **46** pan-class (`NetMHCpan-34` ∪ `NetMHCIIpan-34`), **34** Class I (`NetMHCpan-34`), **34** Class II (`NetMHCIIpan-34`).
   - `groove_core`: **72** pan-class / **69** Class I / **65** Class II (all-species strict superset of NetMHCpan, MHCflurry-37g/39, NetMHCIIpan, Class II P9/P1 floor/flank `β37/38/57–60/82/87`, conserved H-bond rim, and all 14 groove-facing vertebrate/hitlist indels `7A–7C`, `51A–51E`, `54A–54C`, `61B–61C`, `65A`).
   - `binding_groove`: **87** pan-class / **84** Class I / **77** Class II (complete all-species peptide-binding groove interior: full upward β-sheet floor + inner α-helix walls, A/F-caps, and all 14 groove-facing indels).
   - `groove_surface`: **100** pan-class / **97** Class I / **90** Class II (complete all-species peptide + TCR/KIR-facing groove surface).
   - `groove`: **201** pan-class / **196** Class I / **185** Class II full all-species peptide-presenting G-DOMAIN (including underside `HALF2:13A–13C` and avian Class II `HALF1:16–19`).
5. **Published single-class baselines**: `netmhcpan` (34, `class_i`),
   `netmhciipan` (34, `class_ii`), `mhcflurry_37_groove` (36, `class_i`,
   groove subset omitting α3 pos 199), and `mhcflurry_39` (39, `class_i`).

#### Structural controls for the 34-position baselines

Offline tests trace each observed residue through the IMGT alignment and
measure its minimum heavy-atom distance to chain C in
[2GTW](https://www.rcsb.org/structure/2GTW), [1S9V](https://www.rcsb.org/structure/1S9V),
[1JK8](https://www.rcsb.org/structure/1JK8) and [4P2R](https://www.rcsb.org/structure/4P2R).
Individual structures sample different contacts. For example, in 2GTW Tyr84
is 2.72 Å from the peptide while Tyr118 is 7.74 Å away.

In DQ2.5 (1S9V), author Arg52 contacts the peptide at 3.09 Å. After fitting
alpha-chain backbone atoms N, Cα and C at 11–43 and 60–78 to DQ8 (1JK8),
its Cα lies 4.71 Å from DQ8 Arg52 and 1.14 Å from Arg53. Both DQ8
arginines contact the peptide. The fit supports retaining the structural
assignment to DRA 53, even though the NetMHCIIpan table uses DRA 52.

For mouse I-Eᵏ the curated beta source is now [Q31163](https://www.uniprot.org/uniprotkb/Q31163/entry).
The previous P18468 derives from [NOD X52641](https://www.ncbi.nlm.nih.gov/nuccore/X52641).
The corrected sequence agrees with 4P2R chain B over observed residues 3–93.
Refresh older installed catalogs to pick up the change. See [#296](https://github.com/pirl-unc/mhcseqs/issues/296).

#### Sequence extraction for NetMHCpan 4.2c and NetMHCIIpan 4.3e

`netmhc_pseudoseq()` resolves catalog chains and calls `netmhc_chain()`
on their mature sequences. It uses the published baseline columns from
the structural registry with independent local protein alignments in Biotite.
References below are IPD-IMGT/HLA records from the 2.63.1 catalog.
The matrix and affine gap costs reproduce the companion extractor settings.

| Chain | Reference | Region | Matrix | Open / extend |
| --- | --- | --- | --- | --- |
| Class I | HLA33179 B*07:02 | whole precursor, positions offset by 24 | BLOSUM50 | 11 / 1 |
| Class II alpha | HLA00662 DRA*01:01 | mature 1–181 | BLOSUM30 | 14 / 1 |
| Class II beta | HLA00664 DRB1*01:01 | mature 1–237 | BLOSUM30 | 14 / 1 |

Both proteins are reversed before alignment so traceback resolves ties from
the N terminus. The result is projected back into the original reference
order. An aligned gap gives `-` and an unaligned end gives `X`. The export
maps both to `X` and concatenates Class II alpha (15) then beta (19).
Flanking residues matter. With DQB1*02:01, DQA1*05:01, *05:100 and *05:105
share a structural 34-mer but project to RX, RC and CR at columns 6–7.
Rewriting gaps on the structural 34-mer cannot recover this information.

The [reference audit](https://github.com/pirl-unc/mhcseqs/issues/298)
distinguishes extraction on the same protein from agreement with historical
named tables. A fresh extraction can lose a previous table match, even
when both alignment implementations agree. No predictor binary, licensed
table, alias override or score calibration is used by this API.

#### Completeness and rodent pairing

A successful domain parse can include terminal truncation. For example,
H2-K*q (P14428) has status `ok`, but its structural alignment lacks the
first 19 positions. The catalog now checks the expected IMGT groove
domains for both terminal boundaries and unknown residues. It allows internal
deletions, including the DQ2.5 gap. A complete groove does not certify
full-length coverage of the signal peptide, stalk or tail.

`resolve_netmhc()` reports chain records, parser status and functionality
alongside one-based missing and deleted predictor positions. The optional
`require_complete=True` check requires functional source chains, complete
groove coverage and 34 observed amino acids together. The audit retains
partial projections with separate flags. The ordinary export preserves
the alignment convention of the predictor.

Mouse H2-EB and rat RT1-Db1 are paired only with a functional E-alpha or
RT1-Da record of the same haplotype, using the gene and haplotype parsed
by [mhcgnomes](https://github.com/pirl-unc/mhcgnomes). The method avoids
a species-wide default. Rat RT1-D alpha and beta sequences are recorded
by haplotype in [PMID 15517241](https://pubmed.ncbi.nlm.nih.gov/15517241/).
The mouse b and s haplotypes have an E-alpha deletion, and other defects
also prevent native I-E expression ([Mathis et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC393355/),
[PMID 7495754](https://pubmed.ncbi.nlm.nih.gov/7495754/)).
A beta chain can remain in the catalog even when native pairing fails.
An explicit experimental pair is resolved as supplied.

#### Audit of named rows

`audit_netmhc()` compares a local table with both variants derived from
the same catalog records. The ID remains the key even when several labels
resolve to the same molecule. The report includes the normalized query,
representative alleles, source accessions and SHA-256 of each mature input
in chain order. The raw local projection keeps aligned deletions distinct
from clipped ends. Changes run from the reference to the structural or
exported string, with one-based indices. For example, `6R>-,7X>R` denotes
a shift of the arginine from column six to seven. An unresolved query has
an explicit error and contributes to neither comparison denominator.

The following counts use mhcgnomes 3.107.3 and the 2.68.0 catalog
changes applied to the 2.67.0 release. Each column counts IDs matching
the named row by the indicated method.

| Table | Both | Structural only | Extraction only | Neither | Unresolved |
| --- | ---: | ---: | ---: | ---: | ---: |
| NetMHCpan 4.2c | 12,859 | 2 | 6 | 17 | 113 |
| NetMHCIIpan 4.3e | 7,521 | 115 | 3,403 | 6 | 3 |

The [117 structural-only matches](https://github.com/pirl-unc/mhcseqs/issues/300)
involve 11 distinct chains. The installed extractor also changes those
rows on the same proteins. The [23 persistent differences](https://github.com/pirl-unc/mhcseqs/issues/298)
include historical labels, sequence revisions and incomplete records.
These categories describe observed agreement. Recovering the original
input for a named row requires independent accession evidence.

#### Historical names and protein provenance

Of the [353 previously unresolved IDs](https://github.com/pirl-unc/mhcseqs/issues/298#issuecomment-8165196986),
237 now match both projections. The other 23,692 previously resolved IDs
retain the same source accessions, mature protein hashes and projections.
Lookups use the original label before comparing any amino acids.

* **223 registry identities.** [mhcgnomes 3.107.3](https://github.com/pirl-unc/mhcgnomes/pull/390)
  and existing catalog aliases resolve 209 names when the parser receives
  the original spelling. The remaining 14 use exact 4.2c spellings in
  `resolve_netmhc`. Six HLA names omit an expression suffix. The original
  HLA15827 sequence was resubmitted as HLA28002, A*03:395, according to the
  [deletion log](https://github.com/ANHIG/IMGTHLA/blob/b2055ea33ef464781b9e8ecab20b275b6704f878/Deleted_alleles.txt).
  Six Mamu-AG names retain the same EMBL accessions U84783–U84789 across
  IPD-MHC releases. Patr-A23:01 traces to NHP01096. The audit reports
  the accession of the chosen two-field representative, which can differ
  from the original submission.
* **Two equivalent proteins.** BAK86298.1 and BAL45197.1 match the entire
  products of SLA-2*11:04 and SLA-3*05:02. The predictor lookup verifies
  the full protein digest for each. Their provisional labels remain
  outside the registry alias list.
* **11 additional deposits.** [Source records and exclusions](https://github.com/pirl-unc/mhcseqs/issues/305)
  cover eight porcine proteins, two bovine proteins and one macaque
  fragment. Their identifiers use UniProt or GenBank accessions.
  Provisional names are fallback queries. BoLA-T5 is from Bos indicus
  and BoLA-T7 from a Bos indicus × Bos taurus hybrid. BAI44723.1 covers
  all predictor positions despite its partial length of 215 residues.
* **One conflicting registry translation.** The raw catalog retains the
  137-residue protein field from [IPD-MHC 3.17.0.0, NHP01927](https://github.com/ANHIG/IPDMHC/blob/23598004a4209aca1526a8036bb1ea6d31f718f4/MHC.xml).
  Its sequence follows the cDNA starting two bases into the coding region.
  Only that source, accession, allele and protein digest select the
  365-residue cDNA translation for Mamu-A3*13:08. The representative
  records `source=ipd_mhc_cdna` and `protein_seq_selection=curated_cdna_translation`.
  [EF112555.1](https://www.ebi.ac.uk/ena/browser/view/EF112555) and
  [LR723102.1](https://www.ebi.ac.uk/ena/browser/view/LR723102) each verify
  residues 26–298. The ends are inferred from the cDNA. Expression remains
  unverified. See [the source comparison](https://github.com/pirl-unc/mhcseqs/issues/306).

The remaining 116 labels comprise 45 null-only records excluded by catalog
policy, 37 underspecified names, nine shortened names, four reused labels,
two conflicting submissions and 19 without a verified source in the
archives searched. For a reused label such as `Mamu-A2:0505`, request an
explicit current name such as `Mamu-A2*05:05` or an accession. The two
conflicts (`SLA-1-HB02` and `Mamu-A1:11301`) remain unresolved.

### 4.1 Pan-class IMGT C-DOMAIN stalk and 401-slot ectodomain alignment

Starting in `v2.53.0`, `mhcseqs.imgt_c_domain` aligns all four immunoglobulin
C1-set stalk domains (`B2M`, `C-ALPHA2`, `C-ALPHA3`, `C-BETA2`) onto a unified
100-slot IMGT C-LIKE-DOMAIN frame (Lefranc et al., *Dev Comp Immunol*
2005;29:185–203, PMID `15572068`), verified via 4-way 3D Kabsch superposition
of PDB `1HHK` (`alpha3`, `B2M`) against `1DLH` (`alpha2`, `beta2`), `1JK8`, and
`3LQZ` (1.38–1.57 Å core Cα RMSD across 85–86 residues):

- **`B2M_ALPHA2` (100 slots):** aligns Class I `B2M` directly onto Class II
  `C-ALPHA2` (with `B2M`'s 1-aa shorter CD-strand encoded as `'-'` at `45.5`).
- **`ALPHA3_BETA2` (100 slots):** aligns Class I `C-ALPHA3` directly onto Class
  II `C-BETA2` (with `C-ALPHA3`'s 2-aa shorter AB-turn encoded as `'-'` at
  `15–16`), aligning five shared atomic coreceptor contact positions
  (`77, 78, 79, 80, 93`, verified on `1AKJ` CD8 and `3T0E` CD4) column-for-column.
- **`IMGT_PAN_CLASS_ECTODOMAIN_SLOTS` (401 slots):** concatenates the 201-slot
  all-species peptide-presenting pan-class groove (`HALF1` + `HALF2`) with the 200-slot pan-class stalk
  (`B2M_ALPHA2` + `ALPHA3_BETA2`), audited across 31,152 functional vertebrate
  stalk domains (100.00% `C23`+`C104` on all 288 curated B2Ms and all intact
  classical IMGT/HLA and IPD-MHC stalk domains).

---

## 5. Four-Domain Ectodomain Resolution and B2M Curation

Structure-prediction, docking, and TCR/coreceptor models often need the full
soluble MHC ectodomain rather than only the peptide-binding groove. Starting in
`v2.50.0`, `mhcseqs.ectodomain` and `mhcseqs.b2m` provide a uniform four-domain
representation `(groove1, groove2, stalk1, stalk2)`:

| MHC class | `groove1` | `groove2` | `stalk1` | `stalk2` |
|---|---|---|---|---|
| Class I | alpha1 | alpha2 | alpha3 (`ig_domain`) | mature B2M |
| Class II | alpha1 | beta1 | alpha2 (`ig_domain`) | beta2 (`ig_domain`) |

### 5.1 Transparent stalk completion and chimeric overrides

Real-world MHC corpora contain three recurring edge cases for `stalk1`/`stalk2`:

1. **Inline groove mutants** (for example `HLA-B*08:01 E76C` or
   `HLA-A*02:01 K66A mutant`), where point mutations modify the groove while
   inheriting the wild-type Ig stalk.
2. **Exon-2/3-only IPD-MHC submissions** (such as partial cattle `BoLA-1` or
   dog `DLA-88` alleles), where the groove is sequenced but exon 4 (`alpha3`) or
   exon 3 (`beta2`) is absent.
3. **Humanized transgenic chimeras** (such as AAD mice carrying `HLA-A*02:01`
   alpha1/alpha2 fused to mouse `H2-D*d` alpha3 and paired with mouse B2M).

`resolve_ectodomain` keeps strict exact matching as the default
(`stalk_fallback=False`) and provides an opt-in fallback chain
`exact -> wt_parent -> gene_consensus -> species_consensus`, plus explicit
`stalk1`, `stalk2`, and `b2m_species` override parameters. Every resolved
`EctodomainRecord` exposes `stalk_source`, `stalk1_source`, `stalk2_source`,
`stalk1_allele`, and `stalk2_allele` so downstream pipelines can filter or
stratify by provenance.

Where full-length UniProt sequences exist for broken or truncated IPD-MHC
entries, `mhcseqs` fixes the catalog directly rather than relying on fallback.
In `v2.50.0`, `curated_genbank_sequences.csv` replaced the 183-aa IPD
`BOLA03100` entry for `BoLA-DRB3*001:01` (which had a 35-aa deletion in exon 3)
with full-length UniProt `Q8MHP0`, alongside full-length UniProt entries for
`BoLA-DRB3*002:01` (`A0A873AHY0`), `BoLA-DRB3*011:01` (`A0A8T9EEP0`),
`BoLA-DRB3*012:01` (`Q9TVC5`), and `DLA-88*501:01` (`A0A6S4Q314`). In `v2.55.0`,
it was expanded with full-length marsupial *Sarcophilus harrisii* Class I loci
(`Saha-UA*35:01`, `Saha-UB*90:01`, `Saha-UC*01:01`, `Saha-UC*27:01`,
`Saha-UD*32:01`, `Saha-UK`, `Saha-UM` from `mSarHar1.11` and GenBank) and
full-length teleost *Carassius gibelio* Class II loci (`Cagi-DDA/DDB`,
`Cagi-DFA/DFB`, `Cagi-DAA/DAB`, `Cagi-DEA/DGB`, `Cagi-DHA/DHB` from RefSeq
`GCF_023724105.1`; PMID `41459947`).

The little brown bat allele `MyotisLucifugus-B*67:01` (`Mylu-B*67:01`) uses
[RefSeq XP_006107180.2](https://www.ncbi.nlm.nih.gov/protein/XP_006107180.2).
Residues 25–304 match [PDB 8HSM chain A](https://www.rcsb.org/structure/8HSM)
exactly. The wild-type alpha1 domain retains MQQPW at mature positions 52–56.
[Wang et al.](https://doi.org/10.1038/s42003-024-06292-5) also measured a
deletion construct, so the allele name alone cannot distinguish the two arms.
The default four-domain assembly uses *Myotis lucifugus* B2M. Pass
`b2m_species="Pteropus alecto"` for the experimental partner
([XP_006920478.1](https://www.ncbi.nlm.nih.gov/protein/XP_006920478.1), 8HSM chain B).

### 5.2 Vertebrate B2M reference table (`b2m_sequences.csv`)

`b2m_sequences.csv` curates **288 vertebrate B2M sequences** verified against
UniProtKB `2026_04` and NCBI RefSeq with explicit signal-peptide cleavage
coordinates and evidence codes (`ECO:0000269` experimental vs `ECO:0000256`
SignalP / `ECO:0000250` RefSeq). Coverage spans all nine `species_category`
buckets: 1 human, 9 non-human primates, 2 murine, 5 ungulates, 3 carnivores, 16
other mammals (including marsupial *Sarcophilus harrisii*), 160 birds, 69 fish
(including gibel carp *Carassius gibelio*, zebrafish, Atlantic cod, Atlantic
salmon, nurse shark, cloudy catshark, sandbar shark, clearnose skate, and
elephant shark), and 23 reptiles and amphibians.

`normalize_b2m_species` resolves genus-level IPD-MHC labels (`Sus sp.` -> `Sus
scrofa`, `Bos sp.` -> `Bos taurus`, `Canis sp.` -> `Canis lupus familiaris`),
UniProt parenthetical strings (`Mus musculus (Mouse)`), `mhcgnomes` MHC
prefixes (`HLA`, `H2`, `BoLA`, `SLA`, `DLA`, `Mamu`, `Gaga`), and common names.
An optional `allow_genus_fallback` bridges congeners when the exact species has
no sequenced B2M (for example `Scyliorhinus canicula` -> `Scyliorhinus
torazame`).

---

## 6. MHC-Docking Coreceptors and Innate Receptors

`mhcseqs.coreceptors` and `coreceptor_sequences.csv` cover 13 MHC-docking
receptor genes across **450 UniProt entries and 155 jawed-vertebrate species**.

- **Adaptive T-cell coreceptors (Type I transmembrane, mature N-terminus to TM
  start):** `CD8A` (111), `CD8B` (73), `CD4` (97), `LAG3` (90).
- **NK C-type lectin-like heterodimers (Type II transmembrane, TM end to
  C-terminus):** `KLRD1`/`CD94` (49), `KLRC1`/`NKG2A` (10), `KLRC2`/`NKG2C`
  (10).
- **Primate Ig-superfamily MHC-I receptors (Type I transmembrane):**
  `LILRB1`/`ILT2` (3), `KIR3DL1` (2), `KIR3DS1` (2), and one human entry
  each for `KIR2DL2`, `KIR2DL3`, and `KIR2DS2`.

For the human two-domain killer cell immunoglobulin-like receptors (KIR),
the table uses residues 22–245 of the reviewed UniProt sequences
[`KIR2DL2` (P43627)](https://www.uniprot.org/uniprotkb/P43627/entry),
[`KIR2DL3` (P43628)](https://www.uniprot.org/uniprotkb/P43628/entry), and
[`KIR2DS2` (P43631)](https://www.uniprot.org/uniprotkb/P43631/entry).
These are distinct gene-level references for HLA-C studies. A receptor
name alone does not identify an assay-specific variant.

`resolve_coreceptor` resolves single chains and canonical dimers (`CD8ab`,
`CD8aa`, `NKG2A_CD94`, `NKG2C_CD94`) from combined category labels
(`human_CD8ab`, `shark_CD8`, `human_NKG2A_CD94`) or explicit `(receptor,
species)` arguments.

### 6.1 Sequence curation, alignment audit, and motif invariants

Automated UniProt/Ensembl gene-symbol transfers (such as ARBA rules) can assign
paralogous or unrelated receptors to canonical gene names. Every entry in
`coreceptor_sequences.csv` was therefore audited with three orthogonal checks:

1. **Topology and boundary verification:** Type I ectodomains span from signal
   cleavage (`SIGNAL` feature) to transmembrane onset (`TRANSMEM` start minus
   1); Type II ectodomains span from transmembrane exit (`TRANSMEM` end plus 1)
   to C-terminus. Entries with ambiguous `X` residues or incomplete fragments
   are excluded.
2. **All-vs-all BLOSUM62 nearest-neighbor and cross-receptor specificity audit:**
   Every curated ectodomain is aligned against all other entries to verify that
   its closest homolog belongs to the same receptor family at a score consistent
   with true orthologs.
3. **Receptor-specific signaling and structural invariants (enforced in CI by
   `test_coreceptor_immunological_topology_and_motif_invariants`):**
   - `KLRD1` (CD94): short cytoplasmic + TM N-terminal stem (`ectodomain_start <= 50`).
   - `KLRC1` (inhibitory NKG2A): carries a cytoplasmic ITIM motif (`[IVLS]xYxx[LVI]`).
   - `KLRC2` (activating NKG2C): lacks an inhibitory ITIM and carries a basic
     `K`/`R` residue in its transmembrane helix for DAP12 pairing.
   - Inhibitory `KIR2DL2`, `KIR2DL3`, and `KIR3DL1` have at least 70 residues
     after the ectodomain. Activating `KIR2DS2` and `KIR3DS1` have at most 75.

During the `v2.51.0` audit, these checks caught and resolved five upstream
UniProt/Ensembl annotation errors:

| Accession | Species | Upstream label | Audit finding | Resolution |
|---|---|---|---|---|
| `A0A3B1JAR1` | *Astyanax mexicanus* | `CD8A` | ARBA false positive (BLOSUM62 NN 0.79, no Lck motif) | Replaced with verified `W5KH36` |
| `A0A5A9NQP7` | *Triplophysa tibetana* | `CD8A` | ARBA false positive aligning closer to `CD8B` | Removed; added verified `CD8B` `A0A5A9PFZ9` |
| `A0A1U7R460` | *Mesocricetus auratus* | `KLRD1` | Misannotated Dectin-1 (`CLEC7A`, ectodomain start 67) | Replaced with verified `A0A3Q0CAN5` |
| `A0A6I8MXY5` | *Ornithorhynchus anatinus* | `KLRD1` | Divergent 240-aa monotreme NKC lectin (start 72) | Removed (no canonical monotreme CD94) |
| `A0A8I4A2X0` | *Callithrix jacchus* | `KLRC2` | Ensembl swap carrying dual NKG2A ITIMs (`VIYSDL`, `ITYAEL`) | Re-filed as `KLRC1`; added `A0ACM8QCC1` as `KLRC2` |

### 6.2 Opt-in taxonomic fallback and lineage-restricted orthology guardrails

Across the ~56.4k MHC catalog rows, the 155 curated species provide 75.4% exact
species-level coreceptor coverage. For uncurated species, `resolve_coreceptor`
offers opt-in `fallback="genus"` and `fallback="clade"` (achieving 100.0%
catalog `CD8ab` coverage under clade fallback) while recording exact per-chain
provenance (`match_source`, `chain_match_sources`, `queried_species`).

To avoid inventing biologically absent receptors, fallback enforces three
primary-literature orthology guardrails:

1. **Gadiformes `CD4` loss:** Atlantic cod (*Gadus morhua*), haddock
   (*Melanogrammus aeglefinus*), and allied gadiform genera lost `CD4` and MHC
   Class II (Star et al., *Nature* 2011; Malmstrom et al., *Nature Genetics*
   2016). `CD4` fallback is forbidden for Gadiformes.
2. **Curated KIR and `LILRB1` receptors:** Clade fallback is
   restricted to primates (`human`, `nhp`).
3. **Eutherian-mammal-restricted `CD94`/`NKG2A`/`NKG2C` (`KLRD1`/`KLRC1`/`KLRC2`):**
   Clade fallback is restricted to placental mammals, excluding non-mammals as
   well as monotremes and marsupials (Belov et al., *Immunogenetics* 2007; Wong
   et al., *BMC Genomics* 2009).

---

## 7. Verification and Release Discipline

Every release is gated by:

- `./lint.sh` (`ruff check`, `ruff format --check`, and `ty check --error-on-warning`),
- `./test.sh` (885+ unit and biological-invariant tests across Python 3.11–3.14),
- `mkdocs build --strict` documentation validation,
- automated GitHub release publishing of version-matched catalog CSVs and
  checksums (`.github/workflows/auto-release.yml`), and
- PyPI publication via `./deploy.sh`.

Overlapping builds publish each tagged catalog with its assets attached.
A separate serialized job selects the highest numeric stable version with
all seven assets uploaded. This keeps the default download independent of
build completion order. An incomplete release fails its own promotion check.
