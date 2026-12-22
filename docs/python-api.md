# Python API

This page covers the functions mhcseqs exports: looking up one allele and
reading its `AlleleRecord`, loading the whole build as a table, the allele and
species helpers, streaming the `mhc-proteins` records, and which module each
lower-level function lives in.

## Look up one allele

```python
import mhcseqs

# Install the prebuilt release catalog (seconds) — or mhcseqs.build() locally
paths = mhcseqs.install_catalog()  # CatalogPaths dataclass

# Look up any allele -> AlleleRecord with everything (backed by cached O(1) index)
r = mhcseqs.lookup("HLA-A*02:01")
r.allele            # "HLA-A*02:01" (two-field canonical)
r.full_allele       # "HLA-A*02:01:01:100" (full resolution)
r.sequence          # full protein (with signal peptide)
r.mature_sequence   # signal peptide removed (computed property)
r.mature_start      # signal peptide length (24 for HLA-A*02:01)
r.groove1           # α1 domain
r.groove2           # α2 domain
r.ig_domain         # α3 Ig-fold
r.tail              # TM + cytoplasmic
r.domains           # typed domain spans
r.domain_architecture
r.domain_spans
r.species_category  # "human"

# Apply mutations (explicit IEDB-style list, inline mhcgnomes mutant syntax, or bare token)
m = mhcseqs.lookup("HLA-A*02:01", mutations=["K66A", "D77S"])
m2 = mhcseqs.lookup("HLA-A*02:01 K66A mutant")
m3 = mhcseqs.lookup("HLA-B*08:01 E76C")
```

`r.allele` and `r.full_allele` carry canonical source-attested `mhcgnomes`
prefixes (`HLA-A*02:01`, `H2-K*b`, `BoLA-1*007:01`, `Gaga-BF2*21:01`) and fall
back to full binomials only for species without an attested MHC prefix. See
[datasets and columns](data.md#species-prefixes).

## Fast cached catalog index

```python
import mhcseqs

# Cached in memory by (path, mtime, size); pass auto_install=True to fetch if absent
catalog = mhcseqs.load_catalog()

# O(1) lookup supporting canonical names, aliases, genus bridging, AccessionedAllele, and source_id
entry = catalog.get("FLA-E*003:01")  # CatalogEntry (pre-parsed groove1/groove2, no recompute)
hits = catalog.lookup_many(["HLA-A*02:01", "FLA-E*003:01", "B3F369"])
c1_complete = catalog.filter(mhc_class="I", functional_only=True, complete_only=True)

# Class II Pair resolution & pseudosequence extraction
alpha_entry, beta_entry = catalog.resolve_pair("HLA-DQA1*01:02/DQB1*06:02")
dr_alpha, dr_beta = catalog.resolve_pair("HLA-DRB1*01:01")  # pairs with HLA-DRA*01:01
bl_alpha, bl_beta = catalog.resolve_pair("Gaga-BLB1*02:01")  # pairs with Gaga-BLA
mut_a, mut_b = catalog.resolve_pair("HLA-DRA*01:01/DRB1*01:01 C30S mutant")

# Categorical Region + Scope enums for pseudosequence lookup and catalog alignment
from mhcseqs import PseudoseqBaseline, Region, Scope

mhcseqs.list_pseudoseqs(scope=Scope.PAN_CLASS)                            # pocket (46), groove_core (72), binding_groove (87), groove_surface (100), groove (201)
catalog.pseudoseq("HLA-A*02:01", Region.BINDING_GROOVE)                   # 87-aa pan-class binding groove
catalog.pseudoseq("HLA-DRB1*04:01", Region.BINDING_GROOVE, scope=Scope.CLASS_II)  # 77-aa Class II binding groove
catalog.pseudoseq("HLA-A*02:01", PseudoseqBaseline.MHCFLURRY_39)          # 39-aa MHCflurry Class I baseline
catalog.pseudoseqs(["HLA-A*02:01", "HLA-DRA*01:01/DRB1*04:01"], Region.GROOVE_CORE)  # 72 aa each

# One-call DataFrame: aligns each unique groove once and emits metadata, aliases, all 5 regions, and baselines
df_ps = catalog.pseudoseqs_dataframe(["HLA-A*02:01", "Mamu-A*01", "HLA-DQ2.5", "HLA-B*08:01 E76C"])
df_catalog_ps = mhcseqs.pseudoseqs_dataframe(scope=Scope.CLASS_II, functional_only=True)

# As a DataFrame or list of dicts
df = mhcseqs.load_sequences_dataframe()
rows = mhcseqs.load_sequences_dict()
```

## Four-domain MHC ectodomain resolution

`resolve_ectodomain` (top-level or on `AlleleCatalog`) maps both MHC Class I
and MHC Class II molecules to a uniform four-domain `EctodomainRecord`:
`(groove1, groove2, stalk1, stalk2)` corresponding to `(alpha1, alpha2, alpha3,
mature B2M)` for Class I and `(alpha1, beta1, alpha2, beta2)` for Class II.

```python
import mhcseqs

catalog = mhcseqs.load_catalog()

# Class I heavy chain + species-matched mature B2M
ecto = catalog.resolve_ectodomain("HLA-A*02:01")
ecto.as_tuple          # (groove1, groove2, stalk1, stalk2)
ecto.stalk_source      # "exact"
ecto.is_complete       # True

# Class II heterodimer (DRB auto-pairs with DRA*01:01 unless allow_default_dra=False)
dq = catalog.resolve_ectodomain("HLA-DQA1*01:02/DQB1*06:02")

# Opt-in stalk completion for exon-2/3-only IPD-MHC entries or groove mutants
# Fallback order: exact -> wt_parent -> gene_consensus -> species_consensus
bola = catalog.resolve_ectodomain("BoLA-1*009:01", stalk_fallback="gene_consensus")
bola.stalk1_source     # "gene_consensus"
bola.stalk1_allele     # locus consensus identifier

# Chimeric transgenic constructs (e.g. AAD mouse: HLA-A*02:01 groove + H2-Dd alpha3 + mouse B2M)
aad = catalog.resolve_ectodomain("HLA-A*02:01", stalk1="H2-D*d", b2m_species="mouse")
aad.stalk1_source      # "override"

# One-step 401-slot pan-class IMGT alignment (201 groove + 100 B2M_ALPHA2 + 100 ALPHA3_BETA2)
aln = mhcseqs.align_ectodomain("HLA-A*02:01")   # or ecto.align(), or catalog.align_ectodomain(...)
aln.pan_class_fixed_seq  # 401-char unified sequence
aln.ectodomain_record    # underlying EctodomainRecord with raw domains and stalk provenance

# Full-catalog IMGT alignment as a DataFrame (deduplicated per unique domain, using Region + Scope)
df_grooves = catalog.align_all(region=Region.GROOVE)                              # all 5 pan-class regions (46/72/87/100/201)
df_c2_bg = catalog.align_all(region=Region.BINDING_GROOVE, scope=Scope.CLASS_II)  # 77-aa Class II binding_groove column
df_ecto = catalog.align_all(region=Region.ECTODOMAIN, stalk_fallback="gene_consensus")
df_chains = catalog.align_all(region=Region.CHAIN, include_b2m=True)              # every chain + B2M on shared slots
# Top-level shortcut: mhcseqs.align_catalog(region=Region.GROOVE, scope=Scope.CLASS_II, species="Homo sapiens")
```

## Curated vertebrate B2M lookup

The bundled 288-species B2M table works offline without installing the MHC
catalog:

```python
import mhcseqs

rec = mhcseqs.lookup_b2m("Sus sp.")          # normalizes genus labels, prefixes, common names
rec.species                                  # "Sus scrofa"
rec.uniprot_accession                        # "Q07717"
rec.mature_sequence                          # signal-stripped mature B2M (98 aa)

# Optional same-genus fallback (e.g. Scyliorhinus canicula -> Scyliorhinus torazame)
shark_b2m = mhcseqs.get_b2m_sequence("Scyliorhinus canicula", allow_genus_fallback=True)
table = mhcseqs.load_b2m_table()             # dict keyed by species_key
```

## Coreceptor and innate-receptor ectodomains

The bundled 450-entry, 155-species coreceptor table stores mature extracellular
ectodomains (respecting Type I vs Type II transmembrane topology) for T-cell
coreceptors (`CD8A`, `CD8B`, `CD4`, `LAG3`), NK C-type lectin heterodimers
(`CD94`/`KLRD1`, `NKG2A`/`KLRC1`, `NKG2C`/`KLRC2`), and primate Ig-superfamily
receptors (`KIR2DL2`, `KIR2DL3`, `KIR2DS2`, `KIR3DL1`, `KIR3DS1`, `LILRB1`):

```python
import mhcseqs

cd8 = mhcseqs.resolve_coreceptor("human_CD8ab")
cd8.chain_names          # ("CD8A", "CD8B")
cd8.match_source         # "exact"
cd8.chain1, cd8.chain2   # mature ectodomain strings

nk = mhcseqs.resolve_coreceptor("human_NKG2A_CD94")
nk.chain_names           # ("NKG2A", "CD94")

kir = mhcseqs.resolve_coreceptor("human_KIR2DL3")
kir.chains[0].uniprot_accession  # "P43628"
len(kir.chain1)                  # 224

# Opt-in taxonomic fallback ("exact" default, "genus", or "clade") with orthology guardrails
warbler = mhcseqs.resolve_coreceptor("CD8ab", species="Acrocephalus schoenobaenus", fallback="clade")
warbler.match_source     # "clade_fallback"
warbler.species          # "Gallus gallus"
warbler.queried_species  # "Acrocephalus schoenobaenus"

# Table inspection
human_receptors = mhcseqs.list_coreceptors(species="human")
categories = mhcseqs.available_coreceptor_categories()
```

## Allele and species utilities

```python
>>> import mhcseqs
>>> mhcseqs.normalize_allele_name("A0201")
'HLA-A*02:01'
>>> mhcseqs.infer_gene("HLA-A*02:01")
'A'
>>> mhcseqs.infer_mhc_class("HLA-A*02:01")
'I'
>>> mhcseqs.normalize_species("Macaca mulatta")
'macaque'
>>> mhcseqs.normalize_mhc_species("macaque")
'nhp'
>>> mhcseqs.get_latin_name("macaque")
'Macaca mulatta'
>>> mhcseqs.get_canonical_prefix("macaque")
'Mamu'
```

`normalize_species` gives the fine-grained class and `normalize_mhc_species`
the coarse category used in the `species_category` column.

## Full UniProt protein records

Records from the independently versioned `mhc-proteins` dataset can be
streamed without pandas or loaded eagerly. The requested data version is
downloaded once, checksum-verified, and then reused from the local cache.
Cache readers capture a verified compressed snapshot (about 10 MB), releasing
the version lock before parsing or yielding rows:

```python
import mhcseqs

rows = mhcseqs.iter_mhc_protein_records(version="uniprot-2026_03-r3")
first = next(rows)

all_rows = mhcseqs.load_mhc_protein_records(version="uniprot-2026_03-r3")
df = mhcseqs.load_mhc_protein_dataframe(version="uniprot-2026_03-r3")
```

For read-only/shared deployments, preinstall the cache and retain its sibling
`.<version>.lock` files. Reads need only read access to those files; creating
an installation or recovering an interrupted swap still requires write access.
Listing a missing version requires no writes and reports it as not installed.

## Module reference

### `mhcseqs.domain_parsing`

Core groove extraction and domain decomposition.

- `decompose_domains(seq, mhc_class, ...)` — main dispatcher (also exported under the legacy alias `extract_groove`)
- `decompose_class_i(seq, ...)` — class I alpha chain parser (legacy alias `parse_class_i`)
- `decompose_class_ii_alpha(seq, ...)` — class II alpha chain parser (legacy alias `parse_class_ii_alpha`)
- `decompose_class_ii_beta(seq, ...)` — class II beta chain parser (legacy alias `parse_class_ii_beta`)
- `find_cys_pairs(seq)` — locate Ig-fold Cys-Cys pairs
- `AlleleRecord` — dataclass with all parsed fields

### `mhcseqs.imgt`

IMGT G-DOMAIN numbering and multi-clade structural profile Class I, Class II, and pan-class groove alignment.

- `align_groove_to_imgt(record_or_groove1, groove2=None, *, mhc_class=None)` — align a Class I or Class II `AlleleRecord`, row dict, or `(groove1, groove2)` pair against the shipped per-domain multi-clade PSSM + loop gap-penalty profiles (`G-ALPHA1`/`G-ALPHA2` for Class I, `G-ALPHA`/`G-BETA` for Class II), returning a `GrooveAlignment` with all granularities from one exact alignment:
  - variable-length lossless `residues` (`AlignedResidue` tokens, including N/C-terminal overhangs) and `a3m_seq` (uppercase `A-Z` canonical match including observed `'X'`, lowercase `a-z` internal insertion or N/C-terminal overhang, `'-'` for any unoccupied match column). Each domain records internal deletions in `deletions` and terminal truncations in `n_term_missing` and `c_term_missing`.
  - class-specific fixed-index `fixed_seq` with zero dead columns: 204 slots over `IMGT_CLASS_I_GROOVE_SLOTS` for Class I, or 192 slots over `IMGT_CLASS_II_GROOVE_SLOTS` for Class II (22-token `FIXED_FRAME_ALPHABET` separating `'-'` structural gap from `'X'` missing/truncated, plus `overflow_insertions`)
  - shared 3D-homologous all-species peptide-presenting pan-class frame `pan_class_fixed_seq` (201 slots over `IMGT_PAN_CLASS_GROOVE_SLOTS` = 103 `HALF1` + 98 `HALF2`), mapping Class I (`G-ALPHA1`/`G-ALPHA2`) and Class II (`G-ALPHA`/`G-BETA`) into one unified 3D coordinate system where `'-'` vs `'X'` encodes class-defining structural differences and vertebrate/hitlist insertions (`7A–7C` DQα/fish/frog, `16–19` avian `Gaga-BLA` `GPDK`, `51A–51E` bats `Ptal`/`Myotis`/`Rhinolophus`/lizards/duck, `54A–54C` fish/marsupials/pig/birds/sharks, `13A–13C` teleost `DAB`/Class I, `61B–61C` Class II β/passerines/frogs/fish, `65A` canine `DLA-88` L155), while preserving longer tails and non-peptide-binders losslessly in `pan_class_insertion_counts` (201-tuple), `pan_class_overflow_insertions`, and `a3m_seq`
  - unified pseudosequence extraction via `GrooveAlignment.pseudoseq(name, scope=...)`, `extract_positions(...)`, `extract_imgt_slots(...)`, `extract_pan_class_slots(...)`, `extract_pan_class_pocket_seq()` (46-slot `IMGT_PAN_CLASS_POCKET_SLOTS`), and `to_pan_class_features()` — see [Pan-class IMGT alignment](pan-class-alignment.md)

### `mhcseqs.pseudosequences`

Unified categorical registry (`Region`, `Scope`, `PseudoseqBaseline`) and one-call extractor (re-exported at top level).

- `Region` (`StrEnum`) — `POCKET`, `GROOVE_CORE`, `BINDING_GROOVE`, `GROOVE_SURFACE`, `GROOVE`, `ECTODOMAIN`, `CHAIN`
- `Scope` (`StrEnum`) — `PAN_CLASS`, `CLASS_I`, `CLASS_II`
- `PseudoseqBaseline` (`StrEnum`) — `NETMHCPAN`, `NETMHCIIPAN`, `MHCFLURRY_37_GROOVE`, `MHCFLURRY_39`
- `list_pseudoseqs(*, scope=None, include_baselines=True)` — return available `Pseudoseq` definitions across `Scope` values plus published baselines
- `get_pseudoseq(region, *, scope=None)` — resolve any `Pseudoseq` by `Region`, scoped ID (`"class_ii:binding_groove"`), or `PseudoseqBaseline`
- `pseudoseq(allele_or_source, region=Region.BINDING_GROOVE, *, scope=None, beta=None, mutations=(), ...)` — extract an aligned pseudosequence for one allele, Class II pair, `AlleleRecord`, `CatalogEntry`, or `GrooveAlignment`
- `pseudoseqs(alleles, region=Region.BINDING_GROOVE, *, scope=None, ...)` — deduplicated batch extraction returning `{allele: seq}`
- `pseudoseqs_dataframe(alleles=None, *, regions=None, scope=Scope.PAN_CLASS, include_baselines=True, ...)` — align each unique groove once and return a `pandas.DataFrame` with full allele metadata (`allele`, `representative_allele`, `gene`, `mhc_class`, `species`, `species_category`, `species_prefix`, `source`, `source_id`, `is_functional`, `groove_status`, semicolon-delimited `aliases`), all 5 nested groove regions, and applicable baselines (for either an explicit allele list or the full/filtered catalog)
- `Pseudoseq` / `PseudoseqPosition` — immutable metadata objects exposing `len(ps)`, `ps.slots`, `ps.pan_indices`, `ps.positions`, `ps.slice_groove(...)`, and `ps.extract(...)`
- `align_domain_to_imgt(seq, domain="G-ALPHA1")` — align a single groove half (`G-ALPHA1`, `G-ALPHA2`, `G-ALPHA`, or `G-BETA`) to IMGT coordinates (`DomainAlignment`)
- `map_groove_positions(groove1, groove2, *, mhc_class="I")` / `map_class_ii_groove_positions(alpha_groove, beta_groove)` — align groove strings onto canonical IMGT coordinates
- `mature_to_imgt(mature_pos, mhc_class="I", chain="")` / `imgt_to_mature(domain, imgt_pos)` — canonical fixed-reference coordinate converters
- `structural_element(imgt_pos)` — structural element lookup (`A-STRAND`, `HELIX`, etc.)

### `mhcseqs.imgt_c_domain`

IMGT C-LIKE-DOMAIN unique numbering and pan-class stalk / 4-domain ectodomain alignment (Lefranc et al. 2005, PMID 15572068).

- `align_c_domain_to_imgt(seq, domain)` — align a single `C-ALPHA3`, `B2M`, `C-ALPHA2`, or `C-BETA2` sequence onto the unified 100-slot `IMGT_C_DOMAIN_SLOTS` frame (`CDomainAlignment`)
- `align_stalk_to_imgt(stalk1_or_record, stalk2=None, *, mhc_class=None, b2m=None, alpha3=None, alpha2=None, beta2=None)` — align both stalk C1-set domains into the 200-slot `IMGT_PAN_CLASS_STALK_SLOTS` frame pairing `B2M_ALPHA2` (`B2M` <-> `C-ALPHA2`) and `ALPHA3_BETA2` (`C-ALPHA3` <-> `C-BETA2`) (`StalkAlignment`)
- `align_ectodomain_to_imgt(record_or_groove1, groove2=None, stalk1=None, stalk2=None, *, mhc_class=None)` — align all four ectodomain domains into the unified 401-slot `IMGT_PAN_CLASS_ECTODOMAIN_SLOTS` frame (201 groove + 200 stalk) (`EctodomainAlignment`); also exposed as `AlleleCatalog.align_ectodomain(...)` and `AlleleCatalog.pan_class_ectodomain_features(...)`
- `IMGT_C_DOMAIN_SLOTS`, `IMGT_PAN_CLASS_B2M_ALPHA2_SLOTS`, `IMGT_PAN_CLASS_ALPHA3_BETA2_SLOTS`, `IMGT_PAN_CLASS_STALK_SLOTS`, `IMGT_PAN_CLASS_ECTODOMAIN_SLOTS`, `IMGT_PAN_CLASS_CORECEPTOR_SLOTS`, `c_domain_structural_element`

### `mhcseqs.ectodomain`

Uniform four-domain MHC ectodomain assembly with opt-in stalk completion and chimeric overrides.

- `resolve_catalog_ectodomain(catalog, allele, beta=None, *, mutations=(), allow_default_dra=True, stalk_fallback=False, stalk1=None, stalk2=None, b2m_species=None, allow_b2m_genus_fallback=True)` — core resolver on an `AlleleCatalog` (also exposed as `AlleleCatalog.resolve_ectodomain(...)` and the top-level `mhcseqs.resolve_ectodomain(...)` convenience wrapper)
- `EctodomainRecord` — frozen slotted dataclass holding `(groove1, groove2, stalk1, stalk2)` and provenance (`stalk_source`, `stalk1_source`, `stalk2_source`, `stalk1_allele`, `stalk2_allele`, `mutations`, `is_complete`, `to_dict()`)
- `STALK_FALLBACK_ORDER` — `("exact", "wt_parent", "gene_consensus", "species_consensus")`

### `mhcseqs.b2m`

Curated 288-species beta-2-microglobulin reference table and alias normalizer.

- `lookup_b2m(species, *, allow_genus_fallback=False)` — returns a `B2MRecord` or `None`
- `get_b2m_sequence(species, *, mature=True, allow_genus_fallback=False)` — returns mature or precursor sequence string
- `normalize_b2m_species(species)` — normalizes genus labels, UniProt parentheticals, MHC prefixes, and common names
- `load_b2m_table()` — returns the bundled `b2m_sequences.csv` mapping keyed by `species_key`
- `B2MRecord` — frozen slotted dataclass with `allele`, `species`, `uniprot_accession`, `signal_end`, `mature_sequence`, and `sequence`

### `mhcseqs.coreceptors`

Curated 450-entry, 155-species vertebrate MHC-docking coreceptor and innate-receptor ectodomain table.

- `resolve_coreceptor(query, *, species=None, fallback=False)` — resolve a monomeric or dimeric `CoreceptorComplex` (`"human_CD8ab"`, `"mouse_CD4"`, `"human_NKG2A_CD94"`, `"shark_CD8"`, etc.) with optional `"genus"` or `"clade"` fallback and orthology guardrails
- `lookup_coreceptor(receptor, species, *, fallback=False)` — look up a single `CoreceptorRecord` chain
- `get_coreceptor_sequences(query, *, species=None, fallback=False)` — return mature ectodomain sequence tuple
- `list_coreceptors(*, species=None, receptor=None)` — filter bundled `coreceptor_sequences.csv` entries
- `load_coreceptor_table()` / `available_coreceptor_categories()` — inspect all curated records and available species/receptor categories
- `CoreceptorRecord` / `CoreceptorComplex` / `CORECEPTOR_FALLBACK_ORDER`

### `mhcseqs.alleles`

Allele name parsing and alias resolution via mhcgnomes.

- `parse_allele_name(name)` — parse with mhcgnomes
- `normalize_allele_name(name)` — canonical two-field form
- `allele_aliases(allele, *, species="", species_prefix="", ...)` — attested historic, four-field, accession, and Class II heterodimer aliases (e.g. `Mamu-A*01`, `HLA-DQ2.5`, `H2-IAb`, `Saha-I*27:01`)
- `infer_gene(allele)` — extract gene (e.g. `"A"`, `"DRB1"`)
- `infer_mhc_class(allele)` — `"I"` or `"II"`

### `mhcseqs.species`

Species normalization.

- `normalize_species(raw)` — fine-grained class
- `normalize_mhc_species(raw)` — coarse category
- `get_latin_name(raw)` — canonical Latin name
- `get_canonical_prefix(raw)` — MHC naming prefix
- `LATIN_NAMES` — lookup dict

### `mhcseqs.pipeline`

Two-step build pipeline.

- `build_raw_index(fasta_paths, out_csv)` — step 1: parse FASTA into the raw CSV
- `build_full_seqs(raw_csv, out_csv)` — step 2: select representatives and extract grooves

### `mhcseqs.validate`

Post-build sanity checks.

- `validate_build(raw_csv, full_csv)` — run all checks
- `format_validation_report(warnings, stats)` — human-readable report

### `mhcseqs.download`

FASTA source downloading.

- `download_all(dest_dir)` — download IMGT/HLA and IPD-MHC
- `SOURCES` — dict of source URLs and metadata
