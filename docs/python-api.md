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
r.allele            # "HomoSapiens-A*02:01" (two-field)
r.full_allele       # "HomoSapiens-A*02:01:01:100" (full resolution)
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

# Apply mutations (explicit IEDB-style list or inline mhcgnomes mutant syntax)
m = mhcseqs.lookup("HLA-A*02:01", mutations=["K66A", "D77S"])
m2 = mhcseqs.lookup("HLA-A*02:01 K66A mutant")
```

`r.allele` and `r.full_allele` carry the full-binomial species prefix that
mhcseqs emits (`HomoSapiens-A*02:01`), not the short IMGT form. See
[datasets and columns](data.md#species-prefixes) for why.

## Fast cached catalog index

```python
import mhcseqs

# Cached in memory by (path, mtime, size); pass auto_install=True to fetch if absent
catalog = mhcseqs.load_catalog()

# O(1) lookup supporting canonical names, aliases, genus bridging, AccessionedAllele, and source_id
entry = catalog.get("FLA-E*003:01")  # CatalogEntry (pre-parsed groove1/groove2, no recompute)
hits = catalog.lookup_many(["HLA-A*02:01", "FLA-E*003:01", "B3F369"])
c1_complete = catalog.filter(mhc_class="I", functional_only=True, complete_only=True)

# Class II Pair resolution & unified 202-slot / 46-slot pan-class IMGT features
alpha_entry, beta_entry = catalog.resolve_pair("HLA-DQA1*01:02/DQB1*06:02")
dr_alpha, dr_beta = catalog.resolve_pair("HLA-DRB1*01:01")  # pairs with HomoSapiens-DRA*01:01
bl_alpha, bl_beta = catalog.resolve_pair("Gaga-BLB1*02:01")  # pairs with GallusGallus-BLA
mut_a, mut_b = catalog.resolve_pair("HLA-DRA*01:01/DRB1*01:01 C30S mutant")
c1_feats = catalog.pan_class_features("HLA-A*02:01")
c2_feats = catalog.pan_class_features("HLA-DQA1*01:02", "HLA-DQB1*06:02")
# c1_feats["seq"] / c2_feats["seq"] -> 202-char pan-class IMGT grid
# c1_feats["pocket_seq"] / c2_feats["pocket_seq"] -> 46-char NetMHCpan ∪ NetMHCIIpan pocket union

# As a DataFrame or list of dicts
df = mhcseqs.load_sequences_dataframe()
rows = mhcseqs.load_sequences_dict()
```

## Allele and species utilities

```python
>>> import mhcseqs
>>> mhcseqs.normalize_allele_name("A0201")
'HomoSapiens-A*02:01'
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
'MacacaMulatta'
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
  - class-specific fixed-index `fixed_seq` with zero dead columns: 198 slots over `IMGT_CLASS_I_GROOVE_SLOTS` for Class I, or 185 slots over `IMGT_CLASS_II_GROOVE_SLOTS` for Class II (22-token `FIXED_FRAME_ALPHABET` separating `'-'` structural gap from `'X'` missing/truncated, plus `overflow_insertions`)
  - shared 3D-homologous pan-class frame `pan_class_fixed_seq` (202 slots over `IMGT_PAN_CLASS_GROOVE_SLOTS` = 100 `HALF1` + 102 `HALF2`), mapping Class I (`G-ALPHA1`/`G-ALPHA2`) and Class II (`G-ALPHA`/`G-BETA`) into one unified 3D coordinate system where `'-'` vs `'X'` naturally encodes class-defining structural differences (open ends, Class II α loops, Class II β `61B` / `40–41`), plus `pan_class_insertion_counts` (202-tuple) and `pan_class_overflow_insertions`
  - compact pocket + hotspot extraction via `extract_positions(...)`, `extract_imgt_slots(...)`, `extract_pan_class_slots(...)`, `extract_pan_class_pocket_seq()` (46-slot exact union `IMGT_PAN_CLASS_POCKET_SLOTS` of `IMGT_PAN_CLASS_NETMHCPAN_SLOTS` and `IMGT_PAN_CLASS_NETMHCIIPAN_SLOTS`), and `to_pan_class_features()` — see [Pan-class IMGT alignment](pan-class-alignment.md)
- `align_domain_to_imgt(seq, domain="G-ALPHA1")` — align a single groove half (`G-ALPHA1`, `G-ALPHA2`, `G-ALPHA`, or `G-BETA`) to IMGT coordinates (`DomainAlignment`)
- `map_groove_positions(groove1, groove2, *, mhc_class="I")` / `map_class_ii_groove_positions(alpha_groove, beta_groove)` — align groove strings onto canonical IMGT coordinates
- `mature_to_imgt(mature_pos, mhc_class="I", chain="")` / `imgt_to_mature(domain, imgt_pos)` — canonical fixed-reference coordinate converters
- `structural_element(imgt_pos)` — structural element lookup (`A-STRAND`, `HELIX`, etc.)

### `mhcseqs.alleles`

Allele name parsing via mhcgnomes.

- `parse_allele_name(name)` — parse with mhcgnomes
- `normalize_allele_name(name)` — canonical two-field form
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
