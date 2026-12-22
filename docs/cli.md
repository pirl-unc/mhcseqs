# Command line

`mhcseqs` is one executable with eight subcommands: `build` downloads the
sources and writes the CSVs, `lookup` reads one allele back out of them,
`ectodomain` assembles uniform 4-domain MHC ectodomains, `pseudoseq` lists,
inspects, or extracts named binding-groove pseudosequences, `align` exports
IMGT alignments across the catalog, `b2m` and `coreceptor` query the bundled
vertebrate reference tables offline, and `data` manages the cache and
versioned datasets. Run `mhcseqs <command> --help` for every option.

| Command | Does |
|---|---|
| `mhcseqs build` | Download sources and build CSVs |
| `mhcseqs lookup` | Look up an allele from built CSVs |
| `mhcseqs ectodomain` | Resolve a 4-domain MHC ectodomain `(groove1, groove2, stalk1, stalk2)` |
| `mhcseqs pseudoseq` | List, inspect, or extract named binding-groove pseudosequences |
| `mhcseqs align` | Export IMGT alignments across the catalog (chain, scoped groove tiers, or 401-slot ectodomain mode) |
| `mhcseqs b2m` | Look up curated vertebrate beta-2-microglobulin (B2M) reference sequences |
| `mhcseqs coreceptor` | Look up curated MHC-docking coreceptor and innate-receptor ectodomains |
| `mhcseqs data list` | List cached source and built data files |
| `mhcseqs data dirs` | Print resolved cache, source, and build directories |
| `mhcseqs data verify` | Verify an installed or locally built catalog offline |
| `mhcseqs data install` | Install prebuilt catalog CSVs or an immutable versioned dataset |
| `mhcseqs data path` | Print the path to an installed catalog or versioned dataset |
| `mhcseqs data refresh` | Re-download source FASTA(s) |
| `mhcseqs data clear` | Delete cached source FASTA(s) |

## Build the database

```bash
# Build all output CSVs (writes to ~/.cache/mhcseqs/; set MHCSEQS_DATA to use another
# data directory for downloads, built CSVs and versioned datasets)
mhcseqs build

# Build to a specific directory instead
mhcseqs build --output-dir output/

# Re-download source FASTAs (IMGT/HLA and IPD-MHC publish from a rolling "Latest")
mhcseqs build --force-download
```

`--data-dir` sets where the downloaded FASTA files live, separately from
`--output-dir` for the built CSVs.

## Look up an allele

```bash
mhcseqs lookup "HLA-A*02:01"
mhcseqs lookup "HLA-A*02:01" --format fasta
mhcseqs lookup "HLA-A*02:01" --format json --all --output a0201.json
```

Supported `--format` values are `text` (default), `csv`, `tsv`, `json`, and
`fasta`. Every format emits full protein and mature sequences (no truncation).
Pass `--all` to emit every matching row instead of only the first match per
CSV, and `--output PATH` (`-o`) to write output to a file. Missing matches
report an error on `stderr` and exit with status 1.

`mhcseqs lookup` uses the same CSV search order as `mhcseqs.lookup()`:
`--output-dir` (when explicitly given), then the resolved `mhcseqs` data
directory (`$MHCSEQS_DATA` or the `datacache` cache dir). Non-human alleles
work the same way: `mhcseqs lookup "Mamu-A1*001:01"`.

## Resolve a 4-domain MHC ectodomain

`mhcseqs ectodomain` returns the four ectodomain segments `(groove1, groove2,
stalk1, stalk2)` for any MHC Class I allele (`alpha1, alpha2, alpha3, mature
B2M`) or MHC Class II heterodimer (`alpha1, beta1, alpha2, beta2`), along with
per-domain provenance (`exact`, `wt_parent`, `gene_consensus`,
`species_consensus`, `genus_fallback`, `override`, or `missing`).

```bash
# Class I heavy chain + mature species-matched B2M
mhcseqs ectodomain "HLA-A*02:01"

# Wild-type Myotis heavy chain with the experimental B2M partner in PDB 8HSM
mhcseqs ectodomain "MyotisLucifugus-B*67:01" --b2m-species "Pteropus alecto"

# Class II pair (or single DRB allele, auto-paired with DRA*01:01)
mhcseqs ectodomain "HLA-DQA1*01:02/DQB1*06:02" --format json
mhcseqs ectodomain "HLA-DRB1*01:01" --format fasta -o drb1_ecto.fasta

# Opt-in stalk completion for exon-2/3-only sequences or groove mutants
mhcseqs ectodomain "BoLA-1*009:01" --stalk-fallback gene_consensus
mhcseqs ectodomain "HLA-B*08:01 E76C" --stalk-fallback wt_parent

# Include 401-slot pan-class IMGT alignment (201 groove + 100 B2M_ALPHA2 + 100 ALPHA3_BETA2)
mhcseqs ectodomain "HLA-A*02:01" --align --format json
mhcseqs ectodomain "HLA-DRB1*01:01" --align --format fasta

# Chimeric AAD transgene (HLA-A*02:01 groove + H2-Dd alpha3 + mouse B2M)
mhcseqs ectodomain "HLA-A*02:01" --stalk1 "H2-D*d" --b2m-species mouse
```

Supported `--format` values are `text` (default), `json`, and `fasta`. Pass
`--mutations K66A D77S` for explicit point mutations, `--no-default-dra` to
require an explicit Class II alpha chain, and `--no-b2m-genus-fallback` to
require an exact species match in `b2m_sequences.csv`.

## Extract or inspect pseudosequences

`mhcseqs pseudoseq` lists available pseudosequence definitions, prints
per-column IMGT and canonical mature residue coordinates, or extracts aligned
pseudosequences for one or more alleles:

```bash
# List all 19 named pseudosequences (3x5 structural tiers + published baselines)
mhcseqs pseudoseq --list
mhcseqs pseudoseq --list --scope pan_class

# Inspect per-column IMGT & HLA-A*02:01 / DRA / DRB1 mature positions
mhcseqs pseudoseq --info binding_groove

# Extract aligned pseudosequences
mhcseqs pseudoseq "HLA-A*02:01" "HLA-DRA*01:01/DRB1*04:01" --name binding_groove
mhcseqs pseudoseq "HLA-DRB1*04:01" --name class_ii:binding_groove --format json
mhcseqs pseudoseq "HLA-A*02:01" --name mhcflurry_39

# Export a full metadata + aliases + all-tiers (+ baselines) table in one pass
mhcseqs pseudoseq "HLA-A*02:01" "Mamu-A*01" "HLA-DQ2.5" --table --format csv
mhcseqs pseudoseq --table --species "Sarcophilus harrisii" --functional-only --format tsv -o devil-pseudoseqs.tsv
```

## Align the allele catalog

`mhcseqs align` runs deduplicated IMGT alignment across the built catalog in
per-chain mode (`--mode chain`, default), paired binding-groove mode
(`--mode groove`, supporting `--scope pan_class|class_i|class_ii`), or full
401-slot 4-domain complex mode (`--mode ectodomain`), exporting CSV, TSV, or
FASTA:

```bash
# Paired 201-slot full all-species peptide-presenting groove alignment across Class I and Class II
mhcseqs align --mode groove --format fasta -o grooves-aligned.fasta

# Compact 87-slot binding-groove MSA (or 77-slot Class II-only via --scope class_ii)
mhcseqs align --mode groove --format fasta --column binding_groove_aligned -o binding-grooves-87.fasta
mhcseqs align --mode groove --scope class_ii --format fasta --column binding_groove_aligned -o c2-binding-grooves-77.fasta

# Full per-chain pan-class alignment (CSV) including B2M on the B2M_ALPHA2 frame
mhcseqs align --mode chain --include-b2m -o catalog-aligned.csv

# FASTA MSA of all B2M + MHC-II alpha2 C1-set stalk domains
mhcseqs align --mode chain --include-b2m --format fasta --column b2m_alpha2_aligned -o b2m-alpha2.fasta

# 401-slot 4-domain human ectodomain alignment (TSV or FASTA)
mhcseqs align --mode ectodomain --species "Homo sapiens" --stalk-fallback gene_consensus --format fasta -o human-ectodomains.fasta
```

## Look up vertebrate B2M sequences

`mhcseqs b2m` queries the bundled 288-species beta-2-microglobulin table
directly without downloading or building the MHC catalog. It normalizes genus
labels (`Sus sp.`, `Bos sp.`, `Canis sp.`), UniProt parenthetical names,
`mhcgnomes` MHC prefixes (`HLA`, `H2`, `BoLA`, `SLA`, `DLA`, `Mamu`), and
common names.

```bash
mhcseqs b2m "Sus sp."
mhcseqs b2m "HLA" --format json
mhcseqs b2m "HLA" --align --format fasta
mhcseqs b2m "Scyliorhinus canicula" --genus-fallback --format fasta
mhcseqs b2m --list --category fish
```

By default FASTA output emits the mature signal-stripped sequence; pass
`--full` to emit the full precursor, or `--align` to emit the 100-slot IMGT
C-DOMAIN alignment (`B2M_ALPHA2`, aligned column-for-column with MHC Class II
`alpha2`).

## Look up coreceptor and innate-receptor ectodomains

`mhcseqs coreceptor` queries the bundled 450-entry, 155-species reference table
of mature extracellular ectodomains for T-cell coreceptors (`CD8A`, `CD8B`,
`CD8ab`, `CD8aa`, `CD4`, `LAG3`), NK C-type lectin heterodimers (`CD94`/`KLRD1`,
`NKG2A`/`KLRC1`, `NKG2C`/`KLRC2`, `NKG2A_CD94`, `NKG2C_CD94`), and primate
Ig-superfamily MHC-I receptors (`KIR2DL2`, `KIR2DL3`, `KIR2DS2`, `KIR3DL1`, `KIR3DS1`, `LILRB1`).

```bash
mhcseqs coreceptor "human_CD8ab"
mhcseqs coreceptor "human_NKG2A_CD94" --format fasta
mhcseqs coreceptor "human_KIR2DL2" --format fasta
mhcseqs coreceptor CD8ab --species "Acrocephalus schoenobaenus" --fallback clade --format json
mhcseqs coreceptor --list --species human
mhcseqs coreceptor --list --receptor KLRD1
```

Taxonomic fallback is strictly opt-in (`--fallback exact` by default, or
`--fallback genus` / `--fallback clade`) and enforces lineage-restricted
orthology rules. The resolver excludes `CD4` fallback for Gadiformes,
restricts the curated KIR and `LILRB1` receptors to primates, and restricts
`CD94`/`NKG2A`/`NKG2C` to eutherian mammals.

## Inspect and manage cached data

```bash
mhcseqs data list
mhcseqs data list --details  # full paths and source URLs
```

```
Data directory: /Users/you/.cache/mhcseqs

Source FASTA files
FILE                SIZE     UPDATED  STATUS
hla_prot.fasta      14.0 MB  61d ago  present
ipd_mhc_prot.fasta  3.6 MB   61d ago  present

Built CSVs and reports
FILE                       SIZE     UPDATED  STATUS
mhc-seqs-raw.csv           30.6 MB  61d ago  present
mhc-full-seqs.csv          58.6 MB  61d ago  present
mhc-merge-report.txt       16.4 KB  61d ago  present
mhc-validation-report.txt  72.8 KB  61d ago  present

Versioned datasets
DATASET       VERSION             STATUS
mhc-proteins  uniprot-2026_03-r1  not installed
mhc-proteins  uniprot-2026_03-r3  not installed

Use 'mhcseqs data list --details' for full paths and source URLs.
```

```bash
# Re-download source FASTAs without rebuilding
mhcseqs data refresh

# Delete cached files
mhcseqs data clear               # source FASTAs
mhcseqs data clear --built       # also remove built CSVs/reports
mhcseqs data clear --built-only  # only built CSVs/reports
mhcseqs data clear --source imgt_hla   # just one source
```

## Prebuilt catalog and versioned datasets

```bash
# Fast prebuilt release catalog (downloads version-matched mhc-full-seqs.csv)
mhcseqs data install catalog
mhcseqs data install catalog --include-raw
mhcseqs data path catalog

# Independently versioned UniProt protein records
mhcseqs data install mhc-proteins
mhcseqs data path mhc-proteins
mhcseqs data install mhc-proteins --version uniprot-2026_03-r3
```

Code releases and data releases are deliberately independent, so pin a data
version in automated work. See [datasets and columns](data.md) for what
`mhc-proteins` contains.

## Tab completion

`mhcseqs` supports shell tab completion via `argcomplete`. Enable it once for
every OpenVax command-line tool:

```bash
activate-global-python-argcomplete
```

Or enable it for `mhcseqs` alone:

```bash
eval "$(register-python-argcomplete mhcseqs)"
```

## Version

```bash
mhcseqs --version
```
