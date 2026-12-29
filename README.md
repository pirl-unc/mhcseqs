[![CI](https://github.com/pirl-unc/mhcseqs/actions/workflows/ci.yml/badge.svg)](https://github.com/pirl-unc/mhcseqs/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/mhcseqs.svg?maxAge=1000)](https://pypi.org/project/mhcseqs/)
[![Python versions](https://img.shields.io/pypi/pyversions/mhcseqs.svg)](https://pypi.org/project/mhcseqs/)
[![Docs](https://img.shields.io/badge/docs-pirl--unc.github.io%2Fmhcseqs-blue)](https://pirl-unc.github.io/mhcseqs/)

# mhcseqs

Self-contained pipeline for downloading, curating, and extracting binding
grooves from MHC (Major Histocompatibility Complex) protein sequences. Given
an allele name it returns the full protein sequence together with an explicit
structural decomposition: signal peptide, groove domains, Ig-fold support
domain, and tail.

In the openvax stack it is the sequence layer beside
[mhcgnomes](https://github.com/pirl-unc/mhcgnomes), which it uses for allele
parsing, species provenance and gene classification. No alignment tools,
BLAST, or structure databases are required.

## Install

```bash
pip install mhcseqs
```

Requires Python 3.11 or later. Runtime dependencies are
[mhcgnomes](https://github.com/pirl-unc/mhcgnomes) >= 3.108.0, pandas 3,
datacache, biotite, and argcomplete.

## Quick start

Install the prebuilt release catalog in seconds (or run `mhcseqs.build()` to
rebuild from upstream IMGT/HLA and IPD-MHC FASTAs), then look alleles up:

```python
import mhcseqs

mhcseqs.install_catalog()  # fast prebuilt release download; or mhcseqs.build()

r = mhcseqs.lookup("HLA-A*02:01")
print(r.allele, r.species_category, r.mhc_class, r.chain)
print("mature starts at", r.mature_start)
print("groove1", r.groove1)
print("architecture", r.domain_architecture)

# Fast cached O(1) catalog index for batch lookup, ectodomain assembly, and pan-class alignment
catalog = mhcseqs.load_catalog()
hits = catalog.lookup_many(["HLA-A*02:01", "FLA-E*003:01", "B3F369"])
feats = catalog.pan_class_features("HLA-DRB1*01:01")  # auto-pairs with DRA*01:01

# Uniform 4-domain ectodomain (groove1, groove2, stalk1, stalk2) with stalk provenance
ecto = catalog.resolve_ectodomain("HLA-A*02:01")  # (alpha1, alpha2, alpha3, mature B2M)

# Curated vertebrate B2M (288 species) and MHC-docking coreceptors (450 entries, 155 species)
b2m = mhcseqs.lookup_b2m("Sus sp.")               # -> Sus scrofa mature B2M
cd8 = mhcseqs.resolve_coreceptor("human_CD8ab")   # -> (CD8A, CD8B) mature ectodomains
```

```
HLA-A*02:01 human I alpha
mature starts at 24
groove1 GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYNQSEA
architecture signal_peptide|g_alpha1|g_alpha2|c1_alpha3|tail_linker|transmembrane|cytoplasmic_tail
```

`lookup` and `resolve_ectodomain` accept explicit mutations (`mutations=["K66A", "D77S"]`)
or inline mutant strings (`"HLA-B*08:01 E76C"`), and `load_sequences_dataframe()` /
`load_sequences_dict()` load the whole build at once. See the
[Python API guide](https://pirl-unc.github.io/mhcseqs/python-api/).

## Command line

```bash
mhcseqs data install catalog                  # download prebuilt release CSVs
mhcseqs build                                 # or build CSVs locally from IMGT/IPD FASTAs
mhcseqs lookup "HLA-A*02:01"                  # print one allele's record
mhcseqs ectodomain "HLA-A*02:01"              # resolve 4-domain ectodomain (groove1/2 + stalk1/2)
mhcseqs align --region binding_groove --scope class_ii  # pan-class or class-specific IMGT alignment across the catalog
mhcseqs b2m "Sus sp."                         # look up curated vertebrate B2M (offline)
mhcseqs coreceptor "human_CD8ab"              # look up curated coreceptor/NK ectodomains (offline)
mhcseqs data list                             # cached downloads and built CSVs
mhcseqs data dirs                             # resolved cache, source, and build directories
mhcseqs data verify                           # verify an installed or locally built catalog offline
mhcseqs data install mhc-proteins             # versioned UniProt record dataset
```

`mhcseqs <command> --help` lists every option; the
[command-line guide](https://pirl-unc.github.io/mhcseqs/cli/) shows the output
of each.

To enable shell tab completion across all OpenVax tools once:

```bash
activate-global-python-argcomplete
```

Or enable it for `mhcseqs` alone in the current shell:

```bash
eval "$(register-python-argcomplete mhcseqs)"
```

## NetMHCpan and NetMHCIIpan pseudosequences

For structural coordinates use `pseudoseq(allele, "netmhcpan")` or
`pseudoseq(pair, "netmhciipan")`. For predictor-style extraction use the
source proteins in an installed catalog. The class follows from the query.

```python
from mhcseqs import netmhc_pseudoseq, pseudoseq

pair = "HLA-DQA1*05:01/DQB1*02:01"
assert pseudoseq(pair, "netmhciipan")[5:7] == "-R"
assert netmhc_pseudoseq(pair)[5:7] == "RX"
```

The CLI writes a headerless ID and 34-mer, separated by a tab. Supply
unique queries as arguments or one per line in a file. Use explicit
Class II pairs whenever more than one partner is possible.

```bash
mhcseqs netmhc 'HLA-A*02:01' 'SLA-3*04:02' -o class-I.tsv
mhcseqs netmhc --input pairs.txt -o class-II.tsv
```

`netmhc_chain(sequence, chain)` accepts a mature
protein and preserves internal deletions as `-`. Use `"heavy"` for Class I,
or `"alpha"` and `"beta"` for Class II. The 34-mer export uses
`X` for gaps and unassigned ends. This mode emulates extraction from
sequence. A predictor's built-in row can reflect an older source or another
alignment. See [the comparison](https://github.com/pirl-unc/mhcseqs/issues/298)
before substituting an export for a named row.

For example, structural columns 6–7 of DQ2.5 are `-R`. Setting
`deleted="X"` changes that to `XR`. Only re-aligning the protein gives `RX`.

Use `resolve_netmhc(allele)` to inspect `mhc_class`, `alpha`, `beta`,
`groove_status`, `is_complete_groove`, `is_functional`, `is_complete_pseudoseq`,
`missing_positions` and `deleted_positions`. Positions are one-based.
An internal deletion can leave a complete groove, and a fragment can retain
all 34 sites. To require functional records, complete groove boundaries and
34 observed residues together, pass `require_complete=True` to either
predictor API or use `mhcseqs netmhc --require-complete`. This also rejects
legitimate gapped projections such as DQ2.5. Normal export retains them.

`H2-EB*k` and `RT1-Db*l` select the corresponding same-haplotype alpha
chain. A missing or nonfunctional partner requires an explicit pair.
`H2-IEb` has no native E-alpha partner. Individual beta records remain
available through the catalog.

To compare an installed reference table, supply the local two-column file.
The report retains unresolved IDs, both alignments, source accessions,
mature-protein SHA-256 digests and one-based changes.

```bash
mhcseqs netmhc --audit MHC_pseudo.dat -o class-I-audit.tsv
mhcseqs netmhc --audit pseudosequence.2023.all.X.dat -o class-II-audit.tsv
```

```python
from mhcseqs import audit_netmhc, resolve_netmhc

resolved = resolve_netmhc("HLA-DQA1*05:01/DQB1*02:01")
print(resolved.alpha.source_id, resolved.beta.source_id)
print(resolved.structural, resolved.raw, resolved.sequence)

audit = audit_netmhc("MHC_pseudo.dat")
print(audit["match"].value_counts())
```

The `match` column identifies which projection agrees with the named row.
`both`, `structural`, `extraction` and `neither` describe resolved comparisons.
Check `error` for each `unresolved` query. To retrieve a supplied row exactly,
use `read_netmhc_table(path)[original_id]`.

For historical names, pass the original table ID to `resolve_netmhc`.
For example, `resolve_netmhc("BoLA-T7").alpha.source_id` returns
`"A8W3P7"` with the 2.68.0 catalog. Provisional names point to deposited
proteins. For reused names such as `Mamu-A2:0505`, specify a current
allele or accession. The [technical report](docs/technical-report.md#historical-names-and-protein-provenance)
lists the evidence and remaining ambiguities.

## Documentation

Full documentation: [pirl-unc.github.io/mhcseqs](https://pirl-unc.github.io/mhcseqs/).

- [Command line](https://pirl-unc.github.io/mhcseqs/cli/): `build`, `lookup`, `ectodomain`, `pseudoseq`, `align`, `b2m`, `coreceptor`, and the `data` subcommands
- [Python API](https://pirl-unc.github.io/mhcseqs/python-api/): `AlleleRecord`, `AlleleCatalog`, `Region`/`Scope`, `pseudoseq`/`pseudoseqs`/`pseudoseqs_dataframe`, `allele_aliases`, 4-domain `EctodomainRecord`, `B2MRecord`, `CoreceptorComplex`, pan-class IMGT helpers, and module reference
- [Structural decomposition](https://pirl-unc.github.io/mhcseqs/parsing/): the domain grammar, how the alignment-free parser scores a decomposition, groove status codes, literature basis
- [Pan-class IMGT alignment](https://pirl-unc.github.io/mhcseqs/pan-class-alignment/): unified `Region` x `Scope` pseudosequence registry (`46/72/87/100/201` pan-class, `34/69/84/97/196` Class I, `34/65/77/90/185` Class II), NetMHCpan/NetMHCIIpan/MHCflurry baselines, per-column metadata, and 401-slot ectodomain alignment
- [Datasets and columns](https://pirl-unc.github.io/mhcseqs/data/): catalog columns, curated B2M and coreceptor tables, and the versioned `mhc-proteins` record layer
- [Living Technical Report](https://pirl-unc.github.io/mhcseqs/technical-report/): up-to-date architecture, curation methods, quality-control invariants, and validation benchmarks (and the frozen November 2026 [whitepaper snapshot](https://pirl-unc.github.io/mhcseqs/whitepaper/))

## Development

```bash
git clone https://github.com/pirl-unc/mhcseqs.git
cd mhcseqs
./develop.sh          # uv pip install -e ".[dev]"
./test.sh             # pytest
./lint.sh             # ruff check and ruff format --check
```

To work on the documentation site:

```bash
pip install -e ".[docs]"
mkdocs serve
mkdocs build --strict
```

## License

The mhcseqs code is licensed under
[Apache 2.0](https://github.com/pirl-unc/mhcseqs/blob/main/LICENSE). The independently
distributed UniProt-derived `mhc-proteins` data is licensed under
[CC BY 4.0](https://www.uniprot.org/help/license/) with attribution to the
UniProt Consortium.
