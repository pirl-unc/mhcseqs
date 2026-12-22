# Pan-Class and Class-Specific IMGT Groove Alignment

`mhcseqs.imgt` aligns MHC Class I (`G-ALPHA1` / `G-ALPHA2`) and MHC Class II (`G-ALPHA` / `G-BETA`) peptide-binding grooves onto five strictly nested structural tiers separated by `>= 12` amino-acid columns across three scopes (`class_i`, `class_ii`, and joint `pan_class`), following [Lefranc et al. (2005)](https://pubmed.ncbi.nlm.nih.gov/15936075/) and verified via Kabsch 3D superposition of PDB `1HHK` (HLA-A\*02:01) against `1DLH` (HLA-DRA\*01:01 / DRB1\*01:01), `1JK8` (HLA-DQA1\*03:01), and `3LQZ` (HLA-DPB1\*02:01).

In `v2.59.0`–`v2.62.0`, the shipped Class I and Class II PSSM profiles (`imgt_class_i_profile.json`, `imgt_class_ii_profile.json`) were retrained strictly on peptide-presenting MHC families (excluding `DMA`/`DMB`/`DOA`/`DOB` chaperones and non-peptide-binding MHC-like proteins) using BLOSUM62-regularized log-odds (`beta=12.0`, mismatch floor `-4.0`), `gap_ext=-1.5`, rigid strand/helix gap-open penalties (`-18.0`, tightened to `-24.0`/`-26.0` inside rigid α1/α2 helices so teleost `DAA`/`DDA`/`DXA` 2–3 aa insertions land cleanly in `54A–54C` and passerine songbird kinks land cleanly in `61B`), and the ancestral `G-ALPHA` AB-turn (`15 -> 16–19`, capturing chicken `Gaga-BLA` `GPDK` from PDB `6KVM`), keeping all 39 crystallographic and reference vertebrate controls exact with **zero overflow** across 14 species. While `pocket` (`34/34/46`) remains exact to `NetMHCpan-34` / `NetMHCIIpan-34`, every tier from `groove_core` upward (`groove_core`, `binding_groove`, `groove_surface`, `groove`) explicitly models all 14 groove-facing multi-species vertebrate and MS-hitlist insertion slots (`7A–7C`, `51A–51E`, `54A–54C`, `61B–61C`, `65A`), and full `groove` (201 aa) additionally includes underside `HALF2:13A–13C` (teleost `DAB`) and avian Class II `HALF1:16–19` (`Gaga-BLA` `GPDK`). Ultra-long tails and non-peptide-binders remain losslessly in `insertions`, `pan_class_insertion_counts`, `pan_class_overflow_insertions`, and `a3m_seq`.

The [groove whitepaper](whitepaper.md#comparing-homologous-groove-positions) reports the frozen November 2026 `v2.41.0` analysis on the earlier 202-slot frame.

## Unified Pseudosequence Registry (`mhcseqs.pseudosequences`)

All binding-groove and catalog alignments share one categorical vocabulary: `Region` (`POCKET`, `GROOVE_CORE`, `BINDING_GROOVE`, `GROOVE_SURFACE`, `GROOVE`, `ECTODOMAIN`, `CHAIN`), `Scope` (`PAN_CLASS`, `CLASS_I`, `CLASS_II`), and `PseudoseqBaseline` (`NETMHCPAN`, `NETMHCIIPAN`, `MHCFLURRY_37_GROOVE`, `MHCFLURRY_39`), exposed through `list_pseudoseqs`, `get_pseudoseq`, `pseudoseq`, `pseudoseqs`, `pseudoseqs_dataframe`, `align_catalog`, `Pseudoseq`, and `PseudoseqPosition`, plus `mhcseqs pseudoseq` and `mhcseqs align`.

Every `Scope` provides five strictly nested groove regions separated by `>= 12` amino-acid columns, and **every region satisfies exact `pan_class == class_i ∪ class_ii`**:

| Region | Class I (`Scope.CLASS_I`) | Class II (`Scope.CLASS_II`) | Pan-Class (`Scope.PAN_CLASS`) | Structural & Immunological Scope |
|---|---:|---:|---:|---|
| **`pocket`** | **34** | **34** | **46** | Exact canonical peptide-binding pocket pseudosequences: Class I = NetMHCpan-34 (`netmhcpan`); Class II = NetMHCIIpan-34 (`netmhciipan`); Pan-Class = exact 3D union (22 shared + 12 Class I + 12 Class II). |
| **`groove_core`** | **69** *(+35)* | **65** *(+31)* | **72** *(+26)* | All-species strict superset of NetMHCpan-34, MHCflurry-37g (36), MHCflurry-39 (39), NetMHCIIpan-34, `pocket` (46), all 8 Class II P9/P1 floor/flank slots (`β37/38/57–60/82/87`), conserved peptide-backbone H-bond residues, and all 14 groove-facing vertebrate/hitlist insertion slots (`7A–7C`, `51A–51E`, `54A–54C`, `61B–61C`, `65A`). |
| **`binding_groove`** | **84** *(+15)* | **77** *(+12)* | **87** *(+15)* | Complete **all-species peptide-binding groove interior**: `groove_core` plus all remaining 15 upward-facing β-sheet floor residues (`HALF1:5,11,22,28,35,43`; `HALF2:35,47`) and inner α-helix walls / Class I A-cap / P9-P1 rim (`HALF1:54,55,57,58,60`; `HALF2:54,83`). Omits outward TCR/KIR helix backs, underside `13A–13C`, and invariant `Cys11/Cys74`. |
| **`groove_surface`** | **97** *(+13)* | **90** *(+13)* | **100** *(+13)* | Complete **all-species peptide + TCR/KIR-facing groove surface**: `binding_groove` plus the 13 upward/outward α1/α2/β1 helix rim residues contacted by TCR CDR loops and NK KIR receptors (`HALF1:65,71,72,79,82,83`; `HALF2:60,61,62,65,68,71,79`). |
| **`groove`** | **196** *(+99)* | **185** *(+95)* | **201** *(+101)* | Full aligned all-species peptide-presenting G-DOMAIN covering the entire β-sheet floor, underside (including `HALF2:13A–13C` AB-turn across teleost `DAB` + Class I and avian Class II `HALF1:16–19` `GPDK`), turns, helices, and all vertebrate / MS-hitlist indels. |

Published single-class baselines are also registered directly by name (`netmhcpan` [34, `class_i`], `netmhciipan` [34, `class_ii`], `mhcflurry_37_groove` [36, `class_i`, omits α3 pos 199], and `mhcflurry_39` [39, `class_i`]). Extracting a single-class pseudosequence from the opposite MHC class raises `ValueError` immediately.

## Design Rules for Joint MHC-I / MHC-II Predictors

1. **Pick the representation matching your task (`pocket`, `groove_core`, `binding_groove`, `groove_surface`, `groove`, or a named baseline).**
   - Every tier from `groove_core` (72) upward is a strict superset of `netmhcpan` (34), `mhcflurry_37_groove` (36), `mhcflurry_39` (39), `netmhciipan` (34), `pocket` (46), the Class II P9/P1 floor and flanking network (`HALF2:33, 34, 55–58, 77, 82`), and all 14 groove-facing vertebrate/hitlist indel slots (`7A–7C`, `51A–51E`, `54A–54C`, `61B–61C`, `65A`).
   - Inspect per-column metadata (`index`, `pan_index`, `domain`, `imgt_pos`, `structural_element`, canonical Class I / Class II mature positions, and `tags`) via `get_pseudoseq(name).positions`, and slice pre-aligned 201-aa grooves in O(L) via `ps.pan_indices` or `ps.slice_groove(pan_201_seq)`.
2. **Keep structural gaps (`'-'`) distinct from missing/truncated residues (`'X'`).**
   - `'-'` encodes real 3D geometry that separates Class I from Class II, most prominently `HALF1:57–60` (`PEYW` closed A-pocket cap in Class I vs `----` open P1 groove end in Class II) and `HALF2:89–92` (`LQRT` in Class I vs `----` in Class II β), as well as confirmed absence of vertebrate insertions (`7A–7C`, `51A–51E`, `54A–54C`, `13A–13C`, `61B–61C`, `65A`).
3. **Pass `pan_class_insertion_counts` (or lossless `residues` / `a3m_seq`) alongside `pan_class_fixed_seq`.**
   - All major vertebrate and MS-hitlist insertions fit directly into both the native and 201-slot pan-class frames with zero overflow: bats `Ptal-N*01:01` (`MDL--`), `MyotisLucifugus-B*67:01` (`MQQPW`, PDB `8HSM`), and `RhinolophusFerrumequinum-A1` (`MEGPW`) in `51A–51E`; Tasmanian devil `Saha-UA*35:01` (`VKD` in `54A–54C`, `61B=R`), pig `SLA-3*07:01` (`EGQ` in `54A–54C`), teleost Class II α (`Carassius`/`Cyca`/`Cynoglossus`/`Satr` in `54A–54C`), dog `DLA-88*508:01` (`L155` in `65A`, PDB `5F1I`), frog `Xela-UAA` (`54A=K`, `EV` in `61B–61C`, PDB `6A2B`), chicken `Gaga-BLA` (`GPDK` in `16–19`, PDB `6KVM`), passerine songbirds (`61B`), and teleost `DAB` (`13A–13C`). Ultra-long tails and non-peptide-binding MHC-like proteins (`HLA-MICA`, `HLA-DMA`, `HLA-DMB`, `CD1`, `MR1`) stay losslessly in `insertions`, `pan_class_overflow_insertions`, `pan_class_insertion_counts`, `residues`, and `a3m_seq`.
   - `GrooveAlignment.to_pan_class_features()` exports all five nested tiers (`pocket_seq` 46, `groove_core_seq` 72, `binding_groove_seq` 87, `groove_surface_seq` 100, `seq` 201), reference pseudosequences, and the 201-int `insertion_counts` channel.
4. **Condition the peptide decoder on `mhc_class`.**
   - Even with shared 3D MHC pocket coordinates, Class I peptides are length-constrained inside closed A/F pockets whereas Class II peptides extend freely past P1/P9 through open ends.

## 3D Pocket Equivalence (HLA-A\*02:01 vs HLA-DRA\*01:01 / DRB1\*01:01)

| Pan-Class Slot | Class I (HLA-A\*02:01) | Class II (DRA / DRB1\*01:01) | NetMHCpan / NetMHCIIpan | Pocket Role |
|---|---|---|---|---|
| `HALF1:7` | `Y7` | `αQ9` | Both | A-pocket / P1-P4 rim |
| `HALF1:9` | `F9` | `αE11` | Both | B/C-pocket / P6 floor |
| `HALF1:24` | `A24` | `αF22` | Both | B-pocket / P4 floor |
| `HALF1:26,33` | `G26, F33` | `αF24, αI31` | Class II only | P1/P4 floor |
| `HALF1:56` | `G56` | `αA52` | Class II only | P1 wall |
| `HALF1:57–60` | `P57 E58 Y59 W60` | `----` (gap) | Class I (`Y59`) | **Closed Class I A-cap vs open Class II P1 end** |
| `HALF1:61` | `D61` | `αS53` | Class II only | P1 wall |
| `HALF1:66,67,69` | `K66, V67, A69` | `αG58, αA59, αA61` | Both | B/C-pocket / P4-P6 helix |
| `HALF1:73,74,76` | `T73, H74, V76` | `αV65, αD66, αA68` | Both | C/E/F-pocket / P6-P9 helix |
| `HALF1:80,81` | `T80, L81` | `αI72, αM73` | Both | F-pocket / P9 pocket |
| `HALF1:84` | `Y84` | `αR76` | Class I (`Y84`) | Closed Class I F-cap vs Class II P9 H-bond |
| `HALF2:5,7,9` | `V95, R97, Y99` | `βW9, βL11, βF13` | Both | B/C/F floor / P6-P9 floor |
| `HALF2:11`–`74` | `C101`–`C164` | `βC15`–`βC79` | Structural | Conserved G-domain disulfide (99.5% Class I, 98.1% Class II β) |
| `HALF2:22` | `G112` | `βL26` | Class II only | P4 pocket floor |
| `HALF2:24,26` | `H114, Y116` | `βE28, βC30` | Both | D/E/F floor / P4-P7 floor |
| `HALF2:45` | `W133` | `βY47` | Class II only | P7 pocket floor |
| `HALF2:55` | `T143` | `βD57` | Both | F-pocket / P9 salt bridge (T1D-associated β57) |
| `HALF2:59,61A` | `W147, A150` | `βW61, βQ64` | Class I only | E/F helix wall |
| `HALF2:63,67,70,73` | `V152, L156, Y159, T163` | `βL67, βR71, βA74, βY78` | Both | D/E/A helix / P4-P7 shared epitope |
| `HALF2:66,72A,76` | `Q155, G162, E166` | `βQ70, βT77, βH81` | Class II only | Shared epitope β70 & conserved P1 H-bond βH81 |
| `HALF2:80,81,84,85` | `R170, Y171, N174, G175` | `βV85, βG86, βF89, βT90` | Both (`81`) / II (`80,84,85`) | Class I A-pocket / Class II P1 dimorphism (βG86V) |

## Quantitative Audit Across Vertebrate Grooves

- **Disulfide conservation**: `HALF2:11`–`HALF2:74` aligns `C`–`C` in **99.45%** of Class I and **98.13%** of Class II β grooves.
- **Monotonic pan-class hotspot bucketing (`v2.25.0`, refined `v2.58.0`–`v2.59.0`)**: `_build_fixed_frame()` and `_build_pan_class_frame()` anchor every hotspot slot tuple strictly to its left-flanking IMGT column with uniform left-aligned fill across Class I and Class II. Retraining on pure peptide-presenting MHC sequences with BLOSUM62-floored PSSMs (`-4.0`) and rigid strand/helix gap-open penalties (`-18.0`) cuts internal ins+del alignment jitter by 85% across 2,350 diverse vertebrate domains. Off-boundary and rare clade-specific insertions stay in `overflow_insertions` and `pan_class_insertion_counts` at their exact anchor column instead of transposing across canonical residues, preserving a strict 100% order-preserving subsequence invariant across all grooves.
- **All-species vertebrate coverage across fixed columns (`v2.59.0`–`v2.62.0`)**: every tier from `groove_core` (72) upward explicitly models all 14 groove-facing multi-species vertebrate and MS-hitlist insertion hotspots (`7A–7C`, `51A–51E`, `54A–54C`, `61B–61C`, `65A`), while full `groove` (201) additionally captures underside `HALF2:13A–13C` and avian Class II `HALF1:16–19`, achieving zero overflow across all 39 PDB/vertebrate controls (`Ptal-N*01:01`, `MyotisLucifugus-B*67:01`, `RhinolophusFerrumequinum-A1`, `Saha-UA*35:01`, `SLA-3*07:01`, `DLA-88*508:01`, `Xela-UAA`, `Gaga-BLA`, `Carassius`/`Cyca`/`Cynoglossus` `DAA`/`DDA`, passerine `Acrocephalus`, and `Sasa`/`Acda` `DAB`).
- **Overhangs outside fixed frames (preserved losslessly in `residues` and `a3m_seq`)**:
  - `G-ALPHA2` C-overhang: mature 183 (`D`/`E`, α2→α3 linker) on **77.9%** of Class I chains (non-pocket).
  - `G-BETA` N-overhang: mature 1–4 (`GDTR`/`RDSP`/`RATP`, upstream of IMGT 1 = Pro5) on **53.2%** of Class II β chains (non-pocket).
  - `G-ALPHA` C-overhang: mature 83–84 (`T`/`NV`, C-terminal linker past R76) on **98.0%** of Class II α chains; N-overhang (`ED`) on **32.9%**.
- **Non-peptide-binding `DMA` / `DMB` / `MICA` note**: `HLA-DMA*01:01`, `HLA-DMB*01:01`, and `HLA-MICA*001:01` still align with `C11`/`C74` locked and preserve their non-canonical insertions losslessly in `residues`, `a3m_seq`, and `pan_class_insertion_counts` without bloating the peptide-presenting grid.

## Quick API Example

```python
import mhcseqs
from mhcseqs import PseudoseqBaseline, Region, Scope

# Discover available representations
for ps in mhcseqs.list_pseudoseqs(scope=Scope.PAN_CLASS):
    print(f"{ps.id:16s} {len(ps):3d} aa  {ps.description}")

# Inspect any representation's length, slots, and per-column metadata
ps = mhcseqs.get_pseudoseq(Region.BINDING_GROOVE)                            # 87 aa, pan_class
ps_c2 = mhcseqs.get_pseudoseq(Region.BINDING_GROOVE, scope=Scope.CLASS_II)   # 77 aa, class_ii
ps_flurry = mhcseqs.get_pseudoseq(PseudoseqBaseline.MHCFLURRY_39)            # 39 aa, class_i
ps.positions[0]                                                              # PseudoseqPosition(...)

# One-call extraction by allele name or Class II pair
mhcseqs.pseudoseq("HLA-A*02:01", Region.BINDING_GROOVE)                      # 87 aa
mhcseqs.pseudoseq("HLA-DRA*01:01/DRB1*04:01", Region.BINDING_GROOVE)         # 87 aa
mhcseqs.pseudoseq("HLA-DRB1*04:01", Region.BINDING_GROOVE, scope=Scope.CLASS_II)  # 77 aa (auto-pairs DRA)
mhcseqs.pseudoseq("HLA-A*02:01", PseudoseqBaseline.NETMHCPAN)                # 34 aa

# Fast deduplicated batch extraction for model training/evaluation tables
seqs = mhcseqs.pseudoseqs(
    ["HLA-A*02:01", "HLA-B*27:05", "HLA-DRA*01:01/DRB1*04:01"],
    Region.GROOVE_CORE,
)

# One-call DataFrame with full metadata, semicolon-delimited aliases, all 5 regions, and baselines
# (aligns each unique groove domain once — no repeated pseudoseq() calls)
df = mhcseqs.pseudoseqs_dataframe(
    ["HLA-A*02:01", "Mamu-A*01", "HLA-DQ2.5", "HLA-B*08:01 E76C"],
)
# Or export the full / filtered catalog:
df_all = mhcseqs.pseudoseqs_dataframe(scope=Scope.CLASS_II, functional_only=True)

# Direct extraction from raw groove sequences without a catalog
aln = mhcseqs.align_groove_to_imgt(a0201_g1, a0201_g2, mhc_class="I")
aln.pseudoseq(Region.BINDING_GROOVE)                       # 87 aa
aln.pseudoseq(Region.BINDING_GROOVE, scope=Scope.CLASS_I)  # 84 aa
```

## Pan-Class IMGT C-DOMAIN Stalk and 401-Slot Ectodomain Alignment

Starting in `v2.53.0`, `mhcseqs.imgt_c_domain` extends the pan-class alignment
to all four immunoglobulin C1-set stalk domains (`B2M`, `C-ALPHA2`, `C-ALPHA3`,
`C-BETA2`) using the official IMGT C-LIKE-DOMAIN unique numbering
([Lefranc et al. 2005](https://pubmed.ncbi.nlm.nih.gov/15572068/)) verified via
4-way 3D Kabsch Cα superposition of PDB `1HHK` (HLA-A\*02:01 α3 + human B2M)
against `1DLH` (HLA-DRA\*01:01 α2 + HLA-DRB1\*01:01 β2), `1JK8`, and `3LQZ`
(**1.38–1.57 Å** core Cα RMSD across 85–86 residues).

Across MHC Class I and Class II, the two stalk C1-set domains pair by
structural and coreceptor-docking homology rather than chain order:

| Pan-Class Stalk Role | Class I Domain | Class II Domain | Structural / Functional Role |
|---|---|---|---|
| `B2M_ALPHA2` (100 slots) | `B2M` | `C-ALPHA2` | Groove-floor support partner C1-set domain |
| `ALPHA3_BETA2` (100 slots) | `C-ALPHA3` | `C-BETA2` | Coreceptor-docking C1-set domain (CD8 on α3, CD4 on β2) |

Key structural invariants on the 100-slot `IMGT_C_DOMAIN_SLOTS` frame (zero dead
columns, `'-'` = structural gap vs `'X'` = terminal truncation):

- **Conserved core landmarks:** `1st-CYS 23` (B-strand), `CONSERVED-TRP 41`
  (`W` in α3/α2/β2, hydrophobic `L/I/V/M` in B2M), `CD-GLY 45`, `DE-ASP 85.2`,
  `E-PHE 86`, `F-TYR 102`, `2nd-CYS 104`, `FG-VAL 106`, `FG-HIS 108`,
  `G-PRO 118`, and `G-TRP 123`.
- **Class-defining structural gaps:** `C-ALPHA3` carries a 2-aa shorter AB-turn
  (`'-'` at `15–16`), and `B2M` carries a 1-aa shorter CD-strand (`'-'` at
  `45.5`, the exact `Q226` CD8 contact residue in `HLA-A*02:01`).
- **Shared CD8 / CD4 docking patch (`1AKJ` & `3T0E`):** On `ALPHA3_BETA2`, five
  atomic contact residues (`77, 78, 79, 80, 93` on strands D and E) are shared
  directly between CD8 on Class I α3 and CD4 on Class II β2, exported via
  `IMGT_PAN_CLASS_CORECEPTOR_SLOTS`.
- **Audit across 31,152 functional vertebrate stalk domains:** `C23`+`C104`
  alignment accuracy is **100.00%** on all 288 curated vertebrate B2Ms and
  **100.00%** on all intact classical IMGT/HLA and IPD-MHC stalk domains
  (99.88% `C-ALPHA3`, 99.53% `C-ALPHA2`, 99.97% `C-BETA2` across all catalog
  entries including non-classical/Class Ic alleles with mutated cysteines such
  as `Eqca-17*002:02` `C104W` and `BoLA-MIC1*001:01` `C23G`).

```python
import mhcseqs

# One-step 401-slot 4-domain pan-class ectodomain alignment (201 groove + 100 B2M_ALPHA2 + 100 ALPHA3_BETA2)
a1 = mhcseqs.align_ectodomain("HLA-A*02:01")
a2 = mhcseqs.align_ectodomain("HLA-DRB1*01:01")  # auto-pairs with DRA*01:01
assert len(a1.pan_class_fixed_seq) == 401 and len(a2.pan_class_fixed_seq) == 401

# Align the whole catalog as a DataFrame (deduplicated per unique domain sequence)
df_grooves = mhcseqs.align_catalog(region=Region.GROOVE)                              # all 5 pan-class regions (46/72/87/100/201)
df_c2_bg = mhcseqs.align_catalog(region=Region.BINDING_GROOVE, scope=Scope.CLASS_II)  # 77-aa Class II binding_groove
df_ecto = mhcseqs.align_catalog(region=Region.ECTODOMAIN, stalk_fallback="gene_consensus")
df_chains = mhcseqs.align_catalog(region=Region.CHAIN, include_b2m=True)              # B2M + alpha2 in b2m_alpha2_aligned

# Standalone B2M vs MHC-II alpha2 alignment on the same 100-slot C-DOMAIN grid
b2m_aln = mhcseqs.align_c_domain_to_imgt(mhcseqs.get_b2m_sequence("human"), "B2M")
assert len(b2m_aln.fixed_seq) == 100

# Pure sequence-only class detection (aligns against Class I and Class II profiles, picking higher score)
auto_aln = mhcseqs.align_groove_to_imgt(a2.ectodomain_record.groove1, a2.ectodomain_record.groove2, mhc_class="auto")
assert auto_aln.mhc_class == "II"
```
