# Pan-Class Joint MHC-I / MHC-II IMGT Alignment

`mhcseqs.imgt` projects both MHC Class I (`G-ALPHA1` / `G-ALPHA2`) and MHC Class II (`G-ALPHA` / `G-BETA`) peptide-binding grooves onto a single 3D-homologous peptide-presenting **193-slot** IMGT G-DOMAIN coordinate system (`IMGT_PAN_CLASS_GROOVE_SLOTS`: 99 `HALF1` slots + 94 `HALF2` slots) and a compact **97-slot** groove-lining projection (`IMGT_PAN_CLASS_BINDING_GROOVE_SLOTS`: 50 `HALF1` + 47 `HALF2`), following [Lefranc et al. (2005)](https://pubmed.ncbi.nlm.nih.gov/15936075/) and verified via Kabsch 3D superposition of PDB `1HHK` (HLA-A\*02:01) against `1DLH` (HLA-DRA\*01:01 / DRB1\*01:01), `1JK8` (HLA-DQA1\*03:01), and `3LQZ` (HLA-DPB1\*02:01).

The 193-slot / 97-slot representation (introduced in `v2.58.0`, tightening the earlier 202-slot frame) removes non-peptide-binding MHC-like bloat (`HALF1:92A` `HLA-DMA`, `HALF2:40/41/40A–40C` `CD1`/`MR1` which were 99.8% empty across peptide-presenting Class I and Class II), sharpens profile `gap_open_ins` anchors so avian `G-ALPHA2` helix-kink insertions align cleanly onto shared `HALF2:61B`, and retains only recurrent peptide-presenting vertebrate insertions (`7A`, `51A–51E`, `54A`, `61B`, `65A`).

The [groove whitepaper](whitepaper.md#comparing-homologous-groove-positions) reports the frozen November 2026 `v2.41.0` analysis on the earlier 202-slot frame.

## Verdict for Joint MHC-I / MHC-II Predictors

**Yes: `IMGT_PAN_CLASS_BINDING_GROOVE_SLOTS` (97 slots, groove-lining only) and `IMGT_PAN_CLASS_GROOVE_SLOTS` (193 slots, full aligned groove) provide two clean, nested peptide-presenting representations across Class I and Class II**, following four design rules:

1. **Choose either the compact 97-slot binding groove or the full 193-slot groove rather than narrow 34- or 46-position pseudosequences.**
   - **Both** `IMGT_PAN_CLASS_BINDING_GROOVE_SLOTS` (97 slots: 50 `HALF1` + 47 `HALF2`) and `IMGT_PAN_CLASS_GROOVE_SLOTS` (193 slots: 99 `HALF1` + 94 `HALF2`) are strict supersets of:
     - NetMHCpan-34 (`IMGT_PAN_CLASS_NETMHCPAN_SLOTS`, 34 slots),
     - MHCflurry 2.0 37-aa groove positions (`IMGT_PAN_CLASS_MHCFLURRY_37_GROOVE_SLOTS`, 36 slots; note the 37th disambiguation site for `B*44:02`/`B*44:27` is α3 mature 199 = `ALPHA3_BETA2:19` in the 4-domain ectodomain),
     - MHCflurry 39-aa (`IMGT_PAN_CLASS_MHCFLURRY_39_SLOTS`, 39 slots, adding `HALF1:16,19,21,47` and `HALF2:1`),
     - NetMHCIIpan-34 (`IMGT_PAN_CLASS_NETMHCIIPAN_SLOTS`, 34 slots),
     - the 46-slot NetMHCpan ∪ NetMHCIIpan union (`IMGT_PAN_CLASS_POCKET_SLOTS`),
     - polymorphic Class II P9/P1 floor and flanking networks omitted by narrow unions (`HALF2:33` [β37], `HALF2:34` [β38], `HALF2:54` [β56], `HALF2:56` [β58], `HALF2:57` [β59], `HALF2:58` [β60/K146], `HALF2:77` [β82/W167], `HALF2:82` [β87], `HALF2:83` [β88], `HALF1:7A`),
     - all remaining upward-facing β-sheet floor positions, inward/rim α-helix wall positions, Class I A/F-pocket caps (`HALF1:57–60`, `84`), conserved peptide-backbone H-bond, conserved `C11`–`C74` disulfide, TCR-contact, and KIR-epitope (`HALF1:76–83`) landmarks, and
     - recurrent peptide-presenting vertebrate groove insertions: DQα/I-Aα `HALF1:7A`, bat α1 3₁₀-loop `HALF1:51A–51E` (`MyotisLucifugus-B*67:01` `MQQPW`, PDB `8HSM`; `Ptal-N*01:01` `MDL`, PDB `6J2D`), avian α1 3₁₀-loop `HALF1:54A` (`Gaga-BF2*21:01` `N`), Class II β / avian α2-kink `HALF2:61B`, and canine `DLA-88*508:01` `L155` (`HALF2:65A`, PDB `5F1I`).
   - The 97-slot projection drops the ~96 positions that face downward into the Ig stalk or outward into solvent (β-sheet undersides, outer AB/BC/CD turns, and C-terminal linkers).
   - Inspect per-slot annotations (structural element, canonical Class I / Class II mature positions, pseudosequence memberships, `in_binding_groove`, and functional tags) via `pan_class_groove_slot_specs()` and map any subset to 0-based column indices with `pan_class_slot_indices(...)`.
2. **Keep structural gaps (`'-'`) distinct from missing/truncated residues (`'X'`).**
   - `'-'` encodes real 3D geometry that separates Class I from Class II, most prominently `HALF1:57–60` (`PEYW` closed A-pocket cap in Class I vs `----` open P1 groove end in Class II) and `HALF2:89–92` (`LQRT` in Class I vs `----` in Class II β), as well as confirmed absence of clade-specific insertions.
3. **Pass `pan_class_insertion_counts` (or lossless `residues` / `a3m_seq`) alongside `pan_class_fixed_seq`.**
   - Non-peptide-binding MHC-like proteins (`HLA-MICA`, `HLA-DMA`, `HLA-DMB`, `CD1`, `MR1`) still align cleanly with `C11`/`C74` locked and record their non-canonical insertions losslessly in `pan_class_overflow_insertions`, `pan_class_insertion_counts`, `residues`, and `a3m_seq` without adding dead columns to the peptide-presenting grid.
   - `GrooveAlignment.to_pan_class_features()` exports the 193-char `seq`, the 97-char `binding_groove_seq`, the 46/39/34-char reference subsets, and the 193-int `insertion_counts` channel.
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
- **Monotonic pan-class hotspot bucketing (`v2.25.0`, refined `v2.58.0`)**: `_build_fixed_frame()` and `_build_pan_class_frame()` anchor every hotspot slot tuple strictly to its left-flanking IMGT column with uniform left-aligned fill across Class I and Class II. Sharpening `gap_open_ins` to canonical loop anchors collapses 92% of avian `G-ALPHA2` kink insertions cleanly into shared `HALF2:61B`. Off-boundary insertions stay in `overflow_insertions` and `pan_class_insertion_counts` at their exact anchor column instead of transposing across canonical residues, preserving a strict 100% order-preserving subsequence invariant across all grooves.
- **Zero dead or non-peptide-bloat columns (`v2.58.0`)**: the unpopulated `HALF1:92A` column and 99.8%-empty `HALF2:40/41/40A–40C` (`CD1`/`MR1`) columns were removed from the pan-class grid; every column in both the 193-slot and 97-slot frames is empirically populated on peptide-presenting vertebrate MHC alleles.
- **Overhangs outside fixed frames (preserved losslessly in `residues` and `a3m_seq`)**:
  - `G-ALPHA2` C-overhang: mature 183 (`D`/`E`, α2→α3 linker) on **77.9%** of Class I chains (non-pocket).
  - `G-BETA` N-overhang: mature 1–4 (`GDTR`/`RDSP`/`RATP`, upstream of IMGT 1 = Pro5) on **53.2%** of Class II β chains (non-pocket).
  - `G-ALPHA` C-overhang: mature 83–84 (`T`/`NV`, C-terminal linker past R76) on **98.0%** of Class II α chains; N-overhang (`ED`) on **32.9%**.
- **Non-peptide-binding `DMA` / `DMB` / `MICA` note**: `HLA-DMA*01:01`, `HLA-DMB*01:01`, and `HLA-MICA*001:01` still align with `C11`/`C74` locked and preserve their non-canonical insertions losslessly in `residues`, `a3m_seq`, and `pan_class_insertion_counts` without bloating the peptide-presenting grid.

## Quick API Example

```python
from mhcseqs.imgt import (
    IMGT_PAN_CLASS_BINDING_GROOVE_SLOTS,
    IMGT_PAN_CLASS_MHCFLURRY_39_SLOTS,
    align_groove_to_imgt,
    pan_class_groove_slot_specs,
    pan_class_slot_indices,
)

# Class I (single chain)
c1 = align_groove_to_imgt(a0201_g1, a0201_g2, mhc_class="I")
f1 = c1.to_pan_class_features()
assert len(f1["seq"]) == 193
assert len(f1["binding_groove_seq"]) == 97
assert len(f1["pocket_seq"]) == 46
assert len(f1["mhcflurry_39_seq"]) == 39
assert len(f1["insertion_counts"]) == 193

# Class II (heterodimer)
c2 = align_groove_to_imgt(dra_g1, drb1_g2, mhc_class="II")
f2 = c2.to_pan_class_features()
assert len(f2["seq"]) == 193
assert len(f2["binding_groove_seq"]) == 97
assert len(f2["pocket_seq"]) == 46
assert len(f2["netmhciipan_34_seq"]) == 34

# Per-slot structural metadata and exact subset column indices
specs = pan_class_groove_slot_specs()
bg_indices = pan_class_slot_indices(IMGT_PAN_CLASS_BINDING_GROOVE_SLOTS)
f39_indices = pan_class_slot_indices(IMGT_PAN_CLASS_MHCFLURRY_39_SLOTS)
```

## Pan-Class IMGT C-DOMAIN Stalk and 393-Slot Ectodomain Alignment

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

# One-step 393-slot 4-domain pan-class ectodomain alignment (193 groove + 100 B2M_ALPHA2 + 100 ALPHA3_BETA2)
a1 = mhcseqs.align_ectodomain("HLA-A*02:01")
a2 = mhcseqs.align_ectodomain("HLA-DRB1*01:01")  # auto-pairs with DRA*01:01
assert len(a1.pan_class_fixed_seq) == 393 and len(a2.pan_class_fixed_seq) == 393

# Align the whole catalog as a DataFrame (deduplicated per unique domain sequence)
df_chains = mhcseqs.align_catalog(mode="chain", include_b2m=True)   # B2M + alpha2 in b2m_alpha2_aligned
df_grooves = mhcseqs.align_catalog(mode="groove")                   # paired 193-slot full & 97-slot binding grooves
df_ecto = mhcseqs.align_catalog(mode="ectodomain", stalk_fallback="gene_consensus")

# Standalone B2M vs MHC-II alpha2 alignment on the same 100-slot C-DOMAIN grid
b2m_aln = mhcseqs.align_c_domain_to_imgt(mhcseqs.get_b2m_sequence("human"), "B2M")
assert len(b2m_aln.fixed_seq) == 100

# Pure sequence-only class detection (aligns against Class I and Class II profiles, picking higher score)
auto_aln = mhcseqs.align_groove_to_imgt(a2.ectodomain_record.groove1, a2.ectodomain_record.groove2, mhc_class="auto")
assert auto_aln.mhc_class == "II"
```
