# MHC protein dataset revision 3

Revision 3 applies 22 accession-level identity decisions to the 55,719 records
in the UniProt 2026_03 source bundle. The 73-column format is unchanged.
There are 46,019 included proteins, 1,512 non-MHC exclusions and 8,188
unresolved candidates. Historical accessions and source annotations are retained.

B2CC08, B2CC09 and B2CC10 are Class II beta in both the identity and parser
columns. Q9JHN9 and A0AAX6Q318 carry the non-MHC exclusion in the identity
column. The parser columns describe the result of fitting a structural model
and can contain a fit even for an excluded protein.

For exact regeneration, use the mhcseqs v2.6.12 generator, mhcgnomes 3.41.0,
and the source files and accession curation supplied with this release. Run
the generator with `--revision 3`. The records and manifest are pinned in
`mhcseqs/mhc_protein_datasets.json`.

The same pinned enrichment generator reproduces all 14,721 rows of the
updated signal-peptide benchmark and its 14,721 mature-only controls. The
benchmark contains 8,564 Class I alpha, 2,530 Class II alpha and 3,627 Class II
beta rows. The three grouper records retain the exact annotated boundary at
residue 20 under corrected beta-chain dispatch.
