# NTG OPTN–TBK1 TKM in silico triage

This repository contains the **processed data, analysis outputs, and figure source files** for a
hypothesis-generating *in silico* triage study of traditional Korean medicine (TKM)-derived
compounds at the OPTN–TBK1 interface region, in the context of normal-tension glaucoma (NTG).

> **Scope / disclaimer.** This work does **not** claim therapeutic efficacy, protein–protein
> interaction (PPI) disruption, or E50K-selective inhibition. It prioritizes *interface-adjacent
> candidate compounds* and reports methodological findings, including a blind-center grid-placement
> artifact, a glycoside size-bias case, and the limits of rigid docking for mutation-state
> selectivity. All results are computational prioritizations and require experimental validation.

## What is in this repository

```
data/
  final_tables/          Final decision table, paper Table 2 (processed), decision README
  docking_scores/        Per-pose scores with ligand efficiency
  pose_contact_metrics/  Pose/contact summary, RMSD summary, raw pose-contact table, verdicts
figures/
  Figure1..5 (PNG previews) + source_svg/ (editable vector sources)
docs/
  software_versions.txt  Exact tool versions used
  methods_notes.md       Short methods notes (grids, thresholds, definitions)
```

This repository intentionally provides **processed data and analysis files**, not every raw
docking output. Source protein structures are the experimental complexes **PDB 5EOF** (wild-type
OPTN(26–103)/TBK1 CTD) and **PDB 5EOA** (E50K), publicly available from the RCSB PDB.

## Key methodological points

- Only the residue-50 side-chain-averaged grid (identical wild-type/E50K centers) constitutes a
  controlled mutation-state comparison; independent blind-center grids were up to ~11.9 Å apart.
- Pose reproducibility = fraction of receptor systems with a low-RMSD pose cluster
  (median pairwise heavy-atom RMSD ≤ 2.0 Å).
- Ligand efficiency = docking score divided by heavy-atom count.

## Software

Python 3.12.13, Uni-Dock v1.1.3, Open Babel 3.1.0, UCSF ChimeraX 1.12. Exact versions are in
`docs/software_versions.txt`.

## Citation

Byungwoong Yoo (2026). Receptor Assembly Changes the Interpretation of Natural Product Docking at the Optineurin-TANK-Binding Kinase 1 Interface. *Perspectives on Integrative Medicine*, 5(3), 226–233. [10.56986/pim.2026.10.007](https://doi.org/10.56986/pim.2026.10.007)

This repository contains processed data and figures from an earlier stage of the study. The published paper’s computational supplement includes the pair-only and four-chain docking outputs used to compare receptor assemblies. Dataset DOI: [10.5281/zenodo.23028013](https://doi.org/10.5281/zenodo.23028013).

## License

Data and documentation are released under CC BY 4.0 (see `LICENSE`).
