# BVDV genome curation resource

Scripts for the accession-audited BVDV genome curation resource, version 1.8.0.

Dataset archive: https://doi.org/10.5281/zenodo.20056093

Dataset landing page: https://zenodo.org/records/20056093

## Contents

- accession-level public resource construction and reconciliation
- region extraction and region-tree preparation
- restricted BVDV-1 E2/NS4B placement/refusal-rule pilot
- manuscript figure source-table and figure generation

These scripts document the release workflow. They are not packaged as a clinical or field-use subtype caller, diagnostic assay, or surveillance service.

## Data Boundary

Raw INSDC/GenBank FASTA files, alignments, reads, and private project directories are not part of this repository. Primary records should be retrieved from the source databases using the accessions listed in the Zenodo archive.

Suggested local layout:

```text
data/
  BVDV_global_library_v1_8_publication_resource_2026-05-04/
outputs/
scratch/
tools/
```

For a fresh machine, check `--resource-dir`, `--outdir`, and external-tool paths before rerunning. The frozen tables and derived tree files are archived in Zenodo.

## Minimal Check

```powershell
python scripts/validate_public_code_release.py
```

## Citation

Please cite the dataset DOI above when using this release.
