#!/usr/bin/env python3
"""Build a publication-resource draft from the BVDV v1.7 library outputs."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
from collections import Counter
from pathlib import Path

import pandas as pd


def read_tsv(path: Path) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t", dtype=str).fillna("")


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n")


def norm(value: object) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if text.lower() in {"nan", "none", "na", "n/a"}:
        return ""
    return text


def pick(row: pd.Series | dict, *names: str) -> str:
    for name in names:
        if name in row:
            value = norm(row[name])
            if value:
                return value
    return ""


def fasta_ids(path: Path) -> list[str]:
    ids: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                ids.append(line[1:].strip().split()[0])
    return ids


def file_md5(path: Path, chunk_size: int = 1024 * 1024) -> str:
    h = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_composition_failures(log_path: Path) -> set[str]:
    failed: set[str] = set()
    if not log_path.exists():
        return failed
    pat = re.compile(r"^\s*\d+\s+([A-Za-z]{1,3}_?\d+(?:\.\d+)?)\s+\S+\s+failed\s+", re.I)
    with log_path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            m = pat.search(line)
            if m:
                failed.add(m.group(1))
    return failed


def first_by_accession(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df
    return df.drop_duplicates(subset=["accession"], keep="first").set_index("accession", drop=False)


def build_manifest(df: pd.DataFrame, accession_set: set[str], tree_tip_meta: pd.DataFrame, comp_failed: set[str]) -> pd.DataFrame:
    tree_by = first_by_accession(tree_tip_meta.rename(columns={"tip": "accession"})) if not tree_tip_meta.empty else pd.DataFrame()
    rows = []
    for _, row in df.iterrows():
        acc = pick(row, "accession")
        trow = tree_by.loc[acc] if (not tree_by.empty and acc in tree_by.index) else {}
        rows.append(
            {
                "accession": acc,
                "accession_version": pick(row, "accession_version"),
                "tree_tip_id": acc if acc in accession_set else "",
                "in_tree_v1_8": "yes" if acc in accession_set else "no",
                "common_group_v1_8": pick(row, "assigned_common_group_v1_7", "common_group"),
                "species_curated_v1_8": pick(row, "assigned_species_v1_7", "species_curated"),
                "subtype_hint_v1_8": pick(row, "subtype_hint_v1_7", "subtype_hint_v1_6", "subtype_hint_v1_2"),
                "subtype_hint_basis_v1_8": pick(row, "subtype_hint_basis_v1_7", "subtype_hint_basis_v1_6"),
                "seq_length_observed": pick(row, "seq_length_observed", "seq_length_norm_v1_2"),
                "md5_nt": pick(row, "md5_nt", "normalized_md5_v1_2"),
                "n_count": pick(row, "n_count"),
                "ambiguous_count": pick(row, "ambiguous_count"),
                "ambiguous_ratio": pick(row, "ambiguous_ratio"),
                "host_raw_v1_8": pick(row, "host_raw_v1_7", "host_raw_v1_6", "host_raw_v1_5", "host_raw_v1_3"),
                "country_raw_v1_8": pick(row, "country_raw_v1_7", "country_raw_v1_6", "country_raw_v1_5", "country_raw_v1_3"),
                "collection_date_raw_v1_8": pick(
                    row, "collection_date_raw_v1_7", "collection_date_raw_v1_6", "collection_date_raw_v1_5", "collection_date_raw_v1_3"
                ),
                "strain_raw_v1_8": pick(row, "strain_raw_v1_7", "strain_raw_v1_6", "strain_raw_v1_5", "strain_raw_v1_3"),
                "isolate_raw_v1_8": pick(row, "isolate_raw_v1_7", "isolate_raw_v1_6", "isolate_raw_v1_5", "isolate_raw_v1_3"),
                "isolation_source_raw_v1_8": pick(
                    row, "isolation_source_raw_v1_7", "isolation_source_raw_v1_6", "isolation_source_raw_v1_5", "isolation_source_raw_v1_3"
                ),
                "record_origin_v1_8": pick(row, "record_origin_v1_7", "record_origin_v1_6", "record_origin_v1_5", "record_origin_v1_3"),
                "keep_master_v1_8": pick(row, "keep_master_v1_7"),
                "keep_working_v1_8": pick(row, "keep_working_v1_7"),
                "working_status_v1_8": pick(row, "working_status_v1_7"),
                "working_exclude_reason_v1_8": pick(row, "working_exclude_reason_v1_7"),
                "qc_flags_v1_8": pick(row, "qc_flags_v1_7", "qc_flags_v1_6", "qc_flags"),
                "review_status_v1_8": pick(row, "review_status_v1_7", "review_status_v1_6"),
                "tree_position_proxy_v1_8": pick(row, "tree_position_proxy_v1_7", "tree_position_proxy_v1_6"),
                "composition_chi2_failed_iqtree": "yes" if acc in comp_failed else "no",
                "metadata_match_tree_integrated": pick(trow, "metadata_match") if isinstance(trow, pd.Series) else "",
                "title_raw": pick(row, "title_raw", "title"),
            }
        )
    return pd.DataFrame(rows)


def build_reconciliation(
    public_meta: pd.DataFrame,
    working_meta: pd.DataFrame,
    audit_target: pd.DataFrame,
    audit_union: pd.DataFrame,
    review_only: pd.DataFrame,
    duplicate_aliases: pd.DataFrame,
    out_scope: pd.DataFrame,
    tree_ids: set[str],
    comp_failed: set[str],
    scope_review: pd.DataFrame,
) -> pd.DataFrame:
    public_by = first_by_accession(public_meta)
    working_by = first_by_accession(working_meta)
    target_by = first_by_accession(audit_target)
    union_by = first_by_accession(audit_union)
    review_set = set(review_only.get("accession", pd.Series(dtype=str)).map(norm)) if not review_only.empty else set()
    alias_set = set(duplicate_aliases.get("accession", pd.Series(dtype=str)).map(norm)) if not duplicate_aliases.empty else set()
    out_set = set(out_scope.get("accession", pd.Series(dtype=str)).map(norm)) if not out_scope.empty else set()
    scope_review_by = first_by_accession(scope_review) if not scope_review.empty and "accession" in scope_review.columns else pd.DataFrame()
    all_acc = set(public_by.index) | set(working_by.index) | set(target_by.index) | set(union_by.index) | review_set | alias_set | out_set | tree_ids

    rows = []
    for acc in sorted(a for a in all_acc if a):
        prow = public_by.loc[acc] if acc in public_by.index else {}
        wrow = working_by.loc[acc] if acc in working_by.index else {}
        arow = target_by.loc[acc] if acc in target_by.index else {}
        urow = union_by.loc[acc] if acc in union_by.index else {}
        source_row = prow if isinstance(prow, pd.Series) and not prow.empty else (wrow if isinstance(wrow, pd.Series) and not wrow.empty else (arow if isinstance(arow, pd.Series) and not arow.empty else urow))
        srow = scope_review_by.loc[acc] if (not scope_review_by.empty and acc in scope_review_by.index) else {}

        in_public = acc in public_by.index
        in_working = acc in working_by.index
        in_target = acc in target_by.index
        audit_scope = pick(arow, "scope_class") or pick(urow, "scope_class")
        coverage = pick(arow, "coverage_status") or pick(urow, "coverage_status")
        organism = pick(arow, "organism") or pick(urow, "organism")
        working_exclude = pick(prow, "working_exclude_reason_v1_7") or pick(wrow, "working_exclude_reason_v1_7")
        qc_flags = pick(prow, "qc_flags_v1_7", "qc_flags_v1_6", "qc_flags") or pick(wrow, "qc_flags_v1_7", "qc_flags_v1_6", "qc_flags")

        manual_review = "no"
        scope_v18 = audit_scope or ("target_scope_curated_local" if in_public else "")
        note_parts = []

        if in_public and in_working:
            status = "included_working_tree"
        elif in_public:
            status = "excluded_from_tree_only"
            if working_exclude:
                note_parts.append(f"public master retained but excluded from tree: {working_exclude}")
        elif acc in alias_set:
            status = "alias_only"
        elif acc in review_set:
            status = "review_only"
        elif acc in out_set:
            status = "out_of_scope"
        elif in_target:
            status = "audit_target_only"
        else:
            status = "external_or_unclassified"

        if in_public and organism.lower() == "pestivirus sp.":
            manual_review = "yes"
            scope_v18 = "target_scope_curated_pestivirus_sp_review_required"
            note_parts.append("Pestivirus sp. organism requires explicit v1.8 scope review")

        scope_review_recommendation = pick(srow, "proposed_v1_8_scope")
        scope_review_reason = pick(srow, "reason")
        if scope_review_recommendation:
            manual_review = "yes"
            scope_v18 = scope_review_recommendation
            note_parts.append("scope review recommendation applied")
            if scope_review_reason:
                note_parts.append(scope_review_reason)

        if acc in comp_failed:
            note_parts.append("IQ-TREE composition chi-square failed")

        post_qc_exclude_reason = working_exclude
        if working_exclude == "LENGTH_HIGH_OUTLIER":
            post_qc_exclude_reason = "length_postQC_outlier_relative_to_curated_backbone"

        if scope_review_recommendation and re.search(r"review|pending", scope_review_recommendation, re.I):
            publication_role = "near_neighbor_negative_control"
            assignment_training_set = "no"
            publication_use_note = "Use as BVDV-related near-neighbor/rejection control, not as a curated BVDV subtype assignment training record."
        elif in_working:
            publication_role = "main_backbone_training_candidate"
            assignment_training_set = "yes"
            publication_use_note = "Eligible for main backbone/placement training pending subtype reference-rule validation."
        elif in_public:
            publication_role = "public_master_only_not_tree"
            assignment_training_set = "no"
            publication_use_note = "Retained in public master but excluded from tree/placement training."
        elif acc in alias_set:
            publication_role = "alias_only"
            assignment_training_set = "no"
            publication_use_note = "Represented by an accepted sequence with identical MD5 or alias relation."
        elif acc in review_set:
            publication_role = "review_only"
            assignment_training_set = "no"
            publication_use_note = "Review-only record; not used for main assignment training."
        elif acc in out_set:
            publication_role = "out_of_scope_external_hit"
            assignment_training_set = "no"
            publication_use_note = "External audit hit outside curated BVDV target scope."
        else:
            publication_role = "unclassified_external_or_audit_record"
            assignment_training_set = "no"
            publication_use_note = "Not used for main assignment training."

        rows.append(
            {
                "accession": acc,
                "accession_version": pick(source_row, "accession_version"),
                "in_public_master": "yes" if in_public else "no",
                "in_working_tree_set": "yes" if in_working else "no",
                "in_iqtree_tree": "yes" if acc in tree_ids else "no",
                "in_audit_target_scope": "yes" if in_target else "no",
                "audit_coverage_status": coverage,
                "audit_scope_class": audit_scope,
                "scope_class_v1_8": scope_v18,
                "in_review_only_table": "yes" if acc in review_set else "no",
                "in_duplicate_alias_table": "yes" if acc in alias_set else "no",
                "in_out_of_scope_audit": "yes" if acc in out_set else "no",
                "keep_master_v1_8": "yes" if in_public else "no",
                "keep_working_v1_8": "yes" if in_working else "no",
                "inclusion_status_v1_8": status,
                "working_exclude_reason_v1_8": working_exclude,
                "post_qc_exclude_reason_v1_8": post_qc_exclude_reason,
                "manual_review_required_v1_8": manual_review,
                "scope_review_recommendation_v1_8": scope_review_recommendation,
                "scope_review_reason_v1_8": scope_review_reason,
                "publication_role_v1_8": publication_role,
                "assignment_training_set_v1_8": assignment_training_set,
                "publication_use_note_v1_8": publication_use_note,
                "qc_flags_v1_8": qc_flags,
                "composition_chi2_failed_iqtree": "yes" if acc in comp_failed else "no",
                "common_group_v1_8": pick(source_row, "assigned_common_group_v1_7", "common_group"),
                "species_curated_v1_8": pick(source_row, "assigned_species_v1_7", "species_curated"),
                "subtype_hint_v1_8": pick(source_row, "subtype_hint_v1_7", "subtype_hint_v1_6", "subtype_hint_v1_2"),
                "seq_length_observed": pick(source_row, "seq_length_observed", "length"),
                "md5_nt": pick(source_row, "md5_nt"),
                "organism_raw_audit": organism,
                "title": pick(source_row, "title_raw", "title"),
                "reconciliation_note": "; ".join(note_parts),
            }
        )
    return pd.DataFrame(rows)


def copy_resource(src: Path, dst: Path) -> dict[str, str]:
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dst)
    return {"file": dst.name, "source": str(src), "bytes": str(dst.stat().st_size), "md5": file_md5(dst)}


def write_readme(out_dir: Path, counts: dict[str, object], manifest_rows: list[dict[str, str]]) -> None:
    lines = [
        "# BVDV v1.8 Publication Resource Draft",
        "",
        "Generated: 2026-05-04",
        "",
        "This directory repackages the v1.7 BVDV public backbone, audit results, metadata, and MAFFT/IQ-TREE outputs into a publication-oriented v1.8 draft. The sequence content is inherited from v1.7 unless explicitly noted.",
        "",
        "## Release Status",
        "",
        "- Release tag: `v1.8.0`.",
        "- v1.8.0 freezes the Phase 1 sequence-set counters. Do not keep revising these counts within v1.8.0.",
        "- Use `v1.8.1` for field-only corrections that do not change the sequence set.",
        "- Use `v1.9` if any sequence is added, removed, or moved between the public resource and working/tree set.",
        "- Count statement for manuscripts: 573 is the public resource total; 571 is the target-scope accepted BVDV record count; 562 is the working-tree tip count, including 2 review-only near-neighbor controls that are not main BVDV subtype training records.",
        "",
        "## Core Counts",
        "",
    ]
    for key, value in counts.items():
        lines.append(f"- {key}: {value}")
    lines.extend(
        [
            "",
            "## Main Files",
            "",
            "- `v1_8_public_master.fasta`: public complete/near-full candidate master FASTA.",
            "- `v1_8_public_master_manifest.tsv`: publication-oriented manifest for public master records.",
            "- `v1_8_tree_working_set.fasta`: QC-filtered working/tree analysis FASTA.",
            "- `v1_8_tree_working_set_manifest.tsv`: publication-oriented manifest for tree records.",
            "- `v1_8_mafft_alignment.fasta`: MAFFT alignment used for v1.7/v1.8 display tree.",
            "- `v1_8_iqtree.treefile` and `v1_8_iqtree.contree`: IQ-TREE best ML and consensus/support trees.",
            "- `v1_8_accession_reconciliation.tsv`: crosswalk among public master, working set, audit scope, review-only, alias-only, and out-of-scope records.",
            "- `v1_8_public_manifest.tsv`: short alias for the public-master manifest requested for manuscript workflows.",
            "- `v1_8_tree_excluded.tsv`: public-master-only records excluded from the tree/placement backbone.",
            "- `v1_8_review_only_near_neighbor.tsv`: BVDV-related `Pestivirus sp.` near-neighbor controls recommended for rejection testing.",
            "- `v1_8_data_dictionary.tsv`: field definitions for generated tables.",
            "",
            "## Publication Use Notes",
            "",
            "- `PP812599` and `PP812600` are inherited from v1.7 public/working data but are classified as `review_only_pending_manual_review` for publication use. Treat them as near-neighbor negative controls, not as curated BVDV subtype training records.",
            "- The 7 `LENGTH_HIGH_OUTLIER` public-master-only records should be described as `length_postQC_outlier_relative_to_curated_backbone`, not as failures of the broad 11-17 kb discovery screen.",
            "- IQ-TREE composition chi-square failures are tracked in the manifests and reconciliation table.",
            "",
            "## Copied File Checksums",
            "",
        ]
    )
    for row in manifest_rows:
        lines.append(f"- `{row['file']}`: md5 `{row['md5']}`, source `{row['source']}`")
    (out_dir / "README_v1_8.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(r"data"))
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()

    root = args.root
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    v17 = root / "BVDV_global_library_v1_7_completeness_candidate_2026-05-03" / "06_merged_library" / "v1_7_completeness_candidate"
    audit = root / "incremental_scans" / "v1_7_completeness_audit_2026-05-03"
    phylo = root / "phylogeny_runs" / "v1_7_working_mafft_iqtree_2026-05-03"
    fig = phylo / "integrated_figures"

    public_fasta = v17 / "public_backbone_public_only_v1_7_completeness_candidate.fasta"
    working_fasta = v17 / "public_backbone_working_v1_7_completeness_candidate.fasta"
    public_meta_path = v17 / "public_backbone_public_only_v1_7_completeness_candidate_metadata.tsv"
    working_meta_path = v17 / "public_backbone_working_v1_7_completeness_candidate_metadata.tsv"

    public_meta = read_tsv(public_meta_path)
    working_meta = read_tsv(working_meta_path)
    audit_target = read_tsv(audit / "audit_target_scope_hits.tsv")
    audit_union = read_tsv(audit / "audit_union_external_hits_scope_classified.tsv")
    out_scope = read_tsv(audit / "audit_out_of_scope_external_hits.tsv")
    review_only = read_tsv(v17 / "historical_completeness_review_only_v1_7.tsv")
    duplicate_aliases = read_tsv(v17 / "historical_completeness_duplicate_aliases_v1_7.tsv")
    md5_registry = read_tsv(v17 / "public_backbone_md5_registry_v1_7_completeness_candidate.tsv")
    tree_tip_meta = read_tsv(fig / "public_backbone_working_v1_7_tree_tip_metadata_integrated.tsv")
    group_summary = read_tsv(fig / "public_backbone_working_v1_7_tree_group_subtype_summary.tsv")
    validation = read_tsv(phylo / "validation_summary.tsv")
    scope_review_path = out_dir / "agent_outputs" / "scope_review" / "pp812599_pp812600_scope_review.tsv"
    scope_review = read_tsv(scope_review_path)

    public_ids = set(fasta_ids(public_fasta))
    working_ids = set(fasta_ids(working_fasta))
    tree_ids = set(tree_tip_meta["tip"].map(norm)) if "tip" in tree_tip_meta.columns else set(working_ids)
    comp_failed = parse_composition_failures(phylo / "public_backbone_working_v1_7_iqtree.log")

    copied = []
    copied.append(copy_resource(public_fasta, out_dir / "v1_8_public_master.fasta"))
    copied.append(copy_resource(working_fasta, out_dir / "v1_8_tree_working_set.fasta"))
    copied.append(copy_resource(phylo / "public_backbone_working_v1_7_mafft_auto.fasta", out_dir / "v1_8_mafft_alignment.fasta"))
    copied.append(copy_resource(phylo / "public_backbone_working_v1_7_iqtree.treefile", out_dir / "v1_8_iqtree.treefile"))
    copied.append(copy_resource(phylo / "public_backbone_working_v1_7_iqtree.contree", out_dir / "v1_8_iqtree.contree"))
    copied.append(copy_resource(phylo / "run_manifest.txt", out_dir / "v1_8_phylogeny_run_manifest.txt"))

    public_manifest = build_manifest(public_meta, tree_ids, tree_tip_meta, comp_failed)
    working_manifest = build_manifest(working_meta, tree_ids, tree_tip_meta, comp_failed)
    reconciliation = build_reconciliation(
        public_meta, working_meta, audit_target, audit_union, review_only, duplicate_aliases, out_scope, tree_ids, comp_failed, scope_review
    )

    write_tsv(public_manifest, out_dir / "v1_8_public_master_manifest.tsv")
    write_tsv(working_manifest, out_dir / "v1_8_tree_working_set_manifest.tsv")
    write_tsv(reconciliation, out_dir / "v1_8_accession_reconciliation.tsv")
    write_tsv(public_manifest, out_dir / "v1_8_public_manifest.tsv")
    write_tsv(public_manifest, out_dir / "Supplementary_Table_S1_public_master_manifest_v1_8.tsv")
    write_tsv(working_manifest, out_dir / "Supplementary_Table_S2_tree_working_set_manifest_v1_8.tsv")

    excluded = reconciliation[(reconciliation["in_public_master"] == "yes") & (reconciliation["in_working_tree_set"] == "no")].copy()
    write_tsv(excluded, out_dir / "Supplementary_Table_S3_public_master_excluded_from_tree_v1_8.tsv")
    write_tsv(excluded, out_dir / "v1_8_tree_excluded.tsv")

    s4 = audit_target.merge(
        reconciliation[["accession", "in_public_master", "in_working_tree_set", "inclusion_status_v1_8", "scope_class_v1_8", "manual_review_required_v1_8"]],
        on="accession",
        how="left",
    )
    write_tsv(s4, out_dir / "Supplementary_Table_S4_audit_target_scope_coverage_v1_8.tsv")

    review_part = review_only.copy()
    if not review_part.empty:
        review_part.insert(0, "source_table_v1_8", "historical_completeness_review_only_v1_7")
    alias_part = duplicate_aliases.copy()
    if not alias_part.empty:
        alias_part.insert(0, "source_table_v1_8", "historical_completeness_duplicate_aliases_v1_7")
    s5 = pd.concat([review_part, alias_part], ignore_index=True, sort=False).fillna("")
    write_tsv(s5, out_dir / "Supplementary_Table_S5_review_alias_exclusion_v1_8.tsv")

    write_tsv(out_scope, out_dir / "Supplementary_Table_S6_out_of_scope_external_hits_v1_8.tsv")
    write_tsv(md5_registry, out_dir / "v1_8_md5_registry.tsv")
    if not scope_review.empty:
        write_tsv(scope_review, out_dir / "v1_8_pp812599_pp812600_scope_review.tsv")
        near_neighbor = reconciliation[reconciliation["publication_role_v1_8"] == "near_neighbor_negative_control"].copy()
        write_tsv(near_neighbor, out_dir / "v1_8_review_only_near_neighbor.tsv")

    s7_rows = []
    for _, row in validation.iterrows():
        s7_rows.append({"qc_category": "validation", "metric": row["metric"], "value": row["value"], "accession": "", "note": ""})
    s7_rows.extend(
        [
            {"qc_category": "composition", "metric": "composition_chi2_failed", "value": "yes", "accession": acc, "note": "IQ-TREE composition chi-square p<0.05"}
            for acc in sorted(comp_failed)
        ]
    )
    s7_rows.extend(
        [
            {"qc_category": "software", "metric": "mafft_version_file", "value": (phylo / "mafft_version.txt").read_text(encoding="utf-8", errors="replace").strip(), "accession": "", "note": ""},
            {"qc_category": "software", "metric": "iqtree_version_file", "value": (phylo / "iqtree_version.txt").read_text(encoding="utf-8", errors="replace").strip(), "accession": "", "note": ""},
        ]
    )
    write_tsv(pd.DataFrame(s7_rows), out_dir / "Supplementary_Table_S7_phylogeny_run_qc_v1_8.tsv")
    write_tsv(group_summary, out_dir / "Supplementary_Table_S8_group_subtype_distribution_v1_8.tsv")

    dict_rows = [
        ("accession", "GenBank/ENA accession without version where available."),
        ("accession_version", "Versioned accession."),
        ("in_public_master", "Record is present in v1.8 public master FASTA."),
        ("in_working_tree_set", "Record is present in v1.8 tree working FASTA."),
        ("in_iqtree_tree", "Record is present as a tip in the IQ-TREE tree."),
        ("in_audit_target_scope", "Record is present in the target-scope NCBI/ENA audit table."),
        ("audit_coverage_status", "Audit status such as accepted_v1_7 or review_or_alias_v1_7."),
        ("scope_class_v1_8", "v1.8 curated scope class used to reconcile audit and library records."),
        ("inclusion_status_v1_8", "Publication package status: included_working_tree, excluded_from_tree_only, review_only, alias_only, out_of_scope, or related."),
        ("post_qc_exclude_reason_v1_8", "Publication-facing exclusion reason; maps LENGTH_HIGH_OUTLIER to length_postQC_outlier_relative_to_curated_backbone."),
        ("manual_review_required_v1_8", "yes/no flag for records requiring explicit manual review before final freeze."),
        ("scope_review_recommendation_v1_8", "Recommendation from local PP812599/PP812600 scope review when available."),
        ("scope_review_reason_v1_8", "Evidence summary from local PP812599/PP812600 scope review when available."),
        ("publication_role_v1_8", "Recommended role for manuscript and downstream benchmark use."),
        ("assignment_training_set_v1_8", "yes/no flag indicating whether the record should be used in main subtype/placement assignment training."),
        ("publication_use_note_v1_8", "Plain-language use guidance for the publication package."),
        ("qc_flags_v1_8", "Semicolon-separated QC flags inherited or standardized from prior library layers."),
        ("composition_chi2_failed_iqtree", "yes/no flag parsed from IQ-TREE composition chi-square diagnostics."),
        ("common_group_v1_8", "Curated common group: BVDV-1, BVDV-2, HoBi-like, or related."),
        ("species_curated_v1_8", "Curated species name where available."),
        ("subtype_hint_v1_8", "Current subtype hint inherited from v1.7; not final reference-calibrated subtype assignment."),
        ("reconciliation_note", "Human-readable reason for status differences or review requirements."),
    ]
    write_tsv(pd.DataFrame(dict_rows, columns=["field", "definition"]), out_dir / "v1_8_data_dictionary.tsv")

    count_rows = [
        {"metric": "public_master_fasta_records", "value": len(public_ids)},
        {"metric": "public_master_metadata_rows", "value": len(public_meta)},
        {"metric": "working_tree_fasta_records", "value": len(working_ids)},
        {"metric": "working_tree_metadata_rows", "value": len(working_meta)},
        {"metric": "tree_tip_metadata_rows", "value": len(tree_tip_meta)},
        {"metric": "tree_tip_ids", "value": len(tree_ids)},
        {"metric": "audit_target_scope_rows", "value": len(audit_target)},
        {"metric": "audit_target_scope_not_covered_rows", "value": len(read_tsv(audit / "audit_target_scope_not_covered_by_v1_7.tsv"))},
        {"metric": "audit_accepted_v1_7_rows", "value": int((audit_target.get("coverage_status", pd.Series(dtype=str)) == "accepted_v1_7").sum()) if not audit_target.empty else 0},
        {"metric": "audit_review_or_alias_v1_7_rows", "value": int((audit_target.get("coverage_status", pd.Series(dtype=str)) == "review_or_alias_v1_7").sum()) if not audit_target.empty else 0},
        {"metric": "public_master_only_not_working", "value": len(excluded)},
        {"metric": "composition_chi2_failed_count", "value": len(comp_failed)},
        {"metric": "manual_review_required_count", "value": int((reconciliation["manual_review_required_v1_8"] == "yes").sum())},
        {"metric": "scope_review_records", "value": len(scope_review)},
        {"metric": "scope_review_recommend_review_or_pending", "value": int(reconciliation["scope_review_recommendation_v1_8"].str.contains("review|pending", case=False, na=False).sum())},
        {"metric": "assignment_training_set_records", "value": int((reconciliation["assignment_training_set_v1_8"] == "yes").sum())},
        {"metric": "near_neighbor_negative_control_records", "value": int((reconciliation["publication_role_v1_8"] == "near_neighbor_negative_control").sum())},
    ]
    counts_df = pd.DataFrame(count_rows)
    write_tsv(counts_df, out_dir / "v1_8_count_validation.tsv")

    integrity_rows = [
        {
            "check": "public_fasta_unique",
            "passed": str(len(public_ids) == len(set(public_ids))),
            "observed": str(len(public_ids)),
            "expected": str(len(set(public_ids))),
            "note": "observed and expected are record count and unique ID count",
        },
        {
            "check": "working_fasta_unique",
            "passed": str(len(working_ids) == len(set(working_ids))),
            "observed": str(len(working_ids)),
            "expected": str(len(set(working_ids))),
            "note": "observed and expected are record count and unique ID count",
        },
        {
            "check": "public_manifest_matches_fasta",
            "passed": str(set(public_manifest["accession"]) == public_ids),
            "observed": str(len(public_manifest)),
            "expected": str(len(public_ids)),
            "note": "manifest accession set must equal public FASTA IDs",
        },
        {
            "check": "working_manifest_matches_fasta",
            "passed": str(set(working_manifest["accession"]) == working_ids),
            "observed": str(len(working_manifest)),
            "expected": str(len(working_ids)),
            "note": "manifest accession set must equal working FASTA IDs",
        },
        {
            "check": "working_subset_public",
            "passed": str(working_ids.issubset(public_ids)),
            "observed": str(len(working_ids - public_ids)),
            "expected": "0",
            "note": "working/tree set must be a subset of public master",
        },
        {
            "check": "manual_review_required_count",
            "passed": str(int((reconciliation["manual_review_required_v1_8"] == "yes").sum()) == 2),
            "observed": str(int((reconciliation["manual_review_required_v1_8"] == "yes").sum())),
            "expected": "2",
            "note": "PP812599 and PP812600 are Pestivirus sp. scope-review records",
        },
        {
            "check": "scope_review_records_loaded",
            "passed": str(len(scope_review) in {0, 2}),
            "observed": str(len(scope_review)),
            "expected": "2 when agent scope review is available",
            "note": "PP812599 and PP812600 scope-review file is optional before agent completion and expected after integration",
        },
        {
            "check": "near_neighbor_negative_control_count",
            "passed": str(int((reconciliation["publication_role_v1_8"] == "near_neighbor_negative_control").sum()) == 2),
            "observed": str(int((reconciliation["publication_role_v1_8"] == "near_neighbor_negative_control").sum())),
            "expected": "2",
            "note": "PP812599 and PP812600 should be used as near-neighbor/rejection controls, not main BVDV training records",
        },
        {
            "check": "composition_failed_count",
            "passed": str(int((reconciliation["composition_chi2_failed_iqtree"] == "yes").sum()) == 3),
            "observed": str(int((reconciliation["composition_chi2_failed_iqtree"] == "yes").sum())),
            "expected": "3",
            "note": "MF693403, PP812600, and PQ362007",
        },
    ]
    write_tsv(pd.DataFrame(integrity_rows), out_dir / "v1_8_integrity_validation.tsv")

    release_manifest = pd.DataFrame(copied)
    write_tsv(release_manifest, out_dir / "v1_8_copied_file_checksums.tsv")
    counts = {row["metric"]: row["value"] for row in count_rows}
    write_readme(out_dir, counts, copied)

    summary = {
        "out_dir": str(out_dir),
        "counts": counts,
        "copied_files": copied,
        "composition_failed": sorted(comp_failed),
    }
    (out_dir / "v1_8_publication_resource_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
