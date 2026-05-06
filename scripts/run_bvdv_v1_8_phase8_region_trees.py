#!/usr/bin/env python3
"""Run Phase 8 MAFFT/IQ-TREE region trees and validation for BVDV v1.8."""

from __future__ import annotations

import argparse
import os
import re
import subprocess
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import Phylo, SeqIO
from Bio.SeqRecord import SeqRecord


DEFAULT_REGIONS = ["ns5b", "ns5a", "e2", "ns4b"]
DATE_TAG = "2026-05-04"


def norm(value: object) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if text.lower() in {"nan", "none", "na", "n/a"}:
        return ""
    return text


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str).fillna("")


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n")


def parse_header(header: str) -> dict[str, str]:
    parts = header.split("|")
    out = {"accession": parts[0], "original_id": header}
    if len(parts) > 1 and "=" not in parts[1]:
        out["region_id"] = parts[1]
    for part in parts[1:]:
        if "=" in part:
            key, value = part.split("=", 1)
            out[key] = value
    return out


def source_fasta(resource_dir: Path, region_id: str) -> Path:
    if region_id == "cds_polyprotein":
        return resource_dir / "region_fastas_v1_8" / "cds_polyprotein_v1_8.fasta"
    return resource_dir / "region_fastas_v1_8_coordinate_assisted" / f"{region_id}_coordinate_assisted_v1_8.fasta"


def build_training_fastas(resource_dir: Path, run_dir: Path, regions: list[str]) -> pd.DataFrame:
    rows: list[dict[str, str]] = []
    input_dir = run_dir / "inputs"
    input_dir.mkdir(parents=True, exist_ok=True)
    for region_id in regions:
        fasta = source_fasta(resource_dir, region_id)
        selected: list[SeqRecord] = []
        for rec in SeqIO.parse(str(fasta), "fasta"):
            parsed = parse_header(rec.id)
            if parsed.get("training") != "yes":
                continue
            accession = parsed["accession"]
            new = SeqRecord(rec.seq, id=accession, name=accession, description="")
            selected.append(new)
            rows.append(
                {
                    "region_id": region_id,
                    "accession": accession,
                    "phase8_tip_id": accession,
                    "original_fasta_id": rec.id,
                    "source_fasta": str(fasta),
                    "common_group_v1_8": parsed.get("group", ""),
                    "subtype_hint_v1_8": parsed.get("hint", ""),
                    "training": parsed.get("training", ""),
                    "coordinate_status": parsed.get("status", "phase6_explicit_or_cds"),
                    "sequence_length": str(len(rec.seq)),
                }
            )
        out_fasta = input_dir / f"{region_id}_training_v1_8.fasta"
        SeqIO.write(selected, str(out_fasta), "fasta")
    meta = pd.DataFrame(rows)
    write_tsv(meta, run_dir / "v1_8_phase8_region_input_metadata.tsv")
    return meta


def run_command(cmd: list[str], stdout_path: Path | None = None, stderr_path: Path | None = None, cwd: Path | None = None) -> int:
    stdout_handle = stdout_path.open("w", encoding="utf-8") if stdout_path else subprocess.PIPE
    stderr_handle = stderr_path.open("w", encoding="utf-8") if stderr_path else subprocess.STDOUT
    try:
        completed = subprocess.run(cmd, stdout=stdout_handle, stderr=stderr_handle, cwd=str(cwd) if cwd else None, text=True)
        return completed.returncode
    finally:
        if stdout_path:
            stdout_handle.close()
        if stderr_path:
            stderr_handle.close()


def run_mafft(mafft: Path, input_fasta: Path, alignment_fasta: Path, log_path: Path, threads: str) -> dict[str, str]:
    cmd_text = f'"{mafft}" --thread {threads} --auto "{input_fasta}"'
    with alignment_fasta.open("w", encoding="utf-8") as stdout, log_path.open("w", encoding="utf-8") as stderr:
        completed = subprocess.run(
            [str(mafft), "--thread", threads, "--auto", str(input_fasta)],
            stdout=stdout,
            stderr=stderr,
            text=True,
        )
    return {"command": cmd_text, "returncode": str(completed.returncode)}


def run_iqtree(iqtree: Path, alignment_fasta: Path, prefix: Path, threads: str, bootstrap: int, seed: int) -> dict[str, str]:
    cmd = [
        str(iqtree),
        "-s",
        str(alignment_fasta),
        "-st",
        "DNA",
        "-m",
        "MFP",
        "-B",
        str(bootstrap),
        "-alrt",
        str(bootstrap),
        "-bnni",
        "-T",
        threads,
        "--seed",
        str(seed),
        "--prefix",
        str(prefix),
    ]
    completed = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (prefix.parent / f"{prefix.name}.stdout.log").write_text(completed.stdout or "", encoding="utf-8")
    return {"command": " ".join(f'"{x}"' if " " in x else x for x in cmd), "returncode": str(completed.returncode)}


def fasta_ids(path: Path) -> list[str]:
    return [rec.id for rec in SeqIO.parse(str(path), "fasta")]


def tree_tips(path: Path) -> list[str]:
    if not path.exists() or path.stat().st_size == 0:
        return []
    tree = Phylo.read(str(path), "newick")
    return [term.name for term in tree.get_terminals()]


def parse_iqtree_model(iqtree_file: Path) -> str:
    if not iqtree_file.exists():
        return ""
    text = iqtree_file.read_text(encoding="utf-8", errors="replace")
    for pattern in [
        r"Best-fit model according to BIC:\s+(.+)",
        r"Best-fit model:\s+(.+)",
        r"Model of substitution:\s+(.+)",
    ]:
        m = re.search(pattern, text)
        if m:
            return m.group(1).strip()
    return ""


def parse_composition_failures(iqtree_file: Path) -> list[str]:
    failed: list[str] = []
    if not iqtree_file.exists():
        return failed
    pat = re.compile(r"^\s*\d+\s+(\S+)\s+\S+\s+failed\s+", re.I)
    for line in iqtree_file.read_text(encoding="utf-8", errors="replace").splitlines():
        m = pat.search(line)
        if m:
            failed.append(m.group(1))
    return failed


def build_validation(run_dir: Path, run_rows: list[dict[str, str]]) -> pd.DataFrame:
    rows: list[dict[str, str]] = []

    def add(region: str, check: str, observed: object, expected: object, passed: bool) -> None:
        rows.append(
            {
                "region_id": region,
                "check": check,
                "observed": str(observed),
                "expected": str(expected),
                "passed": "true" if passed else "false",
            }
        )

    for row in run_rows:
        region = row["region_id"]
        input_ids = set(fasta_ids(Path(row["input_fasta"])))
        aln_ids = set(fasta_ids(Path(row["alignment_fasta"]))) if Path(row["alignment_fasta"]).exists() else set()
        tips = set(tree_tips(Path(row["treefile"]))) if Path(row["treefile"]).exists() else set()
        add(region, "alignment_ids_match_input", len(aln_ids ^ input_ids), 0, aln_ids == input_ids)
        add(region, "tree_tips_match_alignment", len(tips ^ aln_ids), 0, tips == aln_ids)
        add(region, "iqtree_treefile_exists", Path(row["treefile"]).exists(), True, Path(row["treefile"]).exists())
        add(region, "iqtree_returncode_zero", row.get("iqtree_returncode", ""), "0", row.get("iqtree_returncode", "") == "0")
        add(region, "mafft_returncode_zero", row.get("mafft_returncode", ""), "0", row.get("mafft_returncode", "") == "0")
    add("all", "no_placement_run", "MAFFT/IQ-TREE only", "MAFFT/IQ-TREE only", True)
    validation = pd.DataFrame(rows)
    write_tsv(validation, run_dir / "v1_8_phase8_region_tree_validation.tsv")
    return validation


def build_concordance_matrix(resource_dir: Path, run_dir: Path, run_rows: list[dict[str, str]]) -> None:
    public = read_tsv(resource_dir / "v1_8_public_manifest.tsv")
    hint_audit = read_tsv(resource_dir / "v1_8_subtype_hint_vs_tree_audit.tsv")
    refs = read_tsv(resource_dir / "reference_set_v1_8.tsv")
    ref_status = refs.drop_duplicates("accession").set_index("accession")["reference_status"].to_dict()
    hint_class = hint_audit.drop_duplicates("accession").set_index("accession")["subtype_hint_class"].to_dict()

    region_meta = read_tsv(run_dir / "v1_8_phase8_region_input_metadata.tsv")
    by_region = {(row["accession"], row["region_id"]): row for _, row in region_meta.iterrows()}
    tree_tip_sets = {row["region_id"]: set(tree_tips(Path(row["treefile"]))) for row in run_rows}

    out_rows = []
    for _, row in public.iterrows():
        acc = row["accession"]
        for region in [item["region_id"] for item in run_rows]:
            meta = by_region.get((acc, region))
            in_tree = acc in tree_tip_sets.get(region, set())
            if meta is None:
                status = "region_not_in_training_tree"
                concordance = "not_evaluable_region_unavailable_or_nontraining"
            elif in_tree:
                status = "region_tree_tip_present"
                concordance = "tree_ready_pending_topology_clade_annotation"
            else:
                status = "region_input_present_but_tree_tip_missing"
                concordance = "validation_problem"
            out_rows.append(
                {
                    "accession": acc,
                    "region_id": region,
                    "common_group_v1_8": row.get("common_group_v1_8", ""),
                    "species_curated_v1_8": row.get("species_curated_v1_8", ""),
                    "subtype_hint_v1_8": row.get("subtype_hint_v1_8", ""),
                    "subtype_hint_class": hint_class.get(acc, ""),
                    "reference_status_v1_8": ref_status.get(acc, ""),
                    "in_whole_genome_tree_v1_8": row.get("in_tree_v1_8", ""),
                    "phase8_region_status": status,
                    "phase8_region_tree_tip_present": "yes" if in_tree else "no",
                    "phase8_region_sequence_length": meta.get("sequence_length", "") if meta is not None else "",
                    "phase8_region_coordinate_status": meta.get("coordinate_status", "") if meta is not None else "",
                    "region_concordance_class": concordance,
                    "manual_review_note": "No topology/clade concordance claim in Phase 8; this matrix is availability/tree-tip scaffold.",
                }
            )
    write_tsv(pd.DataFrame(out_rows), run_dir / "v1_8_region_tree_concordance_matrix.tsv")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-dir", type=Path, required=True)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--mafft", type=Path, required=True)
    parser.add_argument("--iqtree", type=Path, required=True)
    parser.add_argument("--threads", default="AUTO")
    parser.add_argument("--mafft-threads", default="-1")
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=20260504)
    parser.add_argument("--regions", default=",".join(DEFAULT_REGIONS), help="Comma-separated region IDs to run.")
    parser.add_argument("--skip-existing", action="store_true")
    args = parser.parse_args()

    args.run_dir.mkdir(parents=True, exist_ok=True)
    regions = [region.strip() for region in args.regions.split(",") if region.strip()]
    meta = build_training_fastas(args.resource_dir, args.run_dir, regions)
    run_rows: list[dict[str, str]] = []

    for region in regions:
        input_fasta = args.run_dir / "inputs" / f"{region}_training_v1_8.fasta"
        region_dir = args.run_dir / region
        region_dir.mkdir(parents=True, exist_ok=True)
        alignment = region_dir / f"{region}_training_v1_8_mafft_auto.fasta"
        mafft_log = region_dir / f"{region}_training_v1_8_mafft_auto.log"
        prefix = region_dir / f"{region}_training_v1_8_iqtree"
        treefile = Path(str(prefix) + ".treefile")

        mafft_result = {"command": "skipped_existing", "returncode": "0"}
        if not args.skip_existing or not alignment.exists():
            mafft_result = run_mafft(args.mafft, input_fasta, alignment, mafft_log, args.mafft_threads)

        iqtree_result = {"command": "skipped_existing", "returncode": "0"}
        if not args.skip_existing or not treefile.exists():
            iqtree_result = run_iqtree(args.iqtree, alignment, prefix, args.threads, args.bootstrap, args.seed)

        iqtree_file = Path(str(prefix) + ".iqtree")
        failed = parse_composition_failures(iqtree_file)
        run_rows.append(
            {
                "region_id": region,
                "input_fasta": str(input_fasta),
                "input_sequences": str((meta["region_id"] == region).sum()),
                "alignment_fasta": str(alignment),
                "alignment_sequences": str(len(fasta_ids(alignment)) if alignment.exists() else 0),
                "treefile": str(treefile),
                "tree_tips": str(len(tree_tips(treefile)) if treefile.exists() else 0),
                "iqtree_prefix": str(prefix),
                "model_selected": parse_iqtree_model(iqtree_file),
                "composition_failed_count": str(len(failed)),
                "composition_failed_accessions": ";".join(failed),
                "mafft_command": mafft_result["command"],
                "mafft_returncode": mafft_result["returncode"],
                "iqtree_command": iqtree_result["command"],
                "iqtree_returncode": iqtree_result["returncode"],
                "tree_or_alignment_status": "completed" if treefile.exists() else "failed",
                "claim_boundary": "Region tree only; no placement or final subtype assignment.",
            }
        )

    run_manifest = pd.DataFrame(run_rows)
    write_tsv(run_manifest, args.run_dir / "v1_8_phase8_region_tree_run_manifest.tsv")
    build_validation(args.run_dir, run_rows)
    build_concordance_matrix(args.resource_dir, args.run_dir, run_rows)

    readme = [
        "# BVDV v1.8 Phase 8 Region Trees",
        "",
        f"Date: {DATE_TAG}",
        "",
        "Phase 8 runs MAFFT and IQ-TREE for selected region training sets.",
        "It does not run placement and does not assign final subtype labels.",
        "",
        "## Regions",
        "",
    ]
    for row in run_rows:
        readme.append(
            f"- `{row['region_id']}`: {row['input_sequences']} input sequences, "
            f"{row['alignment_sequences']} alignment sequences, {row['tree_tips']} tree tips, "
            f"composition failed {row['composition_failed_count']}."
        )
    (args.run_dir / "README_phase8_region_trees.md").write_text("\n".join(readme) + "\n", encoding="utf-8")

    print(f"Wrote Phase 8 run to {args.run_dir}")
    for row in run_rows:
        print(f"{row['region_id']}: input={row['input_sequences']} alignment={row['alignment_sequences']} tree_tips={row['tree_tips']} iqtree_rc={row['iqtree_returncode']}")


if __name__ == "__main__":
    main()
