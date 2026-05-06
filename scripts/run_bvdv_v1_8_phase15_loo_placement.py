#!/usr/bin/env python3
import argparse
import csv
import datetime as dt
import hashlib
import json
import shutil
import shlex
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

from Bio import Phylo


REGIONS = ("e2", "ns4b")
WSL_ENV_BIN = "/opt/miniforge3/envs/bvdv-phase13-placement-smoke/bin"
MAFFT_BAT = Path(r".\tools\phylo\mafft-7.526-win64-signed\mafft-win\mafft.bat")
SCRATCH_ROOT = Path(r"scratch/bvdv_phase15_scratch")


def read_fasta(path):
    records = []
    header = None
    chunks = []
    with Path(path).open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.strip())
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def write_fasta(path, records, width=60):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for header, seq in records:
            handle.write(f">{header}\n")
            for i in range(0, len(seq), width):
                handle.write(seq[i : i + width] + "\n")


def fasta_id(header):
    return header.split()[0]


def md5_file(path):
    h = hashlib.md5()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path):
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fieldnames):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def safe_rmtree_inside(path, root):
    path = Path(path)
    root = Path(root)
    if not path.exists():
        return
    resolved = path.resolve()
    root_resolved = root.resolve()
    if resolved == root_resolved or root_resolved not in resolved.parents:
        raise RuntimeError(f"Refusing to remove path outside managed output tree: {resolved}")
    shutil.rmtree(resolved)


def win_to_wsl(path):
    p = str(Path(path))
    drive = p[0].lower()
    rest = p[2:].replace("\\", "/")
    return f"/mnt/{drive}{rest}"


def shquote(value):
    return shlex.quote(str(value))


def run_cmd(command, timeout=900):
    return subprocess.run(
        command,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout,
    )


def count_tree_tips(path):
    tree = Phylo.read(str(path), "newick")
    return len(tree.get_terminals())


def prune_tree(source_tree, query_accession, out_tree):
    tree = Phylo.read(str(source_tree), "newick")
    tip_names = {tip.name for tip in tree.get_terminals()}
    if query_accession not in tip_names:
        raise RuntimeError(f"Cannot prune {query_accession}; not found in {source_tree}")
    tree.prune(query_accession)
    Phylo.write(tree, str(out_tree), "newick")
    pruned_names = {tip.name for tip in Phylo.read(str(out_tree), "newick").get_terminals()}
    return len(pruned_names), query_accession not in pruned_names


def safe_group(group):
    group = (group or "").strip()
    return group if group in {"BVDV-1", "BVDV-2", "HoBi-like"} else "BVDV_unassigned"


def taxopath(group, subtype):
    group = safe_group(group)
    subtype = (subtype or "unassigned").strip() or "unassigned"
    return f"Pestivirus;{group};{subtype}"


def parse_taxopath(path):
    bits = (path or "").split(";")
    group = bits[1] if len(bits) > 1 else ""
    subtype = bits[2] if len(bits) > 2 and bits[2] else "group_only"
    return group, subtype


def load_phase8_region_paths(phase8_dir):
    run_rows = {r["region_id"]: r for r in read_tsv(phase8_dir / "v1_8_phase8_region_tree_run_manifest.tsv")}
    out = {}
    for region in REGIONS:
        out[region] = {
            "alignment": phase8_dir / region / f"{region}_training_v1_8_mafft_auto.fasta",
            "tree": phase8_dir / region / f"{region}_training_v1_8_iqtree.treefile",
            "model": run_rows[region]["model_selected"],
        }
    return out


def load_jobs(phase11_dir):
    rows = read_tsv(phase11_dir / "v1_8_phase11_leave_one_out_job_plan.tsv")
    jobs = [
        r
        for r in rows
        if r.get("region_id") in REGIONS and r.get("job_id") and r.get("query_accession") and r.get("truth_subtype")
    ]
    jobs.sort(key=lambda r: (r["region_id"], r["query_accession"]))
    if len(jobs) != 62:
        raise RuntimeError(f"Expected 62 E2/NS4B Phase 11 jobs, found {len(jobs)}")
    return jobs


def load_truth_seed(phase11_dir):
    rows = read_tsv(phase11_dir / "v1_8_phase11_truth_seed_manifest.tsv")
    return {r["accession"]: r for r in rows if r.get("include_in_phase11_initial_benchmark") == "yes"}


def load_public_manifest(resource_dir):
    rows = read_tsv(resource_dir / "v1_8_public_manifest.tsv")
    return {r["accession"]: r for r in rows}


def make_taxon_file(job_dir, region, ref_alignment, query_accession, truth_seed, public_manifest):
    ref_ids = [fasta_id(h) for h, _ in read_fasta(ref_alignment)]
    taxon_path = job_dir / f"{region}_truth_seed_plus_group_unassigned_taxon_file.tsv"
    manifest_rows = []
    truth_labeled = 0
    group_unassigned = 0
    near_neighbor_rows = 0
    with taxon_path.open("w", encoding="utf-8", newline="\n") as handle:
        for acc in ref_ids:
            if acc == query_accession:
                raise RuntimeError(f"{acc} leaked into its own reference taxon file")
            if acc in truth_seed:
                group = truth_seed[acc]["truth_species_group"]
                subtype = truth_seed[acc]["truth_subtype"]
                source = "phase11_truth_seed"
                truth_labeled += 1
            else:
                public = public_manifest.get(acc, {})
                group = safe_group(public.get("common_group_v1_8", ""))
                subtype = "unassigned"
                source = "group_only_unassigned_non_truth_reference"
                group_unassigned += 1
            if acc in {"PP812599", "PP812600"}:
                near_neighbor_rows += 1
            path = taxopath(group, subtype)
            handle.write(f"{acc}\t{path}\n")
            manifest_rows.append(
                {
                    "job_id": job_dir.name,
                    "region_id": region,
                    "reference_accession": acc,
                    "taxopath": path,
                    "taxon_label_source": source,
                    "query_accession": query_accession,
                }
            )
    return taxon_path, manifest_rows, truth_labeled, group_unassigned, near_neighbor_rows


def prepare_alignment_job(job, phase8_paths, phase11_dir, outdir, truth_seed, public_manifest):
    region = job["region_id"]
    accession = job["query_accession"]
    job_id = job["job_id"]
    job_dir = outdir / "jobs" / job_id
    safe_rmtree_inside(job_dir, outdir / "jobs")
    job_dir.mkdir(parents=True, exist_ok=True)

    source_alignment = phase8_paths[region]["alignment"]
    source_tree = phase8_paths[region]["tree"]
    model = phase8_paths[region]["model"]
    query_pool = phase11_dir / "query_fastas" / f"{region}_phase11_truth_seed_queries.fasta"

    alignment_records = read_fasta(source_alignment)
    query_pool_records = read_fasta(query_pool)
    query_records = [(h, s) for h, s in query_pool_records if fasta_id(h) == accession]
    if len(query_records) != 1:
        raise RuntimeError(f"{job_id}: expected one query record for {accession}, found {len(query_records)}")

    ref_without = [(h, s) for h, s in alignment_records if fasta_id(h) != accession]
    if len(alignment_records) - len(ref_without) != 1:
        raise RuntimeError(f"{job_id}: query was not removed exactly once from Phase 8 alignment")

    ref_without_path = job_dir / f"{job_id}_reference_alignment_without_query.fasta"
    query_path = job_dir / f"{job_id}_query.fasta"
    added_alignment = job_dir / f"{job_id}_mafft_addfragments_keeplength.fasta"
    query_aligned = job_dir / f"{job_id}_query_aligned_keeplength.fasta"
    pruned_tree = job_dir / f"{job_id}_reference_tree_without_query.nwk"
    stdout_log = job_dir / f"{job_id}_mafft.stdout.log"
    stderr_log = job_dir / f"{job_id}_mafft.stderr.log"

    write_fasta(ref_without_path, ref_without)
    write_fasta(query_path, query_records)
    pruned_tree_tips, tree_pruned_query_absent = prune_tree(source_tree, accession, pruned_tree)

    scratch_dir = SCRATCH_ROOT / job_id
    scratch_dir.mkdir(parents=True, exist_ok=True)
    write_fasta(scratch_dir / "reference_alignment_without_query.fasta", ref_without)
    write_fasta(scratch_dir / "query.fasta", query_records)
    proc = subprocess.run(
        [str(MAFFT_BAT), "--addfragments", "query.fasta", "--keeplength", "reference_alignment_without_query.fasta"],
        cwd=str(scratch_dir),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    stdout_text = proc.stdout.decode("utf-8", errors="replace")
    stderr_text = proc.stderr.decode("utf-8", errors="replace")
    added_alignment.write_text(stdout_text, encoding="utf-8", newline="\n")
    stdout_log.write_text(stdout_text, encoding="utf-8", newline="\n")
    stderr_log.write_text(stderr_text, encoding="utf-8", newline="\n")

    added_records = read_fasta(added_alignment) if added_alignment.exists() and added_alignment.stat().st_size else []
    query_aligned_records = [(h, s) for h, s in added_records if fasta_id(h) == accession]
    if query_aligned_records:
        write_fasta(query_aligned, query_aligned_records)
    ref_ids = {fasta_id(h) for h, _ in ref_without}
    added_ids = {fasta_id(h) for h, _ in added_records}
    ref_lengths = sorted({len(seq) for _, seq in ref_without})
    added_lengths = sorted({len(seq) for _, seq in added_records})
    alignment_status = (
        "alignment_prepared"
        if proc.returncode == 0
        and len(added_records) == len(ref_without) + 1
        and accession in added_ids
        and accession not in ref_ids
        and len(ref_lengths) == 1
        and added_lengths == ref_lengths
        and pruned_tree_tips == len(ref_without)
        and tree_pruned_query_absent
        and len(query_aligned_records) == 1
        else "alignment_failed"
    )

    taxon_file, taxon_rows, truth_labeled, group_unassigned, near_neighbor_rows = make_taxon_file(
        job_dir, region, ref_without_path, accession, truth_seed, public_manifest
    )
    return {
        "job_id": job_id,
        "region_id": region,
        "query_accession": accession,
        "truth_species_group": truth_seed[accession]["truth_species_group"],
        "truth_subtype": job["truth_subtype"],
        "model": model,
        "job_dir": str(job_dir),
        "source_alignment": str(source_alignment),
        "source_tree": str(source_tree),
        "query_pool": str(query_pool),
        "query_fasta": str(query_path),
        "reference_alignment_without_query": str(ref_without_path),
        "reference_tree_without_query": str(pruned_tree),
        "mafft_added_alignment": str(added_alignment),
        "query_aligned": str(query_aligned),
        "taxon_file": str(taxon_file),
        "mafft_stdout_log": str(stdout_log),
        "mafft_stderr_log": str(stderr_log),
        "mafft_returncode": str(proc.returncode),
        "source_alignment_records": str(len(alignment_records)),
        "reference_without_query_records": str(len(ref_without)),
        "source_tree_tips": str(count_tree_tips(source_tree)),
        "reference_tree_without_query_tips": str(pruned_tree_tips),
        "added_alignment_records": str(len(added_records)),
        "query_aligned_records": str(len(query_aligned_records)),
        "source_alignment_lengths": ";".join(map(str, sorted({len(seq) for _, seq in alignment_records}))),
        "reference_alignment_lengths": ";".join(map(str, ref_lengths)),
        "added_alignment_lengths": ";".join(map(str, added_lengths)),
        "query_removed_from_reference": str(accession not in ref_ids).lower(),
        "query_present_in_added_alignment": str(accession in added_ids).lower(),
        "keeplength_preserved": str(len(ref_lengths) == 1 and added_lengths == ref_lengths).lower(),
        "tree_pruned_query_absent": str(tree_pruned_query_absent).lower(),
        "taxon_truth_seed_labeled_count": str(truth_labeled),
        "taxon_group_unassigned_count": str(group_unassigned),
        "taxon_near_neighbor_count": str(near_neighbor_rows),
        "alignment_status": alignment_status,
        "claim_status": "loo_placement_observation_not_final_benchmark",
    }, taxon_rows


def write_wsl_runner(outdir, prepared_rows):
    script = outdir / "run_phase15_loo_placement.sh"
    lines = [
        "#!/usr/bin/env bash",
        "set -uo pipefail",
        "export LANG=C.UTF-8",
        "export LC_ALL=C.UTF-8",
        f'export PATH="{WSL_ENV_BIN}:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"',
        "",
    ]
    for row in prepared_rows:
        if row["alignment_status"] != "alignment_prepared":
            continue
        job_dir = win_to_wsl(row["job_dir"])
        epa_dir = f"{job_dir}/epa_ng"
        gappa_dir = f"{job_dir}/gappa_assignment"
        epa_rc = f"{job_dir}/epa_ng.returncode"
        gappa_rc = f"{job_dir}/gappa_assign.returncode"
        lines.extend(
            [
                f"mkdir -p {shquote(epa_dir)} {shquote(gappa_dir)}",
                f"echo '[{row['job_id']}] EPA-ng LOO placement'",
                f"epa-ng --ref-msa {shquote(win_to_wsl(row['reference_alignment_without_query']))} --tree {shquote(win_to_wsl(row['reference_tree_without_query']))} --query {shquote(win_to_wsl(row['query_aligned']))} --model {shquote(row['model'])} --outdir {shquote(epa_dir)} --threads 4 --redo > {shquote(job_dir + '/epa_ng.stdout.log')} 2> {shquote(job_dir + '/epa_ng.stderr.log')}",
                f"epa_status=$?",
                f"echo $epa_status > {shquote(epa_rc)}",
                f"if [ \"$epa_status\" -eq 0 ]; then",
                f"  echo '[{row['job_id']}] gappa assignment'",
                f"  gappa examine assign --jplace-path {shquote(epa_dir + '/epa_result.jplace')} --taxon-file {shquote(win_to_wsl(row['taxon_file']))} --out-dir {shquote(gappa_dir)} --file-prefix {shquote(row['job_id'] + '_')} --per-query-results --best-hit --resolve-missing-paths --allow-file-overwriting > {shquote(job_dir + '/gappa_assign.stdout.log')} 2> {shquote(job_dir + '/gappa_assign.stderr.log')}",
                f"  echo $? > {shquote(gappa_rc)}",
                f"else",
                f"  echo skipped > {shquote(gappa_rc)}",
                f"fi",
                "",
            ]
        )
    lines.append("exit 0")
    script.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return script


def read_returncode(path):
    p = Path(path)
    return p.read_text(encoding="utf-8", errors="replace").strip() if p.exists() else ""


def parse_jplace(path):
    p = Path(path)
    if not p.exists():
        return "not_found", ""
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
        return "parseable", str(len(data.get("placements", [])))
    except Exception as exc:
        return f"parse_failed:{exc}", ""


def parse_gappa(job_dir, job_id):
    gappa_dir = Path(job_dir) / "gappa_assignment"
    exact = gappa_dir / f"{job_id}_per_query.tsv"
    candidates = [exact] if exact.exists() else list(gappa_dir.glob(f"{job_id}_*per_query*.tsv"))
    if not candidates:
        return "", "no_per_query_output", {}, ""
    path = candidates[0]
    rows = read_tsv(path)
    if not rows:
        return str(path), "per_query_empty", {}, ""
    row = rows[0]
    return str(path), "parseable", row, json.dumps(row, ensure_ascii=False)


def output_snapshot(job_id, region, output_type, path, parse_status):
    p = Path(path) if path else None
    exists = p.exists() if p else False
    return {
        "job_id": job_id,
        "region_id": region,
        "output_type": output_type,
        "output_path": str(path) if path else "",
        "exists": str(exists).lower(),
        "size_bytes": str(p.stat().st_size if exists else 0),
        "md5": md5_file(p) if exists and p.is_file() else "",
        "parse_status": parse_status,
    }


def summarize_counts(observation_rows):
    grouped = defaultdict(Counter)
    for row in observation_rows:
        key = (row["region_id"], row["truth_subtype"])
        grouped[key]["jobs_total"] += 1
        if row["job_status"] != "placement_observation_parseable":
            grouped[key]["jobs_incomplete"] += 1
            continue
        grouped[key]["jobs_parseable"] += 1
        grouped[key][f"truth_match_{row['call_matches_truth_label']}"] += 1
        grouped[key][f"assigned_{row['observed_subtype'] or 'blank'}"] += 1
    rows = []
    for (region, truth_subtype), counts in sorted(grouped.items()):
        rows.append(
            {
                "region_id": region,
                "truth_subtype": truth_subtype,
                "jobs_total": str(counts["jobs_total"]),
                "jobs_parseable": str(counts["jobs_parseable"]),
                "jobs_incomplete": str(counts["jobs_incomplete"]),
                "truth_match_yes": str(counts["truth_match_yes"]),
                "truth_match_no": str(counts["truth_match_no"]),
                "truth_match_unassigned_or_blank": str(counts["truth_match_unassigned_or_blank"]),
                "observed_subtype_counts": ";".join(
                    f"{k.replace('assigned_', '')}:{v}" for k, v in sorted(counts.items()) if k.startswith("assigned_")
                ),
                "denominator_policy": "parseable_completed_jobs_only",
                "claim_status": "preliminary_count_screen_not_final_benchmark_metric",
            }
        )
    for region in REGIONS:
        subset = [r for r in observation_rows if r["region_id"] == region]
        complete = [r for r in subset if r["job_status"] == "placement_observation_parseable"]
        counts = Counter(r["call_matches_truth_label"] for r in complete)
        rows.append(
            {
                "region_id": region,
                "truth_subtype": "ALL",
                "jobs_total": str(len(subset)),
                "jobs_parseable": str(len(complete)),
                "jobs_incomplete": str(len(subset) - len(complete)),
                "truth_match_yes": str(counts["yes"]),
                "truth_match_no": str(counts["no"]),
                "truth_match_unassigned_or_blank": str(counts["unassigned_or_blank"]),
                "observed_subtype_counts": ";".join(
                    f"{k}:{v}" for k, v in sorted(Counter(r["observed_subtype"] or "blank" for r in complete).items())
                ),
                "denominator_policy": "parseable_completed_jobs_only",
                "claim_status": "preliminary_count_screen_not_final_benchmark_metric",
            }
        )
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--resource-dir", required=True)
    parser.add_argument("--date", default=dt.date.today().isoformat())
    parser.add_argument("--timeout", type=int, default=7200)
    args = parser.parse_args()

    resource_dir = Path(args.resource_dir)
    phase8_dir = resource_dir / "phase8_region_trees_regions_2026-05-04"
    phase11_dir = resource_dir / "phase11_benchmark_prep_2026-05-04"
    phase14_dir = resource_dir / "phase14_placement_smoke_2026-05-05"
    phase13_dir = resource_dir / "phase13_placement_stack_bootstrap_2026-05-05"
    outdir = resource_dir / f"phase15_bvdv1_e2_ns4b_loo_placement_{args.date}"
    outdir.mkdir(parents=True, exist_ok=True)

    phase8_paths = load_phase8_region_paths(phase8_dir)
    jobs = load_jobs(phase11_dir)
    truth_seed = load_truth_seed(phase11_dir)
    public_manifest = load_public_manifest(resource_dir)

    prepared_rows = []
    taxon_manifest_rows = []
    for idx, job in enumerate(jobs, start=1):
        print(f"[prepare {idx}/{len(jobs)}] {job['job_id']}", flush=True)
        prepared, taxon_rows = prepare_alignment_job(job, phase8_paths, phase11_dir, outdir, truth_seed, public_manifest)
        prepared_rows.append(prepared)
        taxon_manifest_rows.extend(taxon_rows)

    runner = write_wsl_runner(outdir, prepared_rows)
    print(f"[run] WSL EPA-ng/gappa runner: {runner}", flush=True)
    proc = run_cmd(["wsl", "-d", "Ubuntu-22.04", "--", "bash", win_to_wsl(runner)], timeout=args.timeout)
    (outdir / "phase15_wsl_runner.stdout.log").write_text(proc.stdout, encoding="utf-8", errors="replace")
    (outdir / "phase15_wsl_runner.stderr.log").write_text(proc.stderr, encoding="utf-8", errors="replace")

    run_rows = []
    output_rows = []
    observation_rows = []
    for row in prepared_rows:
        job_dir = Path(row["job_dir"])
        epa_jplace = job_dir / "epa_ng" / "epa_result.jplace"
        epa_info = job_dir / "epa_ng" / "epa_info.log"
        epa_stdout = job_dir / "epa_ng.stdout.log"
        epa_stderr = job_dir / "epa_ng.stderr.log"
        epa_rc_path = job_dir / "epa_ng.returncode"
        gappa_stdout = job_dir / "gappa_assign.stdout.log"
        gappa_stderr = job_dir / "gappa_assign.stderr.log"
        gappa_rc_path = job_dir / "gappa_assign.returncode"
        epa_returncode = read_returncode(epa_rc_path)
        gappa_returncode = read_returncode(gappa_rc_path)
        jplace_parse, placement_count = parse_jplace(epa_jplace)
        if gappa_returncode == "0":
            gappa_path, gappa_parse, gappa_row, gappa_json = parse_gappa(job_dir, row["job_id"])
        else:
            gappa_path, gappa_parse, gappa_row, gappa_json = "", f"not_parsed_returncode_{gappa_returncode or 'missing'}", {}, ""
        assigned_taxopath = gappa_row.get("taxopath", "")
        observed_group, observed_subtype = parse_taxopath(assigned_taxopath)
        if observed_subtype in {"", "unassigned", "group_only"}:
            call_match = "unassigned_or_blank"
        else:
            call_match = "yes" if observed_subtype == row["truth_subtype"] else "no"
        job_status = (
            "placement_observation_parseable"
            if row["alignment_status"] == "alignment_prepared"
            and epa_returncode == "0"
            and gappa_returncode == "0"
            and jplace_parse == "parseable"
            and gappa_parse == "parseable"
            else "placement_observation_failed_or_incomplete"
        )
        run_rows.append(
            {
                "job_id": row["job_id"],
                "region_id": row["region_id"],
                "query_accession": row["query_accession"],
                "truth_species_group": row["truth_species_group"],
                "truth_subtype": row["truth_subtype"],
                "model": row["model"],
                "mafft_returncode": row["mafft_returncode"],
                "epa_returncode": epa_returncode,
                "gappa_returncode": gappa_returncode,
                "jplace_parse_status": jplace_parse,
                "gappa_parse_status": gappa_parse,
                "job_status": job_status,
                "claim_status": "loo_placement_observation_not_final_benchmark",
            }
        )
        for output_type, path, parse_status in [
            ("query_fasta", row["query_fasta"], "present"),
            ("reference_alignment_without_query", row["reference_alignment_without_query"], "present"),
            ("reference_tree_without_query", row["reference_tree_without_query"], "parseable"),
            ("mafft_added_alignment", row["mafft_added_alignment"], "present"),
            ("query_aligned", row["query_aligned"], "present"),
            ("taxon_file", row["taxon_file"], "present"),
            ("epa_jplace", epa_jplace, jplace_parse),
            ("epa_info_log", epa_info, "present" if epa_info.exists() else "missing"),
            ("epa_stdout", epa_stdout, "present" if epa_stdout.exists() else "missing"),
            ("epa_stderr", epa_stderr, "present" if epa_stderr.exists() else "missing"),
            ("epa_returncode", epa_rc_path, "present" if epa_rc_path.exists() else "missing"),
            ("gappa_per_query", gappa_path, gappa_parse),
            ("gappa_stdout", gappa_stdout, "present" if gappa_stdout.exists() else "missing"),
            ("gappa_stderr", gappa_stderr, "present" if gappa_stderr.exists() else "missing"),
            ("gappa_returncode", gappa_rc_path, "present" if gappa_rc_path.exists() else "missing"),
        ]:
            output_rows.append(output_snapshot(row["job_id"], row["region_id"], output_type, path, parse_status))
        observation_rows.append(
            {
                "job_id": row["job_id"],
                "region_id": row["region_id"],
                "query_accession": row["query_accession"],
                "truth_species_group": row["truth_species_group"],
                "truth_subtype": row["truth_subtype"],
                "jplace_parse_status": jplace_parse,
                "placement_count": placement_count,
                "gappa_parse_status": gappa_parse,
                "observed_assigned_taxopath": assigned_taxopath,
                "observed_species_group": observed_group,
                "observed_subtype": observed_subtype,
                "observed_lwr": gappa_row.get("LWR", ""),
                "observed_alwr": gappa_row.get("aLWR", ""),
                "call_matches_truth_label": call_match,
                "gappa_first_row_json": gappa_json,
                "taxon_file_policy": "phase11_truth_seed_subtypes_else_group_unassigned",
                "job_status": job_status,
                "claim_status": "preliminary_loo_observation_not_final_benchmark_metric",
            }
        )

    count_rows = summarize_counts(observation_rows)
    validation_rows = [
        {"check": "phase15_jobs", "observed": str(len(prepared_rows)), "expected": "62", "passed": str(len(prepared_rows) == 62).lower(), "note": ""},
        {"check": "regions", "observed": ";".join(f"{r}:{sum(1 for row in prepared_rows if row['region_id']==r)}" for r in REGIONS), "expected": "e2:31;ns4b:31", "passed": str(all(sum(1 for row in prepared_rows if row["region_id"] == r) == 31 for r in REGIONS)).lower(), "note": ""},
        {"check": "all_alignments_prepared", "observed": str(sum(1 for r in prepared_rows if r["alignment_status"] == "alignment_prepared")), "expected": "62", "passed": str(all(r["alignment_status"] == "alignment_prepared" for r in prepared_rows)).lower(), "note": ""},
        {"check": "runner_returncode", "observed": str(proc.returncode), "expected": "0", "passed": str(proc.returncode == 0).lower(), "note": "WSL runner returns 0 after recording per-job return codes."},
        {"check": "all_epa_returncodes_zero", "observed": str(sum(1 for r in run_rows if r["epa_returncode"] == "0")), "expected": "62", "passed": str(all(r["epa_returncode"] == "0" for r in run_rows)).lower(), "note": ""},
        {"check": "all_gappa_returncodes_zero", "observed": str(sum(1 for r in run_rows if r["gappa_returncode"] == "0")), "expected": "62", "passed": str(all(r["gappa_returncode"] == "0" for r in run_rows)).lower(), "note": ""},
        {"check": "all_jplace_parseable", "observed": str(sum(1 for r in run_rows if r["jplace_parse_status"] == "parseable")), "expected": "62", "passed": str(all(r["jplace_parse_status"] == "parseable" for r in run_rows)).lower(), "note": ""},
        {"check": "all_gappa_parseable", "observed": str(sum(1 for r in run_rows if r["gappa_parse_status"] == "parseable")), "expected": "62", "passed": str(all(r["gappa_parse_status"] == "parseable" for r in run_rows)).lower(), "note": ""},
        {"check": "all_observations_parseable_before_counting", "observed": str(sum(1 for r in observation_rows if r["job_status"] == "placement_observation_parseable")), "expected": "62", "passed": str(all(r["job_status"] == "placement_observation_parseable" for r in observation_rows)).lower(), "note": "Preliminary count screens use parseable completed jobs only."},
        {"check": "queries_absent_from_own_reference_alignment", "observed": str(sum(1 for r in prepared_rows if r["query_removed_from_reference"] == "true")), "expected": "62", "passed": str(all(r["query_removed_from_reference"] == "true" for r in prepared_rows)).lower(), "note": ""},
        {"check": "near_neighbor_controls_absent_from_taxon_files", "observed": str(sum(int(r["taxon_near_neighbor_count"]) for r in prepared_rows)), "expected": "0", "passed": str(sum(int(r["taxon_near_neighbor_count"]) for r in prepared_rows) == 0).lower(), "note": "PP812599/PP812600 must not enter subtype truth/training labels."},
        {"check": "taxon_truth_seed_labels_per_job", "observed": ";".join(sorted(set(r["taxon_truth_seed_labeled_count"] for r in prepared_rows))), "expected": "30", "passed": str(set(r["taxon_truth_seed_labeled_count"] for r in prepared_rows) == {"30"}).lower(), "note": "The held-out query is removed, leaving 30 truth-seed subtype labels."},
        {"check": "no_formal_benchmark_metrics_claimed", "observed": "counts_and_per_job_observations_only", "expected": "counts_and_per_job_observations_only", "passed": "true", "note": "No accuracy/F1/ROC/AUC/calibration/refusal metric is claimed in Phase 15."},
    ]

    snapshot_lines = [
        f"generated: {dt.datetime.now().isoformat(timespec='seconds')}",
        "release: v1.8.0",
        "phase: 15_bvdv1_e2_ns4b_loo_placement",
        f"resource_dir: {resource_dir}",
        f"phase8_dir: {phase8_dir}",
        f"phase11_dir: {phase11_dir}",
        f"phase13_dir: {phase13_dir}",
        f"phase14_dir: {phase14_dir}",
        "taxon_file_policy: phase11_truth_seed_subtypes_else_group_unassigned",
        "claim_boundary: full 62-job LOO placement observation run; not final thresholded benchmark metrics",
    ]
    (outdir / "v1_8_phase15_input_snapshot.yml").write_text("\n".join(snapshot_lines) + "\n", encoding="utf-8")
    write_tsv(
        outdir / "v1_8_phase15_prepared_input_manifest.tsv",
        prepared_rows,
        [
            "job_id",
            "region_id",
            "query_accession",
            "truth_species_group",
            "truth_subtype",
            "model",
            "job_dir",
            "source_alignment",
            "source_tree",
            "query_pool",
            "query_fasta",
            "reference_alignment_without_query",
            "reference_tree_without_query",
            "mafft_added_alignment",
            "query_aligned",
            "taxon_file",
            "mafft_stdout_log",
            "mafft_stderr_log",
            "mafft_returncode",
            "source_alignment_records",
            "reference_without_query_records",
            "source_tree_tips",
            "reference_tree_without_query_tips",
            "added_alignment_records",
            "query_aligned_records",
            "source_alignment_lengths",
            "reference_alignment_lengths",
            "added_alignment_lengths",
            "query_removed_from_reference",
            "query_present_in_added_alignment",
            "keeplength_preserved",
            "tree_pruned_query_absent",
            "taxon_truth_seed_labeled_count",
            "taxon_group_unassigned_count",
            "taxon_near_neighbor_count",
            "alignment_status",
            "claim_status",
        ],
    )
    write_tsv(outdir / "v1_8_phase15_taxon_map_manifest.tsv", taxon_manifest_rows, ["job_id", "region_id", "reference_accession", "taxopath", "taxon_label_source", "query_accession"])
    write_tsv(outdir / "v1_8_phase15_run_manifest.tsv", run_rows, ["job_id", "region_id", "query_accession", "truth_species_group", "truth_subtype", "model", "mafft_returncode", "epa_returncode", "gappa_returncode", "jplace_parse_status", "gappa_parse_status", "job_status", "claim_status"])
    write_tsv(outdir / "v1_8_phase15_output_manifest.tsv", output_rows, ["job_id", "region_id", "output_type", "output_path", "exists", "size_bytes", "md5", "parse_status"])
    write_tsv(outdir / "v1_8_phase15_call_observations.tsv", observation_rows, ["job_id", "region_id", "query_accession", "truth_species_group", "truth_subtype", "jplace_parse_status", "placement_count", "gappa_parse_status", "observed_assigned_taxopath", "observed_species_group", "observed_subtype", "observed_lwr", "observed_alwr", "call_matches_truth_label", "gappa_first_row_json", "taxon_file_policy", "job_status", "claim_status"])
    write_tsv(outdir / "v1_8_phase15_preliminary_concordance_counts.tsv", count_rows, ["region_id", "truth_subtype", "jobs_total", "jobs_parseable", "jobs_incomplete", "truth_match_yes", "truth_match_no", "truth_match_unassigned_or_blank", "observed_subtype_counts", "denominator_policy", "claim_status"])
    write_tsv(outdir / "v1_8_phase15_validation.tsv", validation_rows, ["check", "observed", "expected", "passed", "note"])
    (outdir / "phase15_claim_guardrails.md").write_text(
        "# Phase 15 Claim Guardrails\n\n"
        "Allowed: full 62-job BVDV-1 E2/NS4B LOO placement execution, per-job parseability, per-job observed taxopath, and preliminary count screens.\n\n"
        "Forbidden: final benchmark accuracy, F1, sensitivity, specificity, ROC/AUC, calibration, production classifier performance, or BVDV-2/HoBi-like subtype performance claims.\n",
        encoding="utf-8",
    )
    (outdir / "README_phase15_bvdv1_loo_placement.md").write_text(
        "# BVDV v1.8 Phase 15 BVDV-1 E2/NS4B LOO Placement\n\n"
        "Phase 15 scales the Phase 14 EPA-ng/gappa smoke path to the 62 Phase 11 BVDV-1 E2/NS4B leave-one-out jobs.\n"
        "It records parseability and per-job observed taxopaths. It is not yet the final thresholded benchmark.\n\n"
        "Taxon file policy: Phase 11 truth-seed subtype labels are used for the 30 non-held-out truth seeds in each job; all other references are group-level unassigned.\n\n"
        "Core outputs:\n"
        "- `v1_8_phase15_prepared_input_manifest.tsv`\n"
        "- `v1_8_phase15_taxon_map_manifest.tsv`\n"
        "- `v1_8_phase15_run_manifest.tsv`\n"
        "- `v1_8_phase15_output_manifest.tsv`\n"
        "- `v1_8_phase15_call_observations.tsv`\n"
        "- `v1_8_phase15_preliminary_concordance_counts.tsv`\n"
        "- `v1_8_phase15_validation.tsv`\n",
        encoding="utf-8",
    )

    print(f"Phase 15 output: {outdir}")
    print(f"runner_returncode={proc.returncode}")
    failed = [r for r in validation_rows if r["passed"] != "true"]
    print(f"validation_failed={len(failed)}")
    for row in failed:
        print(f"FAILED {row['check']}: {row['observed']} expected {row['expected']} ({row['note']})")


if __name__ == "__main__":
    main()
