#!/usr/bin/env python3
import argparse
import csv
import datetime as dt
import hashlib
from collections import Counter, defaultdict
from pathlib import Path


REGIONS = ("e2", "ns4b")
MIN_LWR = 0.50
MIN_ALWR = 0.50
LWR_ALWR_EPSILON = 0.001
ALLOWED_TRUTH_SUBTYPES = ("BVDV-1a", "BVDV-1b", "BVDV-1c", "BVDV-1d", "BVDV-1m", "BVDV-1p", "BVDV-1v")
GROUP_ONLY_LABELS = {"", "group_only", "unassigned"}
NS4B_UNSTABLE_SUBTYPE_PAIR = {"BVDV-1d", "BVDV-1p"}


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


def md5_file(path):
    h = hashlib.md5()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def safe_float(value):
    try:
        return float(value)
    except Exception:
        return None


def fmt_float(value, digits=4):
    if value is None:
        return ""
    return f"{value:.{digits}f}"


def normalize_subtype(value):
    value = (value or "").strip()
    return value if value else "group_only"


def apply_region_filter(row):
    observed = normalize_subtype(row.get("observed_subtype", ""))
    lwr = safe_float(row.get("observed_lwr", ""))
    alwr = safe_float(row.get("observed_alwr", ""))
    region = row["region_id"]
    status = ""
    reason = ""
    final_subtype = ""
    confidence = "no_call"

    if row.get("jplace_parse_status") != "parseable" or row.get("gappa_parse_status") != "parseable":
        status = "no_call_technical_unparseable"
        reason = "jplace_or_gappa_unparseable"
    elif observed in GROUP_ONLY_LABELS:
        status = "no_call_group_only_or_unassigned"
        reason = f"observed_subtype={observed}"
    elif observed not in ALLOWED_TRUTH_SUBTYPES:
        status = "no_call_out_of_scope_subtype_label"
        reason = f"observed_subtype={observed}"
    elif lwr is None or alwr is None:
        status = "no_call_missing_lwr_alwr"
        reason = "missing_or_non_numeric_lwr_alwr"
    elif (lwr + LWR_ALWR_EPSILON) < MIN_LWR or (alwr + LWR_ALWR_EPSILON) < MIN_ALWR:
        status = "no_call_low_lwr_alwr"
        reason = f"lwr={row.get('observed_lwr')};alwr={row.get('observed_alwr')};threshold={MIN_LWR};epsilon={LWR_ALWR_EPSILON}"
    else:
        status = "assigned_region"
        reason = "passes_parse_lwr_alwr_and_region_stability_rules"
        final_subtype = observed
        confidence = "region_supported"

    truth = row["truth_subtype"]
    if final_subtype:
        match = "yes" if final_subtype == truth else "no"
    else:
        match = "no_call"
    return {
        "job_id": row["job_id"],
        "region_id": region,
        "query_accession": row["query_accession"],
        "truth_species_group": row["truth_species_group"],
        "truth_subtype": truth,
        "observed_taxopath": row["observed_assigned_taxopath"],
        "observed_subtype_raw": observed,
        "observed_lwr": row["observed_lwr"],
        "observed_alwr": row["observed_alwr"],
        "region_call_status": status,
        "region_refusal_reason": reason,
        "region_final_subtype": final_subtype,
        "region_confidence_tier": confidence,
        "region_call_matches_truth": match,
        "rule_version": "phase16_caller_refusal_v1",
    }


def combine_accession(rows):
    by_region = {r["region_id"]: r for r in rows}
    e2 = by_region.get("e2")
    ns4b = by_region.get("ns4b")
    if not e2 or not ns4b:
        raise RuntimeError(f"Expected both E2 and NS4B rows for {rows[0]['query_accession']}")

    calls = [r for r in (e2, ns4b) if r["region_call_status"] == "assigned_region"]
    statuses = [e2["region_call_status"], ns4b["region_call_status"]]
    reasons = [e2["region_refusal_reason"], ns4b["region_refusal_reason"]]
    final_subtype = ""
    status = ""
    reason = ""
    tier = "no_call"

    e2_candidate = e2["region_final_subtype"]
    ns4b_candidate = ns4b["region_final_subtype"]
    ns4b_pair_guard = (
        ns4b_candidate in NS4B_UNSTABLE_SUBTYPE_PAIR
        and e2_candidate != ns4b_candidate
    )

    if len(calls) == 2 and calls[0]["region_final_subtype"] == calls[1]["region_final_subtype"]:
        final_subtype = calls[0]["region_final_subtype"]
        status = "subtype_call"
        reason = "e2_and_ns4b_assigned_same_subtype"
        tier = "high_confidence"
    elif ns4b_pair_guard:
        status = "no_call"
        reason = "ns4b_1d_1p_singleton_guard"
    elif len(calls) == 2:
        status = "discordant_no_call"
        reason = "e2_and_ns4b_assigned_different_subtypes"
    elif len(calls) == 1:
        status = "no_call"
        reason = f"single_region_subtype_only:{calls[0]['region_id']}"
    elif "no_call_technical_unparseable" in statuses:
        status = "pipeline_fail"
        reason = "at_least_one_region_unparseable_and_no_accepted_subtype_call"
    elif "no_call_low_lwr_alwr" in statuses:
        status = "no_call"
        reason = "only_raw_subtype_signal_failed_lwr_alwr_threshold_or_other_region_unresolved"
    else:
        status = "no_call"
        reason = "both_regions_group_only_or_unassigned"

    truth = e2["truth_subtype"]
    match = "yes" if final_subtype and final_subtype == truth else ("no" if final_subtype else "no_call")
    return {
        "query_accession": e2["query_accession"],
        "truth_species_group": e2["truth_species_group"],
        "truth_subtype": truth,
        "e2_region_call_status": e2["region_call_status"],
        "e2_region_final_subtype": e2["region_final_subtype"],
        "e2_observed_lwr": e2["observed_lwr"],
        "e2_observed_alwr": e2["observed_alwr"],
        "e2_refusal_reason": e2["region_refusal_reason"],
        "ns4b_region_call_status": ns4b["region_call_status"],
        "ns4b_region_final_subtype": ns4b["region_final_subtype"],
        "ns4b_observed_lwr": ns4b["observed_lwr"],
        "ns4b_observed_alwr": ns4b["observed_alwr"],
        "ns4b_refusal_reason": ns4b["region_refusal_reason"],
        "combined_call_status": status,
        "combined_refusal_or_assignment_reason": reason,
        "combined_final_subtype": final_subtype,
        "combined_confidence_tier": tier,
        "combined_call_matches_truth": match,
        "rule_version": "phase16_caller_refusal_v1",
    }


def metric_row(scope, rows, match_field, final_field):
    total = len(rows)
    called_rows = [r for r in rows if r.get(final_field)]
    correct = sum(1 for r in called_rows if r.get(match_field) == "yes")
    incorrect = sum(1 for r in called_rows if r.get(match_field) == "no")
    refused = sum(1 for r in rows if not r.get(final_field))
    return {
        "benchmark_scope": scope,
        "n_eligible_jobs": str(total),
        "n_concrete_subtype_calls": str(len(called_rows)),
        "n_no_call_total": str(refused),
        "n_exact_subtype_matches": str(correct),
        "n_concrete_subtype_mismatches": str(incorrect),
        "conditional_concordance_among_calls": fmt_float(correct / len(called_rows) if called_rows else None),
        "call_rate": fmt_float(len(called_rows) / total if total else None),
        "no_call_rate": fmt_float(refused / total if total else None),
        "exact_call_yield": fmt_float(correct / total if total else None),
        "concrete_mismatch_rate": fmt_float(incorrect / total if total else None),
        "denominator_policy": "n_eligible_jobs_for_yield_call_no_call_and_mismatch;called_records_only_for_conditional_concordance",
        "metric_status": "formal_phase16_initial_BVDV1_E2_NS4B_LOO_under_frozen_rule",
    }


def region_metrics(region_rows):
    rows = []
    for region in REGIONS:
        subset = [r for r in region_rows if r["region_id"] == region]
        rows.append(metric_row(f"region_{region}", subset, "region_call_matches_truth", "region_final_subtype"))
    return rows


def combined_metrics(combined_rows):
    return [
        metric_row("combined_consensus_two_region", combined_rows, "combined_call_matches_truth", "combined_final_subtype"),
    ]


def confusion_rows(rows, truth_field, pred_field, scope_field_value, include_no_call=True):
    counts = Counter()
    for r in rows:
        pred = r[pred_field] if r[pred_field] else ("NO_CALL" if include_no_call else "")
        if pred:
            counts[(r[truth_field], pred)] += 1
    out = []
    truth_labels = sorted({k[0] for k in counts})
    pred_labels = sorted({k[1] for k in counts}, key=lambda x: (x == "NO_CALL", x))
    for truth in truth_labels:
        for pred in pred_labels:
            out.append(
                {
                    "scope": scope_field_value,
                    "truth_subtype": truth,
                    "predicted_label": pred,
                    "count": str(counts[(truth, pred)]),
                    "matrix_policy": "includes_NO_CALL_as_predicted_label" if include_no_call else "called_records_only",
                }
            )
    return out


def refusal_summary(region_rows, combined_rows):
    rows = []
    for region in REGIONS:
        counts = Counter(r["region_call_status"] for r in region_rows if r["region_id"] == region)
        for status, count in sorted(counts.items()):
            rows.append({"scope": f"region_{region}", "status_or_reason": status, "count": str(count)})
    counts = Counter(r["combined_call_status"] for r in combined_rows)
    for status, count in sorted(counts.items()):
        rows.append({"scope": "combined", "status_or_reason": status, "count": str(count)})
    return rows


def observed_counts(rows, field):
    return ";".join(f"{k}:{v}" for k, v in sorted(Counter(r.get(field, "") or "blank" for r in rows).items()))


def per_region_summary_rows(region_rows):
    out = []
    for region in REGIONS:
        region_subset = [r for r in region_rows if r["region_id"] == region]
        truth_values = sorted({r["truth_subtype"] for r in region_subset}) + ["ALL"]
        for truth in truth_values:
            subset = region_subset if truth == "ALL" else [r for r in region_subset if r["truth_subtype"] == truth]
            n = len(subset)
            concrete = [r for r in subset if r["region_final_subtype"]]
            exact = [r for r in concrete if r["region_call_matches_truth"] == "yes"]
            mismatch = [r for r in concrete if r["region_call_matches_truth"] == "no"]
            group_only = [r for r in subset if r["observed_subtype_raw"] == "group_only"]
            unassigned = [r for r in subset if r["observed_subtype_raw"] == "unassigned"]
            pipeline_fail = [r for r in subset if r["region_call_status"] == "no_call_technical_unparseable"]
            no_call = [r for r in subset if not r["region_final_subtype"]]
            out.append(
                {
                    "benchmark_id": "phase16_BVDV1_E2_NS4B_LOO",
                    "caller_id": region,
                    "region_id": region,
                    "truth_species_group": "BVDV-1",
                    "truth_subtype": truth,
                    "n_planned_jobs": str(n),
                    "n_eligible_jobs": str(n),
                    "n_parseable_jobs": str(n - len(pipeline_fail)),
                    "n_pipeline_fail": str(len(pipeline_fail)),
                    "n_concrete_subtype_calls": str(len(concrete)),
                    "n_exact_subtype_matches": str(len(exact)),
                    "n_concrete_subtype_mismatches": str(len(mismatch)),
                    "n_group_only_calls": str(len(group_only)),
                    "n_unassigned_calls": str(len(unassigned)),
                    "n_no_call_total": str(len(no_call)),
                    "call_rate": fmt_float(len(concrete) / n if n else None),
                    "no_call_rate": fmt_float(len(no_call) / n if n else None),
                    "exact_call_yield": fmt_float(len(exact) / n if n else None),
                    "concrete_mismatch_rate": fmt_float(len(mismatch) / n if n else None),
                    "conditional_concordance": fmt_float(len(exact) / len(concrete) if concrete else None),
                    "observed_subtype_counts": observed_counts(subset, "observed_subtype_raw"),
                    "denominator_policy": "n_eligible_jobs",
                    "call_rule_id": "phase16_caller_refusal_v1",
                    "claim_status": "formal_phase16_initial_BVDV1_E2_NS4B_LOO_under_frozen_rule",
                }
            )
    return out


def combined_two_region_call_rows(combined_rows, region_rows):
    by_acc_region = {(r["query_accession"], r["region_id"]): r for r in region_rows}
    out = []
    for row in combined_rows:
        e2 = by_acc_region[(row["query_accession"], "e2")]
        ns4b = by_acc_region[(row["query_accession"], "ns4b")]
        status = row["combined_call_status"]
        normalized_status = {
            "subtype_call": "subtype_call",
            "discordant_no_call": "discordant_no_call",
            "pipeline_fail": "pipeline_fail",
        }.get(status, "no_call")
        out.append(
            {
                "benchmark_id": "phase16_BVDV1_E2_NS4B_LOO",
                "query_accession": row["query_accession"],
                "truth_species_group": row["truth_species_group"],
                "truth_subtype": row["truth_subtype"],
                "e2_job_status": e2["region_call_status"],
                "e2_observed_subtype": e2["observed_subtype_raw"],
                "e2_observed_lwr": e2["observed_lwr"],
                "e2_observed_alwr": e2["observed_alwr"],
                "ns4b_job_status": ns4b["region_call_status"],
                "ns4b_observed_subtype": ns4b["observed_subtype_raw"],
                "ns4b_observed_lwr": ns4b["observed_lwr"],
                "ns4b_observed_alwr": ns4b["observed_alwr"],
                "combined_call_status": normalized_status,
                "combined_observed_subtype": row["combined_final_subtype"],
                "combined_reason": row["combined_refusal_or_assignment_reason"],
                "combined_matches_truth": row["combined_call_matches_truth"],
                "call_rule_id": "phase16_caller_refusal_v1",
                "denominator_policy": "31_accessions_eligible_for_combined_two_region_caller",
                "claim_status": "formal_phase16_initial_BVDV1_E2_NS4B_LOO_under_frozen_rule",
            }
        )
    return out


def refusal_reason_for_region(row):
    if row["region_final_subtype"]:
        return ""
    if row["region_call_status"] == "no_call_group_only_or_unassigned":
        return row["observed_subtype_raw"]
    if row["region_call_status"] == "no_call_low_lwr_alwr":
        return "below_threshold"
    if row["region_call_status"] == "no_call_technical_unparseable":
        return "parse_fail"
    return row["region_call_status"]


def benchmark_refusal_no_call_summary(region_rows, combined_rows):
    out = []
    caller_sets = []
    for region in REGIONS:
        caller_sets.append((region, region, [r for r in region_rows if r["region_id"] == region], refusal_reason_for_region, "region"))
    caller_sets.append(
        (
            "combined_consensus",
            "",
            combined_rows,
            lambda r: "" if r["combined_final_subtype"] else r["combined_refusal_or_assignment_reason"],
            "combined",
        )
    )
    for caller_id, region_id, rows, reason_fn, level in caller_sets:
        truth_values = sorted({r["truth_subtype"] for r in rows}) + ["ALL"]
        for truth in truth_values:
            subset = rows if truth == "ALL" else [r for r in rows if r["truth_subtype"] == truth]
            denom = len(subset)
            counts = Counter(reason_fn(r) for r in subset if reason_fn(r))
            for reason, count in sorted(counts.items()):
                out.append(
                    {
                        "benchmark_id": "phase16_BVDV1_E2_NS4B_LOO",
                        "caller_id": caller_id,
                        "region_id": region_id,
                        "truth_subtype": truth,
                        "refusal_reason": reason,
                        "n_refusals": str(count),
                        "n_eligible_jobs": str(denom),
                        "refusal_rate": fmt_float(count / denom if denom else None),
                        "denominator_policy": "n_eligible_jobs",
                        "claim_status": "formal_phase16_refusal_summary_under_frozen_rule",
                    }
                )
    return out


def confusion_matrix_long(caller_id, rows, truth_field, pred_func):
    out = []
    for scope in ("all_outcomes_including_no_call", "concrete_calls_only"):
        eligible = []
        for r in rows:
            pred = pred_func(r)
            if scope == "concrete_calls_only" and pred == "NO_CALL":
                continue
            eligible.append((r[truth_field], pred))
        row_denoms = Counter(t for t, _ in eligible)
        counts = Counter(eligible)
        for (truth, pred), count in sorted(counts.items()):
            denom = row_denoms[truth]
            out.append(
                {
                    "benchmark_id": "phase16_BVDV1_E2_NS4B_LOO",
                    "caller_id": caller_id,
                    "matrix_scope": scope,
                    "truth_label": truth,
                    "predicted_label": pred,
                    "n": str(count),
                    "row_denominator": str(denom),
                    "row_fraction": fmt_float(count / denom if denom else None),
                    "call_rule_id": "phase16_caller_refusal_v1",
                    "claim_status": "formal_phase16_confusion_matrix_under_frozen_rule",
                }
            )
    return out


def benchmark_confusion_matrix_long(region_rows, combined_rows):
    out = []
    for region in REGIONS:
        subset = [r for r in region_rows if r["region_id"] == region]
        out.extend(confusion_matrix_long(region, subset, "truth_subtype", lambda r: r["region_final_subtype"] or "NO_CALL"))
    out.extend(confusion_matrix_long("combined_consensus", combined_rows, "truth_subtype", lambda r: r["combined_final_subtype"] or "NO_CALL"))
    return out


def metrics_summary_rows(region_rows, combined_rows):
    out = []
    caller_sets = []
    for region in REGIONS:
        caller_sets.append((region, [r for r in region_rows if r["region_id"] == region], "region_final_subtype", "region_call_matches_truth"))
    caller_sets.append(("combined_consensus", combined_rows, "combined_final_subtype", "combined_call_matches_truth"))
    for caller_id, rows, final_field, match_field in caller_sets:
        truth_values = ["ALL"] + sorted({r["truth_subtype"] for r in rows})
        for truth in truth_values:
            subset = rows if truth == "ALL" else [r for r in rows if r["truth_subtype"] == truth]
            n = len(subset)
            concrete = [r for r in subset if r[final_field]]
            exact = [r for r in concrete if r[match_field] == "yes"]
            mismatch = [r for r in concrete if r[match_field] == "no"]
            no_call = n - len(concrete)
            out.append(
                {
                    "benchmark_id": "phase16_BVDV1_E2_NS4B_LOO",
                    "caller_id": caller_id,
                    "metric_scope": "all" if truth == "ALL" else "per_truth_subtype",
                    "truth_subtype": "" if truth == "ALL" else truth,
                    "n_eligible_jobs": str(n),
                    "n_parseable_jobs": str(n),
                    "n_concrete_subtype_calls": str(len(concrete)),
                    "n_exact_subtype_matches": str(len(exact)),
                    "n_concrete_subtype_mismatches": str(len(mismatch)),
                    "n_no_call_total": str(no_call),
                    "call_rate": fmt_float(len(concrete) / n if n else None),
                    "no_call_rate": fmt_float(no_call / n if n else None),
                    "exact_call_yield": fmt_float(len(exact) / n if n else None),
                    "concrete_mismatch_rate": fmt_float(len(mismatch) / n if n else None),
                    "conditional_concordance_among_calls": fmt_float(len(exact) / len(concrete) if concrete else None),
                    "ci_method": "none",
                    "claim_status": "formal_phase16_initial_BVDV1_E2_NS4B_LOO_under_frozen_rule",
                    "notes": "Raw counts should accompany rates; sparse subtype denominators are not generalizable performance claims.",
                }
            )
    return out


def cross_call_rows(region_rows):
    rows = []
    for r in region_rows:
        if r["region_call_matches_truth"] == "no":
            rows.append(
                {
                    "query_accession": r["query_accession"],
                    "region_id": r["region_id"],
                    "truth_subtype": r["truth_subtype"],
                    "raw_observed_subtype": r["observed_subtype_raw"],
                    "raw_lwr": r["observed_lwr"],
                    "raw_alwr": r["observed_alwr"],
                    "phase16_region_status": "raw_region_cross_call_candidate",
                    "phase16_action": "refuse_combined_subtype_call_under_two_region_consensus_rule",
                    "notes": "NS4B BVDV-1d/BVDV-1p reciprocal cross-call signal from Phase 15",
                }
            )
    return rows


def write_rules_yaml(path, phase15_dir):
    lines = [
        "rule_id: phase16_caller_refusal_v1",
        "release: v1.8.0",
        f"generated: {dt.datetime.now().isoformat(timespec='seconds')}",
        "scope: BVDV-1_initial_truth_seed_E2_NS4B_leave_one_out",
        f"phase15_input_dir: {phase15_dir}",
        "allowed_regions:",
        "  - e2",
        "  - ns4b",
        "allowed_truth_subtypes:",
    ]
    lines.extend(f"  - {s}" for s in ALLOWED_TRUTH_SUBTYPES)
    lines.extend(
        [
            "per_region_rules:",
            "  require_jplace_parseable: true",
            "  require_gappa_per_query_parseable: true",
            f"  min_lwr_inclusive: {MIN_LWR}",
            f"  min_alwr_inclusive: {MIN_ALWR}",
            f"  lwr_alwr_epsilon: {LWR_ALWR_EPSILON}",
            "  group_only_or_unassigned_labels:",
            "    - group_only",
            "    - unassigned",
            "    - blank",
            "  group_only_or_unassigned_action: no_call_group_only_or_unassigned",
            "  ns4b_1d_1p_singleton_guard:",
            "    subtypes:",
            "      - BVDV-1d",
            "      - BVDV-1p",
            "    evidence: reciprocal NS4B cross-calls observed in Phase 15",
            "    applies_when: ns4b_subtype_in_pair_and_e2_same_subtype_candidate_is_absent",
            "    action: refuse_subtype",
            "combined_rules:",
            "  require_both_regions_parseable: true",
            "  require_both_regions_subtype_candidate: true",
            "  require_exact_subtype_agreement: true",
            "  allow_single_region_subtype_call: false",
            "  two_regions_same_subtype: subtype_call",
            "  one_region_assigned_other_region_no_call: no_call_single_region_subtype_only",
            "  two_regions_different_subtypes: discordant_no_call",
            "  no_regions_assigned_group_only_or_unassigned: no_call_no_subtype_resolution",
            "benchmark_metric_policy:",
            "  exact_call_yield_denominator: n_eligible_jobs",
            "  concrete_mismatch_rate_denominator: n_eligible_jobs",
            "  call_rate_denominator: all_records",
            "  no_call_rate_denominator: all_records",
            "  conditional_concordance_denominator: concrete_subtype_calls",
            "  macro_f1_status: not_reported_in_phase16_due_to_small_subtype_denominators_and_refusal_caller",
            "claim_boundary:",
            "  allowed:",
            "    - frozen rule definition",
            "    - formal Phase 16 BVDV-1 initial truth-seed E2/NS4B LOO benchmark under this rule",
            "    - exact-call yield, call rate, no-call rate, concrete mismatch rate, and conditional concordance for this dataset only",
            "  forbidden:",
            "    - production classifier performance",
            "    - BVDV-2 or HoBi-like subtype performance",
            "    - final claims for subtypes without adequate denominators",
            "    - replacing manual subtype curation with raw gappa taxopaths",
        ]
    )
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--resource-dir", required=True)
    parser.add_argument("--date", default=dt.date.today().isoformat())
    args = parser.parse_args()

    resource_dir = Path(args.resource_dir)
    phase15_dir = resource_dir / "phase15_bvdv1_e2_ns4b_loo_placement_2026-05-05"
    outdir = resource_dir / f"phase16_caller_refusal_benchmark_2026-05-05"
    outdir.mkdir(parents=True, exist_ok=True)

    observations_path = phase15_dir / "v1_8_phase15_call_observations.tsv"
    taxon_manifest_path = phase15_dir / "v1_8_phase15_taxon_map_manifest.tsv"
    phase15_validation_path = phase15_dir / "v1_8_phase15_validation.tsv"
    observations = read_tsv(observations_path)
    taxon_rows = read_tsv(taxon_manifest_path)
    phase15_validation = read_tsv(phase15_validation_path)

    region_call_rows = [apply_region_filter(r) for r in observations]
    by_acc = defaultdict(list)
    for row in region_call_rows:
        by_acc[row["query_accession"]].append(row)
    combined_rows = [combine_accession(rows) for _, rows in sorted(by_acc.items())]

    region_metric_rows = region_metrics(region_call_rows)
    combined_metric_rows = combined_metrics(combined_rows)
    benchmark_per_region_rows = per_region_summary_rows(region_call_rows)
    benchmark_combined_rows = combined_two_region_call_rows(combined_rows, region_call_rows)
    benchmark_refusal_rows = benchmark_refusal_no_call_summary(region_call_rows, combined_rows)
    benchmark_confusion_long_rows = benchmark_confusion_matrix_long(region_call_rows, combined_rows)
    benchmark_metrics_rows = metrics_summary_rows(region_call_rows, combined_rows)
    region_confusion = []
    for region in REGIONS:
        subset = [r for r in region_call_rows if r["region_id"] == region]
        region_confusion.extend(confusion_rows(subset, "truth_subtype", "region_final_subtype", f"region_{region}"))
    combined_confusion = confusion_rows(combined_rows, "truth_subtype", "combined_final_subtype", "combined")
    refusal_rows = refusal_summary(region_call_rows, combined_rows)
    cross_rows = cross_call_rows(region_call_rows)

    validation_rows = []
    validation_rows.append({"check": "phase15_observation_rows", "observed": str(len(observations)), "expected": "62", "passed": str(len(observations) == 62).lower(), "note": ""})
    validation_rows.append({"check": "combined_accessions", "observed": str(len(combined_rows)), "expected": "31", "passed": str(len(combined_rows) == 31).lower(), "note": ""})
    validation_rows.append({"check": "two_regions_per_accession", "observed": ";".join(sorted(set(str(len(v)) for v in by_acc.values()))), "expected": "2", "passed": str(set(len(v) for v in by_acc.values()) == {2}).lower(), "note": ""})
    validation_rows.append({"check": "all_phase15_rows_parseable", "observed": str(sum(1 for r in observations if r["jplace_parse_status"] == "parseable" and r["gappa_parse_status"] == "parseable")), "expected": "62", "passed": str(all(r["jplace_parse_status"] == "parseable" and r["gappa_parse_status"] == "parseable" for r in observations)).lower(), "note": ""})
    validation_rows.append({"check": "taxon_map_near_neighbors_absent", "observed": str(sum(1 for r in taxon_rows if r["reference_accession"] in {"PP812599", "PP812600"})), "expected": "0", "passed": str(all(r["reference_accession"] not in {"PP812599", "PP812600"} for r in taxon_rows)).lower(), "note": ""})
    validation_rows.append({"check": "taxon_map_no_nearest_hint_labels", "observed": str(sum(1 for r in taxon_rows if "nearest:" in r["taxopath"])), "expected": "0", "passed": str(all("nearest:" not in r["taxopath"] for r in taxon_rows)).lower(), "note": ""})
    validation_rows.append({"check": "taxon_label_sources_controlled", "observed": ";".join(sorted(set(r["taxon_label_source"] for r in taxon_rows))), "expected": "group_only_unassigned_non_truth_reference;phase11_truth_seed", "passed": str(set(r["taxon_label_source"] for r in taxon_rows) <= {"group_only_unassigned_non_truth_reference", "phase11_truth_seed"}).lower(), "note": ""})
    validation_rows.append({"check": "ns4b_cross_calls_captured_for_review", "observed": str(len(cross_rows)), "expected": "2", "passed": str(len(cross_rows) == 2).lower(), "note": "The two Phase 15 NS4B BVDV-1d/1p cross-call candidates are recorded in the review table."})
    validation_rows.append({"check": "combined_wrong_calls", "observed": str(sum(1 for r in combined_rows if r["combined_call_matches_truth"] == "no")), "expected": "0", "passed": str(all(r["combined_call_matches_truth"] != "no" for r in combined_rows)).lower(), "note": "Under frozen consensus rule, single-region NS4B d/p cross-calls are refused rather than emitted."})
    validation_rows.append({"check": "phase15_validation_had_no_failed_checks", "observed": str(sum(1 for r in phase15_validation if r["passed"] != "true")), "expected": "0", "passed": str(all(r["passed"] == "true" for r in phase15_validation)).lower(), "note": ""})
    validation_rows.append({"check": "combined_consensus_calls", "observed": str(sum(1 for r in combined_rows if r["combined_final_subtype"])), "expected": "8", "passed": str(sum(1 for r in combined_rows if r["combined_final_subtype"]) == 8).lower(), "note": "Two-region consensus subtype calls after LWR/aLWR epsilon."})

    write_rules_yaml(outdir / "subtype_caller_refusal_rules_v1_8_phase16.yml", phase15_dir)
    write_tsv(
        outdir / "v1_8_phase16_region_call_table.tsv",
        region_call_rows,
        [
            "job_id",
            "region_id",
            "query_accession",
            "truth_species_group",
            "truth_subtype",
            "observed_taxopath",
            "observed_subtype_raw",
            "observed_lwr",
            "observed_alwr",
            "region_call_status",
            "region_refusal_reason",
            "region_final_subtype",
            "region_confidence_tier",
            "region_call_matches_truth",
            "rule_version",
        ],
    )
    write_tsv(
        outdir / "v1_8_phase16_combined_call_table.tsv",
        combined_rows,
        [
            "query_accession",
            "truth_species_group",
            "truth_subtype",
            "e2_region_call_status",
            "e2_region_final_subtype",
            "e2_observed_lwr",
            "e2_observed_alwr",
            "e2_refusal_reason",
            "ns4b_region_call_status",
            "ns4b_region_final_subtype",
            "ns4b_observed_lwr",
            "ns4b_observed_alwr",
            "ns4b_refusal_reason",
            "combined_call_status",
            "combined_refusal_or_assignment_reason",
            "combined_final_subtype",
            "combined_confidence_tier",
            "combined_call_matches_truth",
            "rule_version",
        ],
    )
    metric_fields = ["benchmark_scope", "n_eligible_jobs", "n_concrete_subtype_calls", "n_no_call_total", "n_exact_subtype_matches", "n_concrete_subtype_mismatches", "conditional_concordance_among_calls", "call_rate", "no_call_rate", "exact_call_yield", "concrete_mismatch_rate", "denominator_policy", "metric_status"]
    write_tsv(outdir / "v1_8_phase16_region_benchmark_metrics.tsv", region_metric_rows, metric_fields)
    write_tsv(outdir / "v1_8_phase16_combined_benchmark_metrics.tsv", combined_metric_rows, metric_fields)
    write_tsv(outdir / "v1_8_phase16_region_confusion_matrix.tsv", region_confusion, ["scope", "truth_subtype", "predicted_label", "count", "matrix_policy"])
    write_tsv(outdir / "v1_8_phase16_combined_confusion_matrix.tsv", combined_confusion, ["scope", "truth_subtype", "predicted_label", "count", "matrix_policy"])
    write_tsv(outdir / "v1_8_phase16_refusal_summary.tsv", refusal_rows, ["scope", "status_or_reason", "count"])
    write_tsv(outdir / "v1_8_phase16_cross_call_review.tsv", cross_rows, ["query_accession", "region_id", "truth_subtype", "raw_observed_subtype", "raw_lwr", "raw_alwr", "phase16_region_status", "phase16_action", "notes"])
    write_tsv(outdir / "v1_8_phase16_benchmark_per_region_summary.tsv", benchmark_per_region_rows, ["benchmark_id", "caller_id", "region_id", "truth_species_group", "truth_subtype", "n_planned_jobs", "n_eligible_jobs", "n_parseable_jobs", "n_pipeline_fail", "n_concrete_subtype_calls", "n_exact_subtype_matches", "n_concrete_subtype_mismatches", "n_group_only_calls", "n_unassigned_calls", "n_no_call_total", "call_rate", "no_call_rate", "exact_call_yield", "concrete_mismatch_rate", "conditional_concordance", "observed_subtype_counts", "denominator_policy", "call_rule_id", "claim_status"])
    write_tsv(outdir / "v1_8_phase16_benchmark_combined_two_region_calls.tsv", benchmark_combined_rows, ["benchmark_id", "query_accession", "truth_species_group", "truth_subtype", "e2_job_status", "e2_observed_subtype", "e2_observed_lwr", "e2_observed_alwr", "ns4b_job_status", "ns4b_observed_subtype", "ns4b_observed_lwr", "ns4b_observed_alwr", "combined_call_status", "combined_observed_subtype", "combined_reason", "combined_matches_truth", "call_rule_id", "denominator_policy", "claim_status"])
    write_tsv(outdir / "v1_8_phase16_benchmark_refusal_no_call_summary.tsv", benchmark_refusal_rows, ["benchmark_id", "caller_id", "region_id", "truth_subtype", "refusal_reason", "n_refusals", "n_eligible_jobs", "refusal_rate", "denominator_policy", "claim_status"])
    write_tsv(outdir / "v1_8_phase16_benchmark_confusion_matrix_long.tsv", benchmark_confusion_long_rows, ["benchmark_id", "caller_id", "matrix_scope", "truth_label", "predicted_label", "n", "row_denominator", "row_fraction", "call_rule_id", "claim_status"])
    write_tsv(outdir / "v1_8_phase16_benchmark_metrics_summary.tsv", benchmark_metrics_rows, ["benchmark_id", "caller_id", "metric_scope", "truth_subtype", "n_eligible_jobs", "n_parseable_jobs", "n_concrete_subtype_calls", "n_exact_subtype_matches", "n_concrete_subtype_mismatches", "n_no_call_total", "call_rate", "no_call_rate", "exact_call_yield", "concrete_mismatch_rate", "conditional_concordance_among_calls", "ci_method", "claim_status", "notes"])
    write_tsv(outdir / "v1_8_phase16_validation.tsv", validation_rows, ["check", "observed", "expected", "passed", "note"])

    snapshot = [
        f"generated: {dt.datetime.now().isoformat(timespec='seconds')}",
        "release: v1.8.0",
        "phase: 16_caller_refusal_benchmark",
        f"resource_dir: {resource_dir}",
        f"phase15_dir: {phase15_dir}",
        f"phase15_call_observations_md5: {md5_file(observations_path)}",
        f"phase15_taxon_map_manifest_md5: {md5_file(taxon_manifest_path)}",
        "rule_id: phase16_caller_refusal_v1",
        "claim_boundary: formal benchmark under frozen Phase16 BVDV-1 E2/NS4B LOO rule only",
    ]
    (outdir / "v1_8_phase16_input_snapshot.yml").write_text("\n".join(snapshot) + "\n", encoding="utf-8")
    (outdir / "phase16_claim_guardrails.md").write_text(
        "# Phase 16 Claim Guardrails\n\n"
        "Allowed: frozen caller/refusal rule, BVDV-1 initial truth-seed E2/NS4B leave-one-out benchmark under that rule, exact-call yield, conditional concordance among emitted calls, call rate, no-call rate, and concrete mismatch rate over total records.\n\n"
        "Forbidden: production classifier performance, BVDV-2 or HoBi-like subtype performance, replacing manual curation with raw gappa taxopaths, or broad subtype-performance claims for sparse subtype denominators.\n",
        encoding="utf-8",
    )
    (outdir / "README_phase16_caller_refusal_benchmark.md").write_text(
        "# BVDV v1.8 Phase 16 Caller/Refusal Rule And Benchmark\n\n"
        "Phase 16 freezes a conservative caller/refusal rule before reporting formal benchmark tables for the Phase 11 BVDV-1 E2/NS4B leave-one-out truth seed.\n\n"
        "Core rule points:\n"
        f"- Per-region calls require parseable EPA-ng/gappa output and LWR/aLWR >= {MIN_LWR}.\n"
        "- `group_only`, `unassigned`, and blank subtype outputs are refused as no subtype resolution.\n"
        "- NS4B BVDV-1d/BVDV-1p calls are refused because Phase 15 showed reciprocal cross-call behavior for this pair.\n"
        "- A subtype is called only when E2 and NS4B both emit the same concrete subtype candidate.\n"
        "- Single-region subtype candidates are refused as `single_region_subtype_only`.\n\n"
        "Core outputs:\n"
        "- `subtype_caller_refusal_rules_v1_8_phase16.yml`\n"
        "- `v1_8_phase16_region_call_table.tsv`\n"
        "- `v1_8_phase16_combined_call_table.tsv`\n"
        "- `v1_8_phase16_region_benchmark_metrics.tsv`\n"
        "- `v1_8_phase16_combined_benchmark_metrics.tsv`\n"
        "- `v1_8_phase16_region_confusion_matrix.tsv`\n"
        "- `v1_8_phase16_combined_confusion_matrix.tsv`\n"
        "- `v1_8_phase16_refusal_summary.tsv`\n"
        "- `v1_8_phase16_cross_call_review.tsv`\n"
        "- `v1_8_phase16_benchmark_per_region_summary.tsv`\n"
        "- `v1_8_phase16_benchmark_combined_two_region_calls.tsv`\n"
        "- `v1_8_phase16_benchmark_refusal_no_call_summary.tsv`\n"
        "- `v1_8_phase16_benchmark_confusion_matrix_long.tsv`\n"
        "- `v1_8_phase16_benchmark_metrics_summary.tsv`\n"
        "- `v1_8_phase16_validation.tsv`\n",
        encoding="utf-8",
    )

    failed = [r for r in validation_rows if r["passed"] != "true"]
    print(f"Phase 16 output: {outdir}")
    print(f"validation_failed={len(failed)}")
    for row in failed:
        print(f"FAILED {row['check']}: {row['observed']} expected {row['expected']} ({row['note']})")


if __name__ == "__main__":
    main()
