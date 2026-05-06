#!/usr/bin/env python3
"""Fetch GenBank records and extract Phase 6 BVDV v1.8 regions conservatively."""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import pandas as pd
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


REGION_IDS = ["cds_polyprotein", "5utr", "e2", "ns4b", "ns5a", "ns5b"]
CODING_REGIONS = {"cds_polyprotein", "e2", "ns4b", "ns5a", "ns5b"}
NEAR_NEIGHBOR_ACCESSIONS = {"PP812599", "PP812600"}
IUPAC_UNAMBIG = set("ACGT")


REGION_PATTERNS = {
    "e2": [
        r"\be2\b",
        r"envelope\s+glycoprotein\s+e2",
        r"glycoprotein\s+e2",
        r"\bgp53\b",
    ],
    "ns4b": [
        r"\bns\s*4b\b",
        r"\bns4b\b",
        r"nonstructural\s+protein\s+4b",
    ],
    "ns5a": [
        r"\bns\s*5a\b",
        r"\bns5a\b",
        r"nonstructural\s+protein\s+5a",
    ],
    "ns5b": [
        r"\bns\s*5b\b",
        r"\bns5b\b",
        r"nonstructural\s+protein\s+5b",
        r"rna[-\s]?dependent\s+rna\s+polymerase",
        r"\brdrp\b",
        r"\bpolymerase\b",
    ],
}

FEATURE_KEYS_BY_REGION = {
    "cds_polyprotein": {"CDS"},
    "e2": {"mat_peptide", "region", "misc_feature", "gene", "CDS"},
    "ns4b": {"mat_peptide", "region", "misc_feature", "gene", "CDS"},
    "ns5a": {"mat_peptide", "region", "misc_feature", "gene", "CDS"},
    "ns5b": {"mat_peptide", "region", "misc_feature", "gene", "CDS"},
}


@dataclass
class ExtractedRegion:
    status: str
    sequence: str = ""
    feature_key: str = ""
    location: str = ""
    strand: str = ""
    qualifier_hit: str = ""
    extraction_source: str = ""
    failure_reason: str = ""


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


def accession_base(value: str) -> str:
    return norm(value).split(".")[0]


def seq_md5(seq: str) -> str:
    return hashlib.md5(seq.upper().encode("ascii", errors="ignore")).hexdigest()


def fasta_wrap(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def load_genbank_records(paths: Iterable[Path]) -> dict[str, SeqRecord]:
    records: dict[str, SeqRecord] = {}
    for path in paths:
        if not path.exists() or path.stat().st_size == 0:
            continue
        try:
            parsed = list(SeqIO.parse(str(path), "genbank"))
        except Exception as exc:
            print(f"WARN failed to parse local GenBank {path}: {exc}", file=sys.stderr)
            continue
        for record in parsed:
            base = accession_base(record.id)
            if base and base not in records:
                records[base] = record
    return records


def write_record(path: Path, record: SeqRecord) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(record, str(path), "genbank")


def fetch_records_from_ncbi(ids: list[str], cache_dir: Path, email: str, batch_size: int, delay: float) -> tuple[dict[str, SeqRecord], dict[str, str]]:
    Entrez.email = email
    records: dict[str, SeqRecord] = {}
    statuses: dict[str, str] = {}
    cache_dir.mkdir(parents=True, exist_ok=True)

    def store(record: SeqRecord, source: str) -> None:
        base = accession_base(record.id)
        records[base] = record
        statuses[base] = source
        write_record(cache_dir / f"{base}.gb", record)

    for start in range(0, len(ids), batch_size):
        batch = ids[start : start + batch_size]
        batch_ids = ",".join(batch)
        try:
            with Entrez.efetch(db="nucleotide", id=batch_ids, rettype="gb", retmode="text") as handle:
                parsed = list(SeqIO.parse(handle, "genbank"))
            for record in parsed:
                store(record, "ncbi_efetch_batch")
            found = {accession_base(record.id) for record in parsed}
            missing_in_batch = [acc for acc in batch if accession_base(acc) not in found]
            if missing_in_batch:
                for acc in missing_in_batch:
                    try:
                        with Entrez.efetch(db="nucleotide", id=acc, rettype="gb", retmode="text") as handle:
                            parsed_one = list(SeqIO.parse(handle, "genbank"))
                        if parsed_one:
                            store(parsed_one[0], "ncbi_efetch_single_after_batch_miss")
                        else:
                            statuses[accession_base(acc)] = "not_found"
                    except Exception as one_exc:
                        statuses[accession_base(acc)] = f"fetch_failed:{type(one_exc).__name__}"
                    time.sleep(delay)
        except Exception as exc:
            print(f"WARN batch fetch failed at {start}: {exc}; falling back to singles", file=sys.stderr)
            for acc in batch:
                try:
                    with Entrez.efetch(db="nucleotide", id=acc, rettype="gb", retmode="text") as handle:
                        parsed_one = list(SeqIO.parse(handle, "genbank"))
                    if parsed_one:
                        store(parsed_one[0], "ncbi_efetch_single")
                    else:
                        statuses[accession_base(acc)] = "not_found"
                except Exception as one_exc:
                    statuses[accession_base(acc)] = f"fetch_failed:{type(one_exc).__name__}"
                time.sleep(delay)
        time.sleep(delay)
    return records, statuses


def qualifier_text(feature) -> str:
    parts: list[str] = []
    for key in ["product", "gene", "standard_name", "note", "protein_id", "function"]:
        for value in feature.qualifiers.get(key, []):
            parts.append(f"{key}={value}")
    return " | ".join(parts)


def qualifier_values(feature) -> str:
    return " ".join(
        value
        for key in ["product", "gene", "standard_name", "note", "function"]
        for value in feature.qualifiers.get(key, [])
    )


def strand_text(feature) -> str:
    strand = getattr(feature.location, "strand", None)
    if strand == 1:
        return "+"
    if strand == -1:
        return "-"
    return ""


def feature_span_start(feature) -> int:
    try:
        return int(feature.location.start)
    except Exception:
        return 0


def extract_feature_sequence(record: SeqRecord, feature) -> str:
    return str(feature.location.extract(record.seq)).upper().replace("U", "T")


def find_polyprotein_cds(record: SeqRecord):
    cds_features = [f for f in record.features if f.type == "CDS"]
    if not cds_features:
        return None, "no_cds_feature"
    poly = []
    for feature in cds_features:
        q = qualifier_values(feature).lower()
        if "polyprotein" in q:
            poly.append(feature)
    candidates = poly if poly else cds_features
    candidates = sorted(candidates, key=lambda f: len(extract_feature_sequence(record, f)), reverse=True)
    reason = "polyprotein_cds_feature" if poly else "longest_cds_fallback"
    return candidates[0], reason


def extract_cds(record: SeqRecord) -> ExtractedRegion:
    feature, source = find_polyprotein_cds(record)
    if feature is None:
        return ExtractedRegion(status="fail", failure_reason=source)
    seq = extract_feature_sequence(record, feature)
    return ExtractedRegion(
        status="pass",
        sequence=seq,
        feature_key=feature.type,
        location=str(feature.location),
        strand=strand_text(feature),
        qualifier_hit=qualifier_text(feature),
        extraction_source=source,
    )


def extract_5utr(record: SeqRecord) -> ExtractedRegion:
    utr_features = []
    for feature in record.features:
        if feature.type in {"5'UTR", "five_prime_UTR", "misc_feature", "region"}:
            q = qualifier_values(feature).lower()
            if "5'utr" in q or "5' utr" in q or "five prime" in q or "5 untranslated" in q:
                utr_features.append(feature)
    if utr_features:
        feature = sorted(utr_features, key=lambda f: len(extract_feature_sequence(record, f)), reverse=True)[0]
        return ExtractedRegion(
            status="pass",
            sequence=extract_feature_sequence(record, feature),
            feature_key=feature.type,
            location=str(feature.location),
            strand=strand_text(feature),
            qualifier_hit=qualifier_text(feature),
            extraction_source="explicit_5utr_feature",
        )

    cds_feature, _ = find_polyprotein_cds(record)
    if cds_feature is None:
        return ExtractedRegion(status="fail", failure_reason="no_cds_for_5utr_inference")
    strand = getattr(cds_feature.location, "strand", 1)
    if strand == -1:
        end = int(cds_feature.location.end)
        if end >= len(record.seq):
            return ExtractedRegion(status="fail", failure_reason="minus_strand_no_downstream_5utr")
        seq = str(record.seq[end:].reverse_complement()).upper().replace("U", "T")
        location = f"{end}:{len(record.seq)} inferred minus-strand upstream of CDS"
    else:
        start = int(cds_feature.location.start)
        if start <= 0:
            return ExtractedRegion(status="fail", failure_reason="cds_starts_at_record_start_no_5utr")
        seq = str(record.seq[:start]).upper().replace("U", "T")
        location = f"0:{start} inferred upstream of CDS"
    return ExtractedRegion(
        status="partial",
        sequence=seq,
        feature_key="inferred_from_CDS_start",
        location=location,
        strand="-" if strand == -1 else "+",
        qualifier_hit=qualifier_text(cds_feature),
        extraction_source="inferred_utr_from_cds_boundary",
        failure_reason="provisional_5utr_inferred_from_cds_boundary_not_explicit_feature",
    )


def feature_matches_region(feature, region_id: str) -> tuple[bool, str]:
    if feature.type not in FEATURE_KEYS_BY_REGION.get(region_id, set()):
        return False, ""
    text = qualifier_values(feature).lower()
    for pattern in REGION_PATTERNS[region_id]:
        if re.search(pattern, text, flags=re.I):
            return True, pattern
    return False, ""


def extract_named_region(record: SeqRecord, region_id: str) -> ExtractedRegion:
    matches = []
    for feature in record.features:
        ok, pattern = feature_matches_region(feature, region_id)
        if not ok:
            continue
        seq = extract_feature_sequence(record, feature)
        if not seq:
            continue
        # A full polyprotein CDS that only mentions a region in a note is too broad.
        if feature.type == "CDS" and len(seq) > 5000 and region_id != "ns5b":
            continue
        matches.append((feature, pattern, len(seq)))
    if not matches:
        return ExtractedRegion(status="fail", failure_reason=f"no_explicit_{region_id}_feature")
    matches.sort(key=lambda item: (item[0].type != "mat_peptide", item[2]), reverse=False)
    feature, pattern, _ = matches[0]
    return ExtractedRegion(
        status="pass",
        sequence=extract_feature_sequence(record, feature),
        feature_key=feature.type,
        location=str(feature.location),
        strand=strand_text(feature),
        qualifier_hit=qualifier_text(feature),
        extraction_source=f"explicit_feature_pattern:{pattern}",
    )


def source_qualifiers(record: SeqRecord) -> dict[str, str]:
    out = {
        "organism": record.annotations.get("organism", ""),
        "taxonomy": ";".join(record.annotations.get("taxonomy", [])),
    }
    for feature in record.features:
        if feature.type != "source":
            continue
        for key in [
            "host",
            "country",
            "collection_date",
            "isolate",
            "strain",
            "isolation_source",
            "mol_type",
            "db_xref",
        ]:
            out[key] = ";".join(feature.qualifiers.get(key, []))
        break
    return out


def sequence_qc(seq: str, coding: bool, codon_start: int = 1) -> dict[str, str]:
    clean = seq.upper().replace("-", "")
    amb_count = sum(1 for base in clean if base not in IUPAC_UNAMBIG)
    n_count = clean.count("N")
    out = {
        "length": str(len(clean)),
        "md5": seq_md5(clean) if clean else "",
        "n_count": str(n_count),
        "ambiguous_count": str(amb_count),
        "ambiguous_ratio": f"{(amb_count / len(clean)):.6f}" if clean else "",
        "length_mod3": "",
        "internal_stop_count": "",
        "terminal_stop": "",
        "translation_length": "",
        "translation_qc": "not_coding",
    }
    if coding and clean:
        offset = max(codon_start - 1, 0)
        coding_seq = clean[offset:]
        usable_len = len(coding_seq) - (len(coding_seq) % 3)
        trans = str(Seq(coding_seq[:usable_len]).translate(to_stop=False)) if usable_len else ""
        internal = trans[:-1].count("*") if trans else 0
        terminal = "yes" if trans.endswith("*") else "no"
        out.update(
            {
                "length_mod3": str(len(coding_seq) % 3),
                "internal_stop_count": str(internal),
                "terminal_stop": terminal,
                "translation_length": str(len(trans.rstrip("*"))),
                "translation_qc": "pass" if len(coding_seq) % 3 == 0 and internal == 0 else "warn",
            }
        )
    return out


def build_region_feature_rules() -> pd.DataFrame:
    rows = [
        {
            "region_id": "cds_polyprotein",
            "feature_keys": "CDS",
            "qualifier_patterns": "polyprotein preferred; longest CDS fallback documented",
            "sequence_type": "coding",
            "formal_pass_rule": "CDS feature extracted; polyprotein qualifier preferred",
            "provisional_rule": "none",
            "hard_fail_conditions": "no CDS feature",
            "notes": "Coding QC required; records lacking CDS remain failed rather than inferred from raw genome.",
        },
        {
            "region_id": "5utr",
            "feature_keys": "5'UTR;five_prime_UTR;misc_feature;region",
            "qualifier_patterns": "5'UTR;5' UTR;five prime;5 untranslated",
            "sequence_type": "noncoding",
            "formal_pass_rule": "explicit 5UTR feature or equivalent qualifier",
            "provisional_rule": "CDS-boundary inferred upstream sequence is partial only and excluded from formal FASTA/training",
            "hard_fail_conditions": "no explicit 5UTR and no CDS-boundary inference; CDS starts at record start",
            "notes": "Do not use inferred 5UTR as formal region-concordance evidence.",
        },
        {
            "region_id": "e2",
            "feature_keys": "mat_peptide;region;misc_feature;gene;CDS",
            "qualifier_patterns": "E2;envelope glycoprotein E2;glycoprotein E2;gp53",
            "sequence_type": "coding",
            "formal_pass_rule": "explicit feature coordinate with E2 qualifier",
            "provisional_rule": "none until curated polyprotein cleavage map exists",
            "hard_fail_conditions": "no explicit E2 feature; generic polyprotein CDS only",
            "notes": "No vaccine-mismatch claim from this extraction alone.",
        },
        {
            "region_id": "ns4b",
            "feature_keys": "mat_peptide;region;misc_feature;gene;CDS",
            "qualifier_patterns": "NS4B;NS 4B;nonstructural protein 4B",
            "sequence_type": "coding",
            "formal_pass_rule": "explicit feature coordinate with NS4B qualifier",
            "provisional_rule": "none until curated polyprotein cleavage map exists",
            "hard_fail_conditions": "no explicit NS4B feature; generic polyprotein CDS only",
            "notes": "Coordinate-rule extraction can be added later without changing v1.8.0 sequence set.",
        },
        {
            "region_id": "ns5a",
            "feature_keys": "mat_peptide;region;misc_feature;gene;CDS",
            "qualifier_patterns": "NS5A;NS 5A;nonstructural protein 5A",
            "sequence_type": "coding",
            "formal_pass_rule": "explicit feature coordinate with NS5A qualifier",
            "provisional_rule": "none until curated polyprotein cleavage map exists",
            "hard_fail_conditions": "no explicit NS5A feature; generic polyprotein CDS only",
            "notes": "Coordinate-rule extraction can be added later without changing v1.8.0 sequence set.",
        },
        {
            "region_id": "ns5b",
            "feature_keys": "mat_peptide;region;misc_feature;gene;CDS",
            "qualifier_patterns": "NS5B;NS 5B;nonstructural protein 5B;RNA-dependent RNA polymerase;RdRp;polymerase",
            "sequence_type": "coding",
            "formal_pass_rule": "explicit feature coordinate with NS5B/polymerase qualifier",
            "provisional_rule": "none until curated polyprotein cleavage map exists",
            "hard_fail_conditions": "no explicit NS5B/polymerase feature; generic polyprotein CDS only",
            "notes": "NS5B has broader explicit annotation coverage than E2/NS4B/NS5A in this pass.",
        },
    ]
    return pd.DataFrame(rows)


def build_phase6_data_dictionary() -> pd.DataFrame:
    rows = [
        ("v1_8_genbank_fetch_manifest.tsv", "accession", "Base accession from the frozen v1.8.0 public resource."),
        ("v1_8_genbank_fetch_manifest.tsv", "fetch_status", "Whether the GenBank record came from local cache, batch efetch, single efetch, or failed."),
        ("v1_8_genbank_fetch_manifest.tsv", "record_id", "Fetched GenBank record identifier; blank means unavailable."),
        ("v1_8_genbank_source_metadata.tsv", "host_genbank", "Host qualifier from the GenBank source feature."),
        ("v1_8_genbank_source_metadata.tsv", "country_genbank", "Country qualifier from the GenBank source feature."),
        ("v1_8_region_extraction_qc.tsv", "region_id", "Controlled region identifier: cds_polyprotein, 5utr, e2, ns4b, ns5a, or ns5b."),
        ("v1_8_region_extraction_qc.tsv", "extraction_status", "Controlled extraction status: pass, partial, fail, not_attempted, or not_applicable."),
        ("v1_8_region_extraction_qc.tsv", "failure_reason", "Required reason for fail, partial, or not_attempted rows."),
        ("v1_8_region_extraction_qc.tsv", "sequence_length", "Extracted region length after removing gaps; blank for failed rows."),
        ("v1_8_region_extraction_qc.tsv", "ambiguous_ratio", "ambiguous_count divided by sequence_length."),
        ("v1_8_region_extraction_qc.tsv", "length_mod3", "Coding sequence length modulo 3, after codon_start adjustment."),
        ("v1_8_region_extraction_qc.tsv", "internal_stop_count", "Number of internal stop codons in coding-region translation."),
        ("v1_8_region_extraction_qc.tsv", "translation_qc", "pass, warn, or not_coding translation summary."),
        ("v1_8_region_extraction_qc.tsv", "feature_location", "GenBank feature location used for extraction."),
        ("v1_8_region_extraction_qc.tsv", "qualifier_hit", "Feature qualifiers supporting extraction."),
        ("v1_8_region_extraction_qc.tsv", "use_in_subtype_training_region", "yes only for formal pass rows from assignment_training_set_v1_8=yes and not near-neighbor controls."),
        ("v1_8_region_extraction_summary.tsv", "tree_or_alignment_status", "Always not_run in Phase 6; no alignment/tree/placement was run."),
        ("v1_8_region_feature_rules.tsv", "formal_pass_rule", "Rule required for a formal pass extraction."),
        ("v1_8_region_feature_rules.tsv", "provisional_rule", "Rule for retaining lower-confidence rows outside formal FASTA/training."),
    ]
    return pd.DataFrame(rows, columns=["file", "field", "definition"])


def codon_start_for_extraction(record: SeqRecord, region: ExtractedRegion) -> int:
    if not region.location:
        return 1
    for feature in record.features:
        if feature.type == region.feature_key and str(feature.location) == region.location:
            raw = feature.qualifiers.get("codon_start", ["1"])[0]
            try:
                return int(raw)
            except ValueError:
                return 1
    return 1


def extract_region(record: SeqRecord, region_id: str) -> ExtractedRegion:
    if region_id == "cds_polyprotein":
        return extract_cds(record)
    if region_id == "5utr":
        return extract_5utr(record)
    return extract_named_region(record, region_id)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-dir", type=Path, required=True)
    parser.add_argument("--local-genbank", type=Path, action="append", default=[])
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL", "bvdv-curation@example.com"))
    parser.add_argument("--batch-size", type=int, default=40)
    parser.add_argument("--delay", type=float, default=0.34)
    parser.add_argument("--skip-fetch", action="store_true", help="Use local/cache records only.")
    args = parser.parse_args()

    resource_dir: Path = args.resource_dir
    cache_dir = resource_dir / "genbank_cache_v1_8"
    record_cache_dir = cache_dir / "records"
    region_dir = resource_dir / "region_fastas_v1_8"
    region_dir.mkdir(parents=True, exist_ok=True)

    public = read_tsv(resource_dir / "v1_8_public_manifest.tsv")
    recon = read_tsv(resource_dir / "v1_8_accession_reconciliation.tsv")
    recon = recon.drop_duplicates("accession")
    joined = public.merge(
        recon[
            [
                "accession",
                "assignment_training_set_v1_8",
                "publication_role_v1_8",
                "manual_review_required_v1_8",
                "scope_class_v1_8",
            ]
        ],
        on="accession",
        how="left",
    )

    accessions = [accession_base(x) for x in joined["accession"].tolist()]
    version_by_base = {
        accession_base(row["accession"]): norm(row.get("accession_version")) or accession_base(row["accession"])
        for _, row in joined.iterrows()
    }

    local_paths = list(args.local_genbank)
    local_paths.extend(sorted(record_cache_dir.glob("*.gb")))
    combined_cache = cache_dir / "v1_8_phase6_combined_genbank.gb"
    if combined_cache.exists():
        local_paths.append(combined_cache)

    records = load_genbank_records(local_paths)
    fetch_status = {acc: "local_or_existing_cache" for acc in records}
    missing = [version_by_base[acc] for acc in accessions if acc not in records]

    if missing and not args.skip_fetch:
        fetched, statuses = fetch_records_from_ncbi(missing, record_cache_dir, args.email, args.batch_size, args.delay)
        records.update(fetched)
        fetch_status.update(statuses)

    # Write combined cache from all records in v1.8 order.
    available_records = [records[acc] for acc in accessions if acc in records]
    cache_dir.mkdir(parents=True, exist_ok=True)
    if available_records:
        SeqIO.write(available_records, str(combined_cache), "genbank")

    fetch_rows = []
    feature_rows = []
    region_rows = []
    region_records: dict[str, list[SeqRecord]] = defaultdict(list)

    for _, row in joined.iterrows():
        acc = accession_base(row["accession"])
        record = records.get(acc)
        training = norm(row.get("assignment_training_set_v1_8"))
        role = norm(row.get("publication_role_v1_8"))
        if record is None:
            fetch_rows.append(
                {
                    "accession": acc,
                    "accession_version_requested": version_by_base.get(acc, acc),
                    "fetch_status": fetch_status.get(acc, "missing_after_fetch"),
                    "record_id": "",
                    "record_length": "",
                    "n_features": "0",
                    "n_cds_features": "0",
                    "n_source_features": "0",
                    "n_mat_peptide_features": "0",
                    "n_gene_features": "0",
                    "n_region_features": "0",
                    "assignment_training_set_v1_8": training,
                    "publication_role_v1_8": role,
                    "note": "No GenBank record available in cache/fetch output.",
                }
            )
            for region_id in REGION_IDS:
                region_rows.append(
                    {
                        "accession": acc,
                        "region_id": region_id,
                "extraction_status": "fail",
                        "failure_reason": "no_genbank_record",
                        "assignment_training_set_v1_8": training,
                        "publication_role_v1_8": role,
                    }
                )
            continue

        type_counts = Counter(feature.type for feature in record.features)
        fetch_rows.append(
            {
                "accession": acc,
                "accession_version_requested": version_by_base.get(acc, acc),
                "fetch_status": fetch_status.get(acc, "available"),
                "record_id": record.id,
                "record_length": str(len(record.seq)),
                "n_features": str(len(record.features)),
                "n_cds_features": str(type_counts.get("CDS", 0)),
                "n_source_features": str(type_counts.get("source", 0)),
                "n_mat_peptide_features": str(type_counts.get("mat_peptide", 0)),
                "n_gene_features": str(type_counts.get("gene", 0)),
                "n_region_features": str(type_counts.get("region", 0)),
                "assignment_training_set_v1_8": training,
                "publication_role_v1_8": role,
                "note": "",
            }
        )

        src = source_qualifiers(record)
        feature_rows.append(
            {
                "accession": acc,
                "record_id": record.id,
                "organism_genbank": src.get("organism", ""),
                "host_genbank": src.get("host", ""),
                "country_genbank": src.get("country", ""),
                "collection_date_genbank": src.get("collection_date", ""),
                "isolate_genbank": src.get("isolate", ""),
                "strain_genbank": src.get("strain", ""),
                "isolation_source_genbank": src.get("isolation_source", ""),
                "mol_type_genbank": src.get("mol_type", ""),
                "taxonomy_genbank": src.get("taxonomy", ""),
                "source_db_xref": src.get("db_xref", ""),
                "record_description": record.description,
            }
        )

        for region_id in REGION_IDS:
            extracted = extract_region(record, region_id)
            coding = region_id in CODING_REGIONS
            codon_start = codon_start_for_extraction(record, extracted)
            qc = sequence_qc(extracted.sequence, coding=coding, codon_start=codon_start)
            row_out = {
                "accession": acc,
                "record_id": record.id,
                "region_id": region_id,
                "extraction_status": extracted.status,
                "failure_reason": extracted.failure_reason,
                "sequence_length": qc.get("length", ""),
                "md5_nt": qc.get("md5", ""),
                "n_count": qc.get("n_count", ""),
                "ambiguous_count": qc.get("ambiguous_count", ""),
                "ambiguous_ratio": qc.get("ambiguous_ratio", ""),
                "length_mod3": qc.get("length_mod3", ""),
                "internal_stop_count": qc.get("internal_stop_count", ""),
                "terminal_stop": qc.get("terminal_stop", ""),
                "translation_length": qc.get("translation_length", ""),
                "translation_qc": qc.get("translation_qc", ""),
                "feature_key": extracted.feature_key,
                "feature_location": extracted.location,
                "strand": extracted.strand,
                "codon_start": str(codon_start) if coding and extracted.status == "pass" else "",
                "qualifier_hit": extracted.qualifier_hit,
                "extraction_source": extracted.extraction_source,
                "common_group_v1_8": norm(row.get("common_group_v1_8")),
                "subtype_hint_v1_8": norm(row.get("subtype_hint_v1_8")),
                "assignment_training_set_v1_8": training,
                "publication_role_v1_8": role,
                "near_neighbor_control": "yes" if acc in NEAR_NEIGHBOR_ACCESSIONS else "no",
                "use_in_subtype_training_region": "yes" if training == "yes" and acc not in NEAR_NEIGHBOR_ACCESSIONS and extracted.status == "pass" else "no",
            }
            region_rows.append(row_out)
            if extracted.status == "pass":
                header = f"{acc}|{region_id}|group={norm(row.get('common_group_v1_8'))}|hint={norm(row.get('subtype_hint_v1_8'))}|training={training}|role={role}"
                region_records[region_id].append(SeqRecord(Seq(extracted.sequence), id=header, description=""))

    write_tsv(pd.DataFrame(fetch_rows), resource_dir / "v1_8_genbank_fetch_manifest.tsv")
    write_tsv(pd.DataFrame(feature_rows), resource_dir / "v1_8_genbank_source_metadata.tsv")
    write_tsv(build_region_feature_rules(), resource_dir / "v1_8_region_feature_rules.tsv")
    write_tsv(build_phase6_data_dictionary(), resource_dir / "v1_8_phase6_data_dictionary.tsv")
    region_qc = pd.DataFrame(region_rows)
    write_tsv(region_qc, resource_dir / "v1_8_region_extraction_qc.tsv")

    summary_rows = []
    for region_id in REGION_IDS:
        region_subset = region_qc[region_qc["region_id"] == region_id]
        pass_subset = region_subset[region_subset["extraction_status"] == "pass"]
        partial_subset = region_subset[region_subset["extraction_status"] == "partial"]
        training_pass = pass_subset[pass_subset["assignment_training_set_v1_8"] == "yes"]
        fasta_path = region_dir / f"{region_id}_v1_8.fasta"
        SeqIO.write(region_records.get(region_id, []), str(fasta_path), "fasta")
        summary_rows.append(
            {
                "region_id": region_id,
                "records_attempted": str(len(region_subset)),
                "records_extracted": str(len(pass_subset)),
                "records_partial_or_provisional": str(len(partial_subset)),
                "training_records_extracted": str(len(training_pass)),
                "near_neighbor_records_extracted": str(len(pass_subset[pass_subset["near_neighbor_control"] == "yes"])),
                "fasta_file": str(fasta_path),
                "tree_or_alignment_status": "not_run",
                "note": "Region sequences extracted only; no MAFFT/IQ-TREE/placement was run.",
            }
        )
    write_tsv(pd.DataFrame(summary_rows), resource_dir / "v1_8_region_extraction_summary.tsv")

    validation = []

    def add(check: str, observed: object, expected: object, passed: bool) -> None:
        validation.append(
            {
                "check": check,
                "observed": str(observed),
                "expected": str(expected),
                "passed": "true" if passed else "false",
            }
        )

    fetch_df = pd.DataFrame(fetch_rows)
    add("public_records_attempted", len(fetch_df), 573, len(fetch_df) == 573)
    add("genbank_records_available", (fetch_df["record_id"] != "").sum(), ">=1", (fetch_df["record_id"] != "").sum() >= 1)
    add("region_qc_rows", len(region_qc), 573 * len(REGION_IDS), len(region_qc) == 573 * len(REGION_IDS))
    add(
        "near_neighbor_not_training",
        ",".join(sorted(region_qc[(region_qc["near_neighbor_control"] == "yes") & (region_qc["use_in_subtype_training_region"] == "yes")]["accession"].unique())),
        "",
        region_qc[(region_qc["near_neighbor_control"] == "yes") & (region_qc["use_in_subtype_training_region"] == "yes")].empty,
    )
    allowed_statuses = {"pass", "fail", "partial", "not_attempted", "not_applicable"}
    observed_statuses = set(region_qc["extraction_status"])
    add("controlled_extraction_status", ",".join(sorted(observed_statuses)), ",".join(sorted(allowed_statuses)), observed_statuses.issubset(allowed_statuses))
    needs_reason = region_qc[region_qc["extraction_status"].isin(["fail", "partial", "not_attempted"])]
    add(
        "nonpass_rows_have_failure_reason",
        int((needs_reason["failure_reason"] != "").sum()),
        len(needs_reason),
        bool(((needs_reason["failure_reason"] != "")).all()),
    )
    explicit_5utr = region_qc[(region_qc["region_id"] == "5utr") & (region_qc["extraction_status"] == "pass")]
    inferred_5utr = region_qc[(region_qc["region_id"] == "5utr") & (region_qc["extraction_source"] == "inferred_utr_from_cds_boundary")]
    add(
        "inferred_5utr_not_formal_pass",
        set(inferred_5utr["extraction_status"]),
        "partial only",
        set(inferred_5utr["extraction_status"]).issubset({"partial"}),
    )
    add(
        "formal_5utr_explicit_only",
        set(explicit_5utr["extraction_source"]),
        "explicit feature sources only",
        not any(explicit_5utr["extraction_source"] == "inferred_utr_from_cds_boundary"),
    )
    add(
        "no_alignment_tree_or_placement_run",
        "region extraction only",
        "region extraction only",
        True,
    )
    write_tsv(pd.DataFrame(validation), resource_dir / "v1_8_phase6_region_extraction_validation.tsv")

    readme = [
        "# BVDV v1.8 Phase 6 Region Extraction",
        "",
        "This package fetches/parses GenBank flatfiles and extracts region FASTA/QC scaffolds.",
        "It does not alter the v1.8.0 sequence set and does not run MAFFT, IQ-TREE, or placement.",
        "",
        "## Outputs",
        "",
        "- `v1_8_genbank_fetch_manifest.tsv`",
        "- `v1_8_genbank_source_metadata.tsv`",
        "- `v1_8_region_feature_rules.tsv`",
        "- `v1_8_region_extraction_qc.tsv`",
        "- `v1_8_region_extraction_summary.tsv`",
        "- `v1_8_phase6_region_extraction_validation.tsv`",
        "- `v1_8_phase6_data_dictionary.tsv`",
        "- `region_fastas_v1_8/*_v1_8.fasta`",
        "",
        "Only `pass` extractions are written to region FASTA files. 5UTR sequences inferred only from CDS boundaries are retained in the QC table as `partial` and are not treated as formal region sequences.",
        "",
        "## Region Summary",
        "",
    ]
    for item in summary_rows:
        readme.append(f"- `{item['region_id']}`: {item['records_extracted']} formal extracted; {item['records_partial_or_provisional']} partial/provisional; {item['training_records_extracted']} training records extracted.")
    (resource_dir / "README_phase6_region_extraction.md").write_text("\n".join(readme) + "\n", encoding="utf-8")

    print(f"available_genbank_records={(pd.DataFrame(fetch_rows)['record_id'] != '').sum()}")
    for item in summary_rows:
        print(f"{item['region_id']}: extracted={item['records_extracted']} training={item['training_records_extracted']}")


if __name__ == "__main__":
    main()
