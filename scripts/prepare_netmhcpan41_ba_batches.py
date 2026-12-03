#!/usr/bin/env python3
"""Prepare NetMHCpan-4.1 BA web-server batches from the SparQ binding holdout.

The current DTU NetMHCpan-4.1 web service accepts peptide inputs of 8 to
20,000 amino acids, up to 500 peptide sequences and up to 20 MHC alleles
per submission. Rows outside the supported peptide-length range are reported
separately and are not silently discarded or modified.

This script only prepares files. It does not submit jobs or create predictions.
Standard-library only.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import shutil
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import URLError
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
HOLDOUT = ROOT / "data/processed/binding/iedb_2chain_holdout_netmhcpan_disjoint.csv"
REFERENCE_DIR = ROOT / "data/reference/netmhcpan41"
ALLELE_LIST = REFERENCE_DIR / "allele.list"
OUT_DIR = ROOT / "data/interim/netmhcpan41_ba_submissions"
RAW_OUTPUT_DIR = ROOT / "data/raw/reference_predictions/netmhcpan41_ba"
RESULTS_DIR = ROOT / "results/tables"

# This is the exact allele-list URL linked from the current DTU 4.1 service page.
ALLELE_LIST_URL = "https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/allele.list"
SERVER_URL = "https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/"

MIN_PEPTIDE_LENGTH = 8
MAX_PEPTIDE_LENGTH = 20_000
MAX_PEPTIDES_PER_JOB = 500
MAX_ALLELES_PER_JOB = 20
VALID_AA = set("ACDEFGHIKLMNPQRSTVWYX")
ALLELE_TOKEN_RE = re.compile(r"HLA-([A-Z])\*?(\d{2}):(\d{2})")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def normalise_server_allele(value: str) -> str:
    """Normalise HLA-A*02:01 or HLA-A02:01 to DTU's HLA-A02:01."""
    match = ALLELE_TOKEN_RE.fullmatch(value.strip())
    if not match:
        raise ValueError(f"Unrecognised HLA allele name: {value}")
    locus, field1, field2 = match.groups()
    return f"HLA-{locus}{field1}:{field2}"


def download_and_parse_allele_list() -> tuple[set[str], str]:
    if not ALLELE_LIST.exists():
        print("Downloading the official DTU NetMHCpan-4.1 allele list...")
        request = Request(
            ALLELE_LIST_URL,
            headers={"User-Agent": "SparQ-HLA-Prediction/1.0"},
        )
        try:
            with urlopen(request, timeout=60) as response:
                content = response.read()
            REFERENCE_DIR.mkdir(parents=True, exist_ok=True)
            ALLELE_LIST.write_bytes(content)
        except (URLError, TimeoutError, OSError) as exc:
            raise RuntimeError(
                "Could not download DTU's official allele list.\n"
                f"Open {ALLELE_LIST_URL}\n"
                f"Save the downloaded file as:\n{ALLELE_LIST}\n"
                f"Original error: {exc}"
            ) from exc

    text = ALLELE_LIST.read_text(encoding="utf-8-sig", errors="replace")
    allowed: set[str] = set()
    for line in text.splitlines():
        # Extract allele tokens robustly even if the file has extra columns.
        for locus, field1, field2 in ALLELE_TOKEN_RE.findall(line):
            allowed.add(f"HLA-{locus}{field1}:{field2}")

    if not allowed:
        raise RuntimeError(
            f"No HLA allele names could be parsed from {ALLELE_LIST}. "
            "Inspect the downloaded file before proceeding."
        )
    return allowed, sha256_file(ALLELE_LIST)


def read_holdout() -> tuple[list[dict[str, str]], list[dict[str, str]], int]:
    if not HOLDOUT.exists():
        raise FileNotFoundError(f"Required reference-disjoint holdout not found: {HOLDOUT}")

    with HOLDOUT.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required = {"hla_allele", "peptide", "binary_label"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise RuntimeError(f"Holdout is missing columns: {sorted(missing)}")
        raw_rows = list(reader)

    if not raw_rows:
        raise RuntimeError("The reference-disjoint binding holdout is empty.")

    eligible_rows: list[dict[str, str]] = []
    length_ineligible_rows: list[dict[str, str]] = []
    seen_pairs: set[tuple[str, str]] = set()

    for row_number, row in enumerate(raw_rows, start=2):
        allele = row["hla_allele"].strip()
        peptide = row["peptide"].strip().upper()
        label = row["binary_label"].strip()

        if not ALLELE_TOKEN_RE.fullmatch(allele):
            raise RuntimeError(
                f"Unexpected HLA allele format at CSV row {row_number}: {allele}"
            )
        if not peptide or not set(peptide) <= VALID_AA:
            invalid = sorted(set(peptide) - VALID_AA)
            raise RuntimeError(
                f"Invalid amino-acid symbols at CSV row {row_number}: "
                f"{peptide}; invalid symbols={invalid}"
            )
        if label not in {"0", "1"}:
            raise RuntimeError(
                f"binary_label must be 0 or 1 at CSV row {row_number}: {label}"
            )

        pair = (allele, peptide)
        if pair in seen_pairs:
            raise RuntimeError(
                f"Duplicate peptide-allele pair at CSV row {row_number}: {pair}"
            )
        seen_pairs.add(pair)

        row["hla_allele"] = allele
        row["peptide"] = peptide
        row["peptide_length"] = str(len(peptide))
        row["server_allele"] = normalise_server_allele(allele)
        row["binary_label"] = label
        row["source_csv_row"] = str(row_number)

        if not (MIN_PEPTIDE_LENGTH <= len(peptide) <= MAX_PEPTIDE_LENGTH):
            if len(peptide) < MIN_PEPTIDE_LENGTH:
                reason = f"peptide_length_below_minimum_{MIN_PEPTIDE_LENGTH}"
            else:
                reason = f"peptide_length_above_maximum_{MAX_PEPTIDE_LENGTH}"
            row["exclusion_reason"] = reason
            length_ineligible_rows.append(row)
        else:
            eligible_rows.append(row)

    return eligible_rows, length_ineligible_rows, len(raw_rows)


def write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    eligible_rows, length_ineligible_rows, total_holdout_rows = read_holdout()
    allowed_alleles, allele_list_hash = download_and_parse_allele_list()

    all_rows_by_allele: Counter[str] = Counter()
    eligible_rows_by_allele: Counter[str] = Counter()
    ineligible_rows_by_allele: Counter[str] = Counter()

    # Count all alleles in the original holdout by reading both categories.
    for row in eligible_rows:
        all_rows_by_allele[row["hla_allele"]] += 1
        eligible_rows_by_allele[row["hla_allele"]] += 1
    for row in length_ineligible_rows:
        all_rows_by_allele[row["hla_allele"]] += 1
        ineligible_rows_by_allele[row["hla_allele"]] += 1

    allele_mapping: list[dict] = []
    supported_alleles_by_locus: dict[str, list[str]] = defaultdict(list)
    unsupported_alleles: list[dict] = []

    for allele in sorted(all_rows_by_allele):
        mapped = normalise_server_allele(allele)
        supported = mapped in allowed_alleles
        locus_match = re.match(r"HLA-([ABC])\*", allele)
        locus = locus_match.group(1) if locus_match else "OTHER"

        record = {
            "iedb_allele": allele,
            "netmhcpan_allele": mapped,
            "locus": locus,
            "holdout_pair_rows_all_lengths": all_rows_by_allele[allele],
            "length_eligible_pair_rows": eligible_rows_by_allele[allele],
            "length_ineligible_pair_rows": ineligible_rows_by_allele[allele],
            "supported_by_official_allele_list": supported,
        }
        allele_mapping.append(record)

        if supported and eligible_rows_by_allele[allele] > 0:
            supported_alleles_by_locus[locus].append(allele)
        elif not supported:
            unsupported_alleles.append(record)

    supported_allele_set = {
        allele
        for allele_list in supported_alleles_by_locus.values()
        for allele in allele_list
    }

    supported_target_rows = [
        row for row in eligible_rows if row["hla_allele"] in supported_allele_set
    ]
    unsupported_allele_rows = [
        row for row in eligible_rows if row["hla_allele"] not in supported_allele_set
    ]

    if not supported_target_rows:
        raise RuntimeError(
            "No length-eligible holdout rows have alleles supported by the official list."
        )

    # Rebuild only generated job-input folders. Existing raw result files are preserved.
    if OUT_DIR.exists():
        for old_job in OUT_DIR.glob("job_*"):
            if old_job.is_dir():
                shutil.rmtree(old_job)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    RAW_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    rows_by_allele: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in supported_target_rows:
        rows_by_allele[row["hla_allele"]].append(row)

    batch_manifest: list[dict] = []
    job_number = 0
    assigned_target_pairs = 0
    requested_cross_product_pairs = 0

    for locus in ("A", "B", "C"):
        locus_alleles = supported_alleles_by_locus.get(locus, [])
        locus_alleles.sort(
            key=lambda allele: (-eligible_rows_by_allele[allele], allele)
        )

        for group_start in range(0, len(locus_alleles), MAX_ALLELES_PER_JOB):
            allele_group = locus_alleles[
                group_start:group_start + MAX_ALLELES_PER_JOB
            ]
            server_alleles = [normalise_server_allele(a) for a in allele_group]
            group_rows = [
                row for allele in allele_group for row in rows_by_allele[allele]
            ]
            group_peptides = sorted({row["peptide"] for row in group_rows})

            for peptide_start in range(0, len(group_peptides), MAX_PEPTIDES_PER_JOB):
                peptide_chunk = group_peptides[
                    peptide_start:peptide_start + MAX_PEPTIDES_PER_JOB
                ]
                peptide_set = set(peptide_chunk)
                target_rows = [
                    row for row in group_rows if row["peptide"] in peptide_set
                ]

                job_number += 1
                group_number = (group_start // MAX_ALLELES_PER_JOB) + 1
                job_id = f"job_{job_number:03d}_HLA_{locus}_group_{group_number:02d}"
                job_dir = OUT_DIR / job_id
                job_dir.mkdir(parents=True, exist_ok=True)

                peptide_file = job_dir / "peptides.txt"
                peptide_file.write_text(
                    "\n".join(peptide_chunk) + "\n", encoding="ascii"
                )
                alleles_file = job_dir / "alleles.txt"
                alleles_file.write_text(
                    ",".join(server_alleles) + "\n", encoding="ascii"
                )

                target_pairs_file = job_dir / "target_pairs.csv"
                target_pair_records = [
                    {
                        "hla_allele": row["hla_allele"],
                        "netmhcpan_allele": row["server_allele"],
                        "peptide": row["peptide"],
                        "peptide_length": row["peptide_length"],
                        "binary_label": row["binary_label"],
                        "source_csv_row": row["source_csv_row"],
                    }
                    for row in target_rows
                ]
                write_csv(
                    target_pairs_file,
                    target_pair_records,
                    [
                        "hla_allele",
                        "netmhcpan_allele",
                        "peptide",
                        "peptide_length",
                        "binary_label",
                        "source_csv_row",
                    ],
                )

                cross_product_count = len(peptide_chunk) * len(server_alleles)
                raw_output_path = RAW_OUTPUT_DIR / f"{job_id}.txt"

                batch_manifest.append(
                    {
                        "job_id": job_id,
                        "locus": locus,
                        "allele_group_number": group_number,
                        "allele_count": len(server_alleles),
                        "peptide_count": len(peptide_chunk),
                        "target_pair_count": len(target_rows),
                        "server_cross_product_pair_count": cross_product_count,
                        "extra_cross_product_pairs": cross_product_count - len(target_rows),
                        "peptides_file": str(peptide_file.relative_to(ROOT)),
                        "alleles_file": str(alleles_file.relative_to(ROOT)),
                        "target_pairs_file": str(target_pairs_file.relative_to(ROOT)),
                        "save_raw_output_as": str(raw_output_path.relative_to(ROOT)),
                    }
                )

                assigned_target_pairs += len(target_rows)
                requested_cross_product_pairs += cross_product_count

    # Reports: exact split between length-ineligible, allele-unsupported and queued rows.
    write_csv(
        RESULTS_DIR / "netmhcpan41_allele_mapping.csv",
        allele_mapping,
        [
            "iedb_allele",
            "netmhcpan_allele",
            "locus",
            "holdout_pair_rows_all_lengths",
            "length_eligible_pair_rows",
            "length_ineligible_pair_rows",
            "supported_by_official_allele_list",
        ],
    )
    write_csv(
        RESULTS_DIR / "netmhcpan41_unsupported_alleles.csv",
        unsupported_alleles,
        [
            "iedb_allele",
            "netmhcpan_allele",
            "locus",
            "holdout_pair_rows_all_lengths",
            "length_eligible_pair_rows",
            "length_ineligible_pair_rows",
            "supported_by_official_allele_list",
        ],
    )
    write_csv(
        RESULTS_DIR / "netmhcpan41_unsupported_allele_target_pairs.csv",
        [
            {
                "hla_allele": row["hla_allele"],
                "netmhcpan_allele": row["server_allele"],
                "peptide": row["peptide"],
                "peptide_length": row["peptide_length"],
                "binary_label": row["binary_label"],
                "source_csv_row": row["source_csv_row"],
                "exclusion_reason": "allele_not_in_official_netmhcpan41_allele_list",
            }
            for row in unsupported_allele_rows
        ],
        [
            "hla_allele",
            "netmhcpan_allele",
            "peptide",
            "peptide_length",
            "binary_label",
            "source_csv_row",
            "exclusion_reason",
        ],
    )
    write_csv(
        RESULTS_DIR / "netmhcpan41_length_ineligible_target_pairs.csv",
        [
            {
                "hla_allele": row["hla_allele"],
                "netmhcpan_allele": row["server_allele"],
                "peptide": row["peptide"],
                "peptide_length": row["peptide_length"],
                "binary_label": row["binary_label"],
                "source_csv_row": row["source_csv_row"],
                "exclusion_reason": row["exclusion_reason"],
            }
            for row in length_ineligible_rows
        ],
        [
            "hla_allele",
            "netmhcpan_allele",
            "peptide",
            "peptide_length",
            "binary_label",
            "source_csv_row",
            "exclusion_reason",
        ],
    )
    write_csv(
        RESULTS_DIR / "netmhcpan41_submission_batch_manifest.csv",
        batch_manifest,
        [
            "job_id",
            "locus",
            "allele_group_number",
            "allele_count",
            "peptide_count",
            "target_pair_count",
            "server_cross_product_pair_count",
            "extra_cross_product_pairs",
            "peptides_file",
            "alleles_file",
            "target_pairs_file",
            "save_raw_output_as",
        ],
    )

    def locus_counts(locus: str) -> dict:
        all_locus_rows = [
            row for row in eligible_rows + length_ineligible_rows
            if row["hla_allele"].startswith(f"HLA-{locus}*")
        ]
        eligible_locus_rows = [
            row for row in eligible_rows if row["hla_allele"].startswith(f"HLA-{locus}*")
        ]
        supported_locus_rows = [
            row for row in supported_target_rows
            if row["hla_allele"].startswith(f"HLA-{locus}*")
        ]
        unsupported_locus_rows = [
            row for row in unsupported_allele_rows
            if row["hla_allele"].startswith(f"HLA-{locus}*")
        ]
        length_excluded_locus_rows = [
            row for row in length_ineligible_rows
            if row["hla_allele"].startswith(f"HLA-{locus}*")
        ]
        return {
            "holdout_pair_rows_all_lengths": len(all_locus_rows),
            "length_eligible_pair_rows": len(eligible_locus_rows),
            "length_ineligible_pair_rows": len(length_excluded_locus_rows),
            "supported_target_pair_rows": len(supported_locus_rows),
            "unsupported_allele_pair_rows": len(unsupported_locus_rows),
            "alleles_in_holdout": len({
                row["hla_allele"] for row in all_locus_rows
            }),
            "unique_length_eligible_peptides": len({
                row["peptide"] for row in eligible_locus_rows
            }),
        }

    total_unique_peptides = len({
        row["peptide"] for row in eligible_rows + length_ineligible_rows
    })
    eligible_unique_peptides = len({row["peptide"] for row in eligible_rows})

    setup_manifest = {
        "project": "SparQ-HLA-Prediction",
        "predictor": "NetMHCpan 4.1",
        "execution_route": "DTU hosted NetMHCpan-4.1 web server; no local WSL executable detected",
        "server_url": SERVER_URL,
        "version_note": (
            "Current DTU NetMHCpan-4.1 service, updated 2020-07-28 according to "
            "the DTU service page. Do not confuse this with the earlier 4.1a service."
        ),
        "local_prediction_parameter_files": (
            "Not present in this project. NetMHCpan_train contains reference training "
            "datasets and the allele mapping file, not the predictor executable and "
            "its installed prediction parameter files. The hosted server model files "
            "are not directly inspectable."
        ),
        "mode": "Binding Affinity (BA) predictions enabled",
        "input_format": "PEPTIDE, one peptide sequence per line",
        "min_peptide_length": MIN_PEPTIDE_LENGTH,
        "max_peptide_length": MAX_PEPTIDE_LENGTH,
        "max_peptide_sequences_per_submission": MAX_PEPTIDES_PER_JOB,
        "max_alleles_per_submission": MAX_ALLELES_PER_JOB,
        "strong_binder_rank_threshold_percent": 0.5,
        "weak_binder_rank_threshold_percent": 2.0,
        "rank_filter_threshold": -99,
        "primary_output_to_use": "BA-specific percentile rank (%Rank_BA)",
        "additional_outputs_to_retain": ["BA prediction score", "predicted affinity (nM)"],
        "official_allele_list_url": ALLELE_LIST_URL,
        "official_allele_list_file": str(ALLELE_LIST.relative_to(ROOT)),
        "official_allele_list_sha256": allele_list_hash,
        "source_holdout_file": str(HOLDOUT.relative_to(ROOT)),
        "source_holdout_sha256": sha256_file(HOLDOUT),
        "source_holdout_pair_rows": total_holdout_rows,
        "source_holdout_unique_peptides": total_unique_peptides,
        "length_eligible_pair_rows": len(eligible_rows),
        "length_ineligible_pair_rows": len(length_ineligible_rows),
        "length_eligible_unique_peptides": eligible_unique_peptides,
        "holdout_alleles": len(all_rows_by_allele),
        "supported_alleles_with_eligible_rows": len(supported_allele_set),
        "unsupported_alleles": len(unsupported_alleles),
        "unsupported_allele_target_pair_rows": len(unsupported_allele_rows),
        "supported_target_pair_rows": len(supported_target_rows),
        "submission_jobs": len(batch_manifest),
        "target_pairs_assigned_to_jobs": assigned_target_pairs,
        "cross_product_pairs_requested_by_server": requested_cross_product_pairs,
        "locus_summary": {
            f"HLA-{locus}": locus_counts(locus) for locus in ("A", "B", "C")
        },
        "interpretation_note": (
            "Rows below 8 aa or above 20,000 aa are reported as length-ineligible, "
            "not as unsupported alleles or failed predictions. They remain in the "
            "original evaluation holdout and are excluded only from this server run."
        ),
        "batch_note": (
            "Each server submission predicts the cross-product of its peptide list "
            "and allele list. During consolidation, retain only pairs listed in that "
            "job's target_pairs.csv; ignore non-target cross-product pairs."
        ),
        "prepared_at_utc": datetime.now(timezone.utc).isoformat(),
    }

    manifest_path = RESULTS_DIR / "netmhcpan41_setup_manifest.json"
    manifest_path.write_text(json.dumps(setup_manifest, indent=2), encoding="utf-8")

    instructions = f"""# NetMHCpan-4.1 BA submission instructions

Server: {SERVER_URL}

Only rows with peptide lengths from {MIN_PEPTIDE_LENGTH} to
{MAX_PEPTIDE_LENGTH} residues are included in the submission batches.
Shorter/longer rows are preserved in
`results/tables/netmhcpan41_length_ineligible_target_pairs.csv`.

For each job directory under `data/interim/netmhcpan41_ba_submissions/`:
1. Open the DTU NetMHCpan-4.1 server.
2. Select input type **PEPTIDE**.
3. Upload that job's `peptides.txt` (one peptide per line).
4. Copy the comma-separated allele names from `alleles.txt` into the allele-name field.
5. Enable **Include BA predictions**.
6. Set the %Rank filtering threshold to **-99** to print all predictions.
7. Keep strong/weak annotation thresholds at **0.5** and **2.0** percent.
8. Submit the job and save the complete raw result to the `save_raw_output_as`
   path recorded in `results/tables/netmhcpan41_submission_batch_manifest.csv`.
9. Retain the raw header because it records the predictor version and selected mode.

The web service allows at most {MAX_PEPTIDES_PER_JOB} peptide sequences and
{MAX_ALLELES_PER_JOB} MHC alleles per submission. It requires peptides to be
{MIN_PEPTIDE_LENGTH}–{MAX_PEPTIDE_LENGTH} residues long.

The server predicts all peptide-by-allele combinations within a job. Each job's
`target_pairs.csv` is the authoritative list of benchmark pairs. During result
consolidation, retain only these exact target pairs.

For binding evaluation use the BA-specific percentile rank output (`%Rank_BA`)
as the primary score. Retain BA score and predicted affinity as secondary outputs.
Do not substitute EL score or EL rank for BA output.
"""
    (OUT_DIR / "SUBMISSION_INSTRUCTIONS.md").write_text(instructions, encoding="utf-8")

    print("\n========== NETMHCpan-4.1 BA BATCH PREPARATION ==========")
    print(f"Original holdout peptide-allele rows: {total_holdout_rows:,}")
    print(f"Length-eligible target rows:           {len(eligible_rows):,}")
    print(f"Length-ineligible target rows:         {len(length_ineligible_rows):,}")
    print(f"Unique peptides in original holdout:   {total_unique_peptides:,}")
    print(f"Unique length-eligible peptides:       {eligible_unique_peptides:,}")
    print(f"Alleles represented:                   {len(all_rows_by_allele)}")
    print(f"Supported alleles with eligible rows:  {len(supported_allele_set)}")
    print(f"Unsupported alleles:                   {len(unsupported_alleles)}")
    print(f"Supported target pairs:                {len(supported_target_rows):,}")
    print(f"Unsupported-allele target pairs:       {len(unsupported_allele_rows):,}")
    print(f"Submission jobs prepared:              {len(batch_manifest)}")
    print(f"Target pairs assigned to jobs:         {assigned_target_pairs:,}")
    print(f"Cross-product pairs requested:         {requested_cross_product_pairs:,}")

    print("\nLocus summary:")
    for locus in ("A", "B", "C"):
        stats = setup_manifest["locus_summary"][f"HLA-{locus}"]
        print(
            f"  HLA-{locus}: total={stats['holdout_pair_rows_all_lengths']:,}; "
            f"eligible={stats['length_eligible_pair_rows']:,}; "
            f"length-ineligible={stats['length_ineligible_pair_rows']:,}; "
            f"supported={stats['supported_target_pair_rows']:,}; "
            f"alleles={stats['alleles_in_holdout']}"
        )

    print("\nKey outputs:")
    print(f"  Batch folders: {OUT_DIR}")
    print(f"  Length-ineligible pairs: {RESULTS_DIR / 'netmhcpan41_length_ineligible_target_pairs.csv'}")
    print(f"  Unsupported alleles: {RESULTS_DIR / 'netmhcpan41_unsupported_alleles.csv'}")
    print(f"  Allele mapping: {RESULTS_DIR / 'netmhcpan41_allele_mapping.csv'}")
    print(f"  Batch manifest: {RESULTS_DIR / 'netmhcpan41_submission_batch_manifest.csv'}")
    print(f"  Setup manifest: {manifest_path}")
    print(f"  Instructions: {OUT_DIR / 'SUBMISSION_INSTRUCTIONS.md'}")

    if assigned_target_pairs != len(supported_target_rows):
        raise RuntimeError(
            f"Batch assignment mismatch: {assigned_target_pairs} != "
            f"{len(supported_target_rows)}"
        )

    print("\nPASS: All eligible, server-supported target pairs have been assigned.")
    print("No predictions have been submitted or generated by this script.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        sys.exit(1)
