#!/usr/bin/env python3
"""Fetch lightweight ENA run metadata and NCBI GEO SOFT sample characteristics.

Produces standardized sample and cohort summary tables (`config/samples.tsv` and
`config/cohort_summary.tsv`) containing strictly healthy/non-diseased human bulk
RNA-seq samples with valid numeric donor ages. Never downloads FASTQ files.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import statistics
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import requests

try:
    import yaml
except ImportError:  # pragma: no cover - fallback when PyYAML is absent in base Python
    yaml = None

ENA_FILEREPORT_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
GEO_SOFT_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"

ENA_FIELDS = [
    "run_accession",
    "study_accession",
    "secondary_study_accession",
    "sample_accession",
    "sample_alias",
    "experiment_accession",
    "fastq_ftp",
    "fastq_md5",
    "fastq_bytes",
    "library_layout",
    "library_strategy",
    "instrument_model",
    "scientific_name",
]

SAMPLE_OUTPUT_COLUMNS = [
    "run_accession",
    "study_accession",
    "geo_accession",
    "gsm_accession",
    "sample_accession",
    "fastq_ftp",
    "library_layout",
    "tissue",
    "age_years",
    "sex",
    "condition",
    "instrument_model",
    "fastq_bytes",
]

SUMMARY_OUTPUT_COLUMNS = [
    "cohort_id",
    "study_accession",
    "geo_accession",
    "tissue",
    "library_layout",
    "ena_runs",
    "retained_samples",
    "excluded_non_healthy",
    "excluded_missing_age",
    "excluded_other",
    "age_min",
    "age_median",
    "age_max",
    "sex_female",
    "sex_male",
    "sex_unknown",
]

DISEASE_TERMS_RE = re.compile(
    r"\b(sarcopenia|hgps|progeria|diabetes|diabetic|obese|obesity|cancer|tumor|carcinoma|"
    r"leukemia|lymphoma|alzheimer|lupus|sepsis|covid|hiv|arthritis|cirrhosis|fibrosis)\b",
    re.IGNORECASE,
)


def request_with_retries(
    url: str,
    params: dict[str, str],
    timeout: int = 45,
    retries: int = 3,
    backoff: float = 2.0,
) -> requests.Response:
    """Issue a GET request with exponential backoff on transient failures."""
    last_exc: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            resp = requests.get(url, params=params, timeout=timeout)
            resp.raise_for_status()
            return resp
        except requests.RequestException as exc:
            last_exc = exc
            if attempt < retries:
                time.sleep(backoff ** (attempt - 1))
    raise RuntimeError(f"Failed GET {url} with params {params}: {last_exc}")


def fetch_ena_runs(study_accession: str) -> list[dict[str, str]]:
    """Fetch read_run metadata TSV rows for a BioProject from the ENA Portal API."""
    resp = request_with_retries(
        ENA_FILEREPORT_URL,
        params={
            "accession": study_accession,
            "result": "read_run",
            "fields": ",".join(ENA_FIELDS),
            "format": "tsv",
        },
        timeout=45,
    )
    lines = [line for line in resp.text.splitlines() if line.strip()]
    if len(lines) <= 1:
        return []
    reader = csv.DictReader(lines, delimiter="\t")
    return [dict(row) for row in reader]


def fetch_geo_samples(geo_accession: str) -> dict[str, dict[str, Any]]:
    """Fetch and parse GSM sample records from NCBI GEO SOFT quick text output."""
    resp = request_with_retries(
        GEO_SOFT_URL,
        params={
            "acc": geo_accession,
            "targ": "gsm",
            "form": "text",
            "view": "quick",
        },
        timeout=60,
    )
    blocks = resp.text.split("^SAMPLE = ")
    if len(blocks) <= 1:
        # Fallback to beautifulsoup4 if GEO returns an HTML wrapper unexpectedly
        try:
            from bs4 import BeautifulSoup  # noqa: PLC0415

            soup = BeautifulSoup(resp.text, "lxml")
            blocks = soup.get_text("\n").split("^SAMPLE = ")
        except ImportError:
            pass

    samples: dict[str, dict[str, Any]] = {}
    for block in blocks[1:]:
        lines = block.splitlines()
        if not lines:
            continue
        gsm = lines[0].strip()
        record: dict[str, Any] = {
            "gsm_accession": gsm,
            "title": "",
            "source_name": "",
            "organism": "",
            "library_strategy": "",
            "biosample": "",
            "characteristics": defaultdict(list),
        }
        for line in lines[1:]:
            if line.startswith("!Sample_title = "):
                record["title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_description = "):
                desc = line.split("=", 1)[1].strip()
                record["description"] = (record.get("description", "") + " " + desc).strip()
            elif line.startswith("!Sample_source_name_ch1 = "):
                record["source_name"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_organism_ch1 = "):
                record["organism"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_library_strategy = "):
                record["library_strategy"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_relation = ") and "biosample/" in line.lower():
                record["biosample"] = line.rstrip("/").split("/")[-1].strip()
            elif line.startswith("!Sample_characteristics_ch1 = "):
                kv = line.split("=", 1)[1].strip()
                if ":" in kv:
                    key, val = kv.split(":", 1)
                    record["characteristics"][key.strip().lower()].append(val.strip())
        samples[gsm] = record
    return samples


def parse_age_years(characteristics: dict[str, list[str]]) -> float | None:
    """Extract a single valid numeric donor age in years from sample characteristics."""
    candidate_keys = [
        k
        for k in characteristics
        if "age" in k and "group" not in k and "cohort" not in k and "stage" not in k
    ]
    # Prefer exact 'age' or 'age (years)' keys first
    candidate_keys.sort(key=lambda k: (0 if k in {"age", "age (years)", "person age"} else 1, len(k)))

    for key in candidate_keys:
        for raw_val in characteristics[key]:
            val = raw_val.strip()
            if not val or any(tok in val for tok in ("±", "+/-", " to ", "-")):
                # Reject summary statistics like "37 ± 6.7 years" or age ranges like "20-30"
                # unless it is simply negative check handled below.
                if not re.fullmatch(r"\d+(?:\.\d+)?(?:\s*(?:yrs?|years?)(?:\s+old)?)?", val, re.I):
                    continue
            match = re.match(
                r"^(\d+(?:\.\d+)?)\s*(?:yrs?|years?)?(?:\s+old)?$",
                val,
                re.IGNORECASE,
            )
            if not match:
                continue
            age = float(match.group(1))
            if math.isfinite(age) and 0.0 <= age <= 120.0:
                return round(age, 2)
    return None


TISSUE_ALIASES = {
    "skeletal muscle": "skeletal_muscle",
    "skeletal_muscle": "skeletal_muscle",
    "vastus lateralis": "skeletal_muscle",
    "vastus lateralis muscle": "skeletal_muscle",
    "skin fibroblasts": "dermal_fibroblast",
    "skin fibroblast": "dermal_fibroblast",
    "primary skin fibroblasts": "dermal_fibroblast",
    "dermal fibroblasts": "dermal_fibroblast",
    "dermal fibroblast": "dermal_fibroblast",
    "dermal_fibroblast": "dermal_fibroblast",
    "whole blood": "whole_blood",
    "whole_blood": "whole_blood",
    "subcutaneous adipose": "subcutaneous_adipose",
    "subcutaneous adipose tissue": "subcutaneous_adipose",
    "subcutaneous_adipose": "subcutaneous_adipose",
}


def canonicalize_tissue(raw_tissue: str) -> str:
    """Standardize tissue labels to canonical snake_case atlas identifiers."""
    cleaned = re.sub(r"\s+", " ", raw_tissue.strip().lower())
    if cleaned in TISSUE_ALIASES:
        return TISSUE_ALIASES[cleaned]
    return re.sub(r"[^a-z0-9]+", "_", cleaned).strip("_")


def parse_sex(
    characteristics: dict[str, list[str]],
    title: str = "",
    description: str = "",
) -> str:
    """Standardize sex to 'female', 'male', or 'unknown' from GEO metadata."""
    for key in ("sex", "gender", "biological sex"):
        for raw_val in characteristics.get(key, []):
            val = raw_val.strip().lower()
            if val in {"f", "female", "woman"}:
                return "female"
            if val in {"m", "male", "man"}:
                return "male"

    for text in (title, description):
        if re.search(r"\bfemale\b", text, re.IGNORECASE):
            return "female"
        if re.search(r"\bmale\b", text, re.IGNORECASE):
            return "male"
    return "unknown"


def evaluate_health_status(
    cohort_cfg: dict[str, Any],
    characteristics: dict[str, list[str]],
) -> tuple[bool, str]:
    """Check whether a sample meets strict healthy/non-diseased inclusion criteria."""
    rules = cohort_cfg.get("healthy_rules", {}) or {}
    include_map: dict[str, list[str]] = rules.get("include_characteristics", {}) or {}
    exclude_map: dict[str, list[str]] = rules.get("exclude_characteristics", {}) or {}

    for key, disallowed in exclude_map.items():
        vals = [v.strip().lower() for v in characteristics.get(key.lower(), [])]
        disallowed_lower = {str(d).strip().lower() for d in disallowed}
        if any(v in disallowed_lower for v in vals):
            return False, "excluded_characteristic"

    matched_labels: list[str] = []
    for key, allowed in include_map.items():
        vals = [v.strip() for v in characteristics.get(key.lower(), [])]
        allowed_lower = {str(a).strip().lower() for a in allowed}
        hits = [v for v in vals if v.lower() in allowed_lower]
        if not hits:
            return False, "missing_required_healthy_characteristic"
        matched_labels.extend(hits)

    # Generic safety check across disease/diagnosis/group fields
    for key in ("disease", "disease state", "patient diagnosis", "diagnosis", "group", "condition"):
        for val in characteristics.get(key, []):
            if DISEASE_TERMS_RE.search(val):
                return False, "disease_term_detected"

    if matched_labels:
        return True, "; ".join(dict.fromkeys(matched_labels))
    if rules.get("require_all_healthy"):
        return True, "healthy"
    return True, "healthy"


def match_geo_record(
    ena_row: dict[str, str],
    gsm_map: dict[str, dict[str, Any]],
    biosample_map: dict[str, dict[str, Any]],
) -> dict[str, Any] | None:
    """Link an ENA run row to its GEO GSM sample record."""
    alias = (ena_row.get("sample_alias") or "").strip()
    if alias in gsm_map:
        return gsm_map[alias]
    biosample = (ena_row.get("sample_accession") or "").strip()
    if biosample in biosample_map:
        return biosample_map[biosample]
    return None


def process_cohort(cohort_cfg: dict[str, Any]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Fetch, join, and filter metadata for a single cohort."""
    study_acc = cohort_cfg["study_accession"]
    geo_acc = cohort_cfg["geo_accession"]
    tissue = canonicalize_tissue(cohort_cfg["tissue"])
    cohort_id = cohort_cfg.get("cohort_id", f"{geo_acc}_{study_acc}")
    allowed_layouts = {
        x.strip().upper() for x in (cohort_cfg.get("allowed_library_layouts") or [])
    }

    ena_runs = fetch_ena_runs(study_acc)
    gsm_map = fetch_geo_samples(geo_acc)
    biosample_map = {
        rec["biosample"]: rec for rec in gsm_map.values() if rec.get("biosample")
    }

    retained: list[dict[str, Any]] = []
    excluded_non_healthy = 0
    excluded_missing_age = 0
    excluded_other = 0

    for row in ena_runs:
        sci_name = (row.get("scientific_name") or "").strip()
        strategy = (row.get("library_strategy") or "").strip()
        fastq_ftp = (row.get("fastq_ftp") or "").strip()
        layout = (row.get("library_layout") or "").strip().upper()

        if sci_name != "Homo sapiens" or strategy.upper() != "RNA-SEQ" or not fastq_ftp:
            excluded_other += 1
            continue
        if allowed_layouts and layout not in allowed_layouts:
            excluded_other += 1
            continue

        geo_rec = match_geo_record(row, gsm_map, biosample_map)
        if geo_rec is None:
            excluded_other += 1
            continue
        if geo_rec.get("organism") and geo_rec["organism"] != "Homo sapiens":
            excluded_other += 1
            continue

        is_healthy, condition_label = evaluate_health_status(
            cohort_cfg, geo_rec["characteristics"]
        )
        if not is_healthy:
            excluded_non_healthy += 1
            continue

        age_years = parse_age_years(geo_rec["characteristics"])
        if age_years is None:
            excluded_missing_age += 1
            continue

        sex = parse_sex(
            geo_rec["characteristics"],
            title=geo_rec.get("title", ""),
            description=geo_rec.get("description", ""),
        )
        retained.append(
            {
                "run_accession": row["run_accession"].strip(),
                "study_accession": study_acc,
                "geo_accession": geo_acc,
                "gsm_accession": geo_rec["gsm_accession"],
                "sample_accession": (row.get("sample_accession") or "").strip(),
                "fastq_ftp": fastq_ftp,
                "library_layout": layout,
                "tissue": tissue,
                "age_years": f"{age_years:g}",
                "sex": sex,
                "condition": condition_label,
                "instrument_model": (row.get("instrument_model") or "").strip(),
                "fastq_bytes": (row.get("fastq_bytes") or "").strip(),
            }
        )

    ages = [float(r["age_years"]) for r in retained]
    sex_counts = Counter(r["sex"] for r in retained)
    layouts = sorted({r["library_layout"] for r in retained})

    summary = {
        "cohort_id": cohort_id,
        "study_accession": study_acc,
        "geo_accession": geo_acc,
        "tissue": tissue,
        "library_layout": ",".join(layouts) if layouts else "-",
        "ena_runs": len(ena_runs),
        "retained_samples": len(retained),
        "excluded_non_healthy": excluded_non_healthy,
        "excluded_missing_age": excluded_missing_age,
        "excluded_other": excluded_other,
        "age_min": f"{min(ages):.1f}" if ages else "NA",
        "age_median": f"{statistics.median(ages):.1f}" if ages else "NA",
        "age_max": f"{max(ages):.1f}" if ages else "NA",
        "sex_female": sex_counts.get("female", 0),
        "sex_male": sex_counts.get("male", 0),
        "sex_unknown": sex_counts.get("unknown", 0),
    }
    return retained, summary


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    """Write rows to a TSV file, creating parent directories if needed."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def print_summary(samples: list[dict[str, Any]], summaries: list[dict[str, Any]]) -> None:
    """Print human-readable cohort, tissue, and age-range summaries."""
    print("\n=== Cohort Summary ===")
    header = (
        f"{'Cohort':<34} {'BioProject':<13} {'GEO':<10} {'Tissue':<22} "
        f"{'Retained/ENA':<13} {'Age Range':<13} {'F/M/Unk'}"
    )
    print(header)
    print("-" * len(header))
    for s in summaries:
        age_rng = f"{s['age_min']}-{s['age_max']}" if s["age_min"] != "NA" else "NA"
        ret_str = f"{s['retained_samples']}/{s['ena_runs']}"
        sex_str = f"{s['sex_female']}/{s['sex_male']}/{s['sex_unknown']}"
        print(
            f"{s['cohort_id']:<34} {s['study_accession']:<13} {s['geo_accession']:<10} "
            f"{s['tissue']:<22} {ret_str:<13} {age_rng:<13} {sex_str}"
        )

    print("\n=== Tissue Summary ===")
    by_tissue: dict[str, list[float]] = defaultdict(list)
    for row in samples:
        by_tissue[row["tissue"]].append(float(row["age_years"]))
    for tissue, ages in sorted(by_tissue.items()):
        print(
            f"  {tissue:<24} n={len(ages):<4} "
            f"age={min(ages):.1f}-{max(ages):.1f} (median {statistics.median(ages):.1f})"
        )
    all_ages = [float(r["age_years"]) for r in samples]
    if all_ages:
        print(
            f"\nTotal retained healthy samples: {len(samples)} "
            f"(overall age {min(all_ages):.1f}-{max(all_ages):.1f} yrs, "
            f"median {statistics.median(all_ages):.1f} yrs)"
        )


def _parse_scalar(val: str) -> Any:
    val = val.strip()
    if (val.startswith('"') and val.endswith('"')) or (val.startswith("'") and val.endswith("'")):
        return val[1:-1]
    if val.lower() == "true":
        return True
    if val.lower() == "false":
        return False
    return val


def _fallback_parse_cohorts_yaml(text: str) -> dict[str, Any]:
    """Minimal fallback parser for config/cohorts.yaml if PyYAML is not installed."""
    cohorts: list[dict[str, Any]] = []
    cur: dict[str, Any] | None = None
    in_notes = False
    list_target: list[Any] | None = None
    dict_target: dict[str, Any] | None = None
    sublist_target: list[Any] | None = None

    for raw in text.splitlines():
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        indent = len(raw) - len(raw.lstrip(" "))
        line = raw.strip()
        if indent == 0 and line == "cohorts:":
            continue
        if indent == 2 and line.startswith("- "):
            in_notes = False
            list_target = None
            dict_target = None
            sublist_target = None
            cur = {}
            cohorts.append(cur)
            k, _, v = line[2:].partition(":")
            cur[k.strip()] = _parse_scalar(v)
            continue
        if cur is None:
            continue
        if in_notes and indent >= 6:
            cur["notes"] = (cur.get("notes", "") + " " + line).strip()
            continue
        in_notes = False
        if indent == 4 and ":" in line:
            list_target = None
            dict_target = None
            sublist_target = None
            k, _, v = line.partition(":")
            key, val = k.strip(), v.strip()
            if val == ">":
                cur[key] = ""
                in_notes = True
            elif val == "":
                cur[key] = [] if key == "allowed_library_layouts" else {}
                if isinstance(cur[key], list):
                    list_target = cur[key]
                else:
                    dict_target = cur[key]
            else:
                cur[key] = _parse_scalar(val)
        elif indent == 6 and line.startswith("- ") and list_target is not None:
            list_target.append(_parse_scalar(line[2:]))
        elif indent == 6 and ":" in line and dict_target is not None:
            sublist_target = None
            k, _, v = line.partition(":")
            key, val = k.strip(), v.strip()
            if val == "":
                dict_target[key] = {}
            else:
                dict_target[key] = _parse_scalar(val)
        elif indent == 8 and ":" in line and dict_target is not None:
            parent_key = list(dict_target.keys())[-1]
            parent_dict = dict_target[parent_key]
            k, _, v = line.partition(":")
            parent_dict[k.strip()] = []
            sublist_target = parent_dict[k.strip()]
        elif indent == 10 and line.startswith("- ") and sublist_target is not None:
            sublist_target.append(_parse_scalar(line[2:]))
    return {"cohorts": cohorts}


def load_cohorts_config(config_path: Path) -> list[dict[str, Any]]:
    """Load cohorts list from YAML, using PyYAML when available."""
    text = config_path.read_text(encoding="utf-8")
    if yaml is not None:
        cfg = yaml.safe_load(text)
    else:
        cfg = _fallback_parse_cohorts_yaml(text)
    return cfg.get("cohorts", [])


def main(argv: list[str] | None = None) -> int:
    repo_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        type=Path,
        default=repo_root / "config" / "cohorts.yaml",
        help="Path to cohorts YAML config.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=repo_root / "config" / "samples.tsv",
        help="Output path for standardized sample sheet.",
    )
    parser.add_argument(
        "--summary-output",
        type=Path,
        default=repo_root / "config" / "cohort_summary.tsv",
        help="Output path for cohort summary table.",
    )
    args = parser.parse_args(argv)

    cohorts = load_cohorts_config(args.config)
    if not cohorts:
        print(f"No cohorts found in {args.config}", file=sys.stderr)
        return 1

    all_samples: list[dict[str, Any]] = []
    all_summaries: list[dict[str, Any]] = []
    for cohort_cfg in cohorts:
        print(
            f"Fetching metadata for {cohort_cfg['geo_accession']} "
            f"({cohort_cfg['study_accession']})...",
            flush=True,
        )
        retained, summary = process_cohort(cohort_cfg)
        all_samples.extend(retained)
        all_summaries.append(summary)
        time.sleep(0.35)

    # Deduplicate by run_accession while preserving cohort order
    seen_runs: set[str] = set()
    dedup_samples: list[dict[str, Any]] = []
    for sample in all_samples:
        run_id = sample["run_accession"]
        if run_id not in seen_runs:
            seen_runs.add(run_id)
            dedup_samples.append(sample)

    write_tsv(args.output, SAMPLE_OUTPUT_COLUMNS, dedup_samples)
    write_tsv(args.summary_output, SUMMARY_OUTPUT_COLUMNS, all_summaries)
    print_summary(dedup_samples, all_summaries)
    print(f"\nSaved sample sheet: {args.output}")
    print(f"Saved cohort summary: {args.summary_output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
