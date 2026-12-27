#!/usr/bin/env python3
"""Download official NCBI RefSeq Fungi (taxon 4751) gene, transcript, CDS, and
protein files from NCBI RefSeq FTP with MD5 verification and resumability.

By default downloads the 22 curated phylum-balanced RefSeq assemblies covering:
  - All 19 RefFungiGenomes with official NCBI RefSeq GCF_ releases
  - 1 representative each for the 3 remaining RefSeq fungal phyla
    (Kickxellomycota, Mortierellomycota, Calcarisporiellomycota) -> 9/9 RefSeq phyla!

(All 727 current fungal RefSeq assemblies would exceed GitHub Pages' 1 GB hard limit;
pass --accessions GCF_... to fetch additional assemblies locally into data/refseq_raw/.)

Saves raw downloads under data/refseq_raw/ (gitignored) and writes data/refseq_raw/metadata.json.
Standard-library only (Python 3.10+).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
import threading
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
GENOMES_GZ = DATA_DIR / "genomes_all.tsv.gz"
REF_JSON = DATA_DIR / "ref_genomes.json"
RAW_DIR = DATA_DIR / "refseq_raw"
USER_AGENT = "OpenFungi/0.2 (https://github.com/OpenLifeAtlas/openfungi)"

FTP_BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
DATASETS_V2_ACC_URL = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession"

# 1 representative each for the 3 RefSeq fungal phyla not covered by the 19 RefFungiGenomes GCF_ entries
BONUS_PHYLUM_REFSEQS = [
    "GCF_002104995.1",  # Kickxellomycota: Linderina pennispora
    "GCF_025024155.1",  # Mortierellomycota: Gamsiella multidivaricata
    "GCF_041956535.1",  # Calcarisporiellomycota: Calcarisporiella thermophila
]

REQUIRED_SUFFIXES = (
    "_assembly_report.txt",
    "_feature_count.txt",
    "_feature_table.txt.gz",
    "_genomic.gff.gz",
    "_protein.faa.gz",
    "_cds_from_genomic.fna.gz",
    "_rna.fna.gz",
)
OPTIONAL_SUFFIXES = (
    "_gene_ontology.gaf.gz",
)

print_lock = threading.Lock()


def log(msg: str) -> None:
    with print_lock:
        print(msg, flush=True)


def http_get_text(url: str, timeout: int = 45) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download_with_md5(url: str, dest: Path, expected_md5: str | None, retries: int = 3) -> int:
    if dest.exists() and dest.stat().st_size > 0:
        if expected_md5 is None or md5_file(dest) == expected_md5:
            return dest.stat().st_size

    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=300) as resp, tmp.open("wb") as out:
                while True:
                    chunk = resp.read(1024 * 1024)
                    if not chunk:
                        break
                    out.write(chunk)
            if expected_md5 is not None:
                actual = md5_file(tmp)
                if actual != expected_md5:
                    raise ValueError(f"MD5 mismatch for {dest.name}: expected {expected_md5}, got {actual}")
            tmp.replace(dest)
            return dest.stat().st_size
        except Exception as exc:
            last_err = exc
            tmp.unlink(missing_ok=True)
            if attempt < retries:
                time.sleep(2.0 * attempt)
    raise RuntimeError(f"Failed downloading {url}: {last_err}")


def ftp_parent_url(acc: str) -> str:
    m = re.match(r"^(GCF)_(\d{3})(\d{3})(\d{3})\.\d+$", acc)
    if not m:
        raise ValueError(f"Unexpected RefSeq accession format: {acc}")
    return f"{FTP_BASE}/{m.group(1)}/{m.group(2)}/{m.group(3)}/{m.group(4)}"


def resolve_ftp_folder(acc: str, asm_name: str | None) -> tuple[str, str]:
    parent = ftp_parent_url(acc)
    html = http_get_text(parent + "/", timeout=30)
    dirs = sorted(set(re.findall(rf"({re.escape(acc)}_[^\"/<>]+)", html)))
    if not dirs:
        raise RuntimeError(f"No FTP directory found for {acc} under {parent}/")
    folder = dirs[0]
    if asm_name:
        expected = f"{acc}_{asm_name}".replace(" ", "_")
        for d in dirs:
            if d == expected:
                folder = d
                break
    return f"{parent}/{folder}", folder


def parse_md5checksums(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split(None, 1)
        if len(parts) == 2:
            out[parts[1].lstrip("./")] = parts[0]
    return out


def load_genomes_by_gcf() -> tuple[dict[str, dict[str, str]], int]:
    by_gcf: dict[str, dict[str, str]] = {}
    with gzip.open(GENOMES_GZ, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            paired = (row.get("paired_accession") or "").strip()
            if paired.startswith("GCF_"):
                by_gcf[paired] = row
            elif row["assembly_accession"].startswith("GCF_"):
                by_gcf[row["assembly_accession"]] = row
    return by_gcf, len(by_gcf)


def default_target_accessions(by_gcf: dict[str, dict[str, str]]) -> list[str]:
    refs = json.loads(REF_JSON.read_text(encoding="utf-8"))
    ref_gcas = {r["insdc_accession"] for r in refs}
    targets = []
    for gcf, row in sorted(by_gcf.items(), key=lambda kv: (kv[1]["phylum"], kv[1]["species"])):
        if row["assembly_accession"] in ref_gcas:
            targets.append(gcf)
    for extra in BONUS_PHYLUM_REFSEQS:
        if extra in by_gcf and extra not in targets:
            targets.append(extra)
    return targets


def fetch_reports_for_accessions(accessions: list[str]) -> list[dict[str, Any]]:
    # Query Datasets v2 API in batches of 50 accessions
    reports: list[dict[str, Any]] = []
    for i in range(0, len(accessions), 50):
        batch = ",".join(accessions[i : i + 50])
        url = f"{DATASETS_V2_ACC_URL}/{batch}/dataset_report?page_size=100"
        data = json.loads(http_get_text(url, timeout=60))
        reports.extend(data.get("reports", []))
    return reports


def process_assembly(report: dict[str, Any], by_gcf: dict[str, dict[str, str]], ref_gcas: set[str]) -> dict[str, Any]:
    acc = report["accession"]
    asm_info = report.get("assembly_info", {})
    org = report.get("organism", {})
    ann_info = report.get("annotation_info", {})
    asm_name = asm_info.get("assembly_name")
    paired = report.get("paired_accession")

    folder_url, folder_name = resolve_ftp_folder(acc, asm_name)
    out_dir = RAW_DIR / acc
    out_dir.mkdir(parents=True, exist_ok=True)

    md5_text = http_get_text(f"{folder_url}/md5checksums.txt", timeout=30)
    (out_dir / "md5checksums.txt").write_text(md5_text, encoding="utf-8")
    md5s = parse_md5checksums(md5_text)

    files_downloaded: dict[str, dict[str, Any]] = {}
    missing_required: list[str] = []

    for suffix in REQUIRED_SUFFIXES + OPTIONAL_SUFFIXES:
        target_name = f"{folder_name}{suffix}"
        if target_name not in md5s:
            if suffix in REQUIRED_SUFFIXES:
                missing_required.append(target_name)
            continue
        dest = out_dir / target_name
        size = download_with_md5(f"{folder_url}/{target_name}", dest, md5s[target_name])
        files_downloaded[suffix.lstrip("_")] = {
            "filename": target_name,
            "bytes": size,
            "md5": md5s[target_name],
            "url": f"{folder_url}/{target_name}",
        }

    g_row = by_gcf.get(acc)
    matched_gca = g_row["assembly_accession"] if g_row else (paired or "")
    matched_note = "exact" if (g_row and paired == matched_gca) else (f"version_diff ({paired} -> {matched_gca})" if g_row else "")

    total_bytes = sum(v["bytes"] for v in files_downloaded.values())
    log(
        f"  OK {acc} ({org.get('organism_name')}) -> {len(files_downloaded)} files, "
        f"{total_bytes / (1024 * 1024):.1f} MiB"
        + (f" [missing: {', '.join(missing_required)}]" if missing_required else "")
    )

    return {
        "refseq_accession": acc,
        "paired_genbank_accession": paired,
        "matched_genomes_tsv_accession": matched_gca or None,
        "matched_genomes_tsv_note": matched_note,
        "is_ref_core": bool(matched_gca in ref_gcas),
        "ftp_folder_name": folder_name,
        "ftp_url": folder_url,
        "organism_name": org.get("organism_name"),
        "tax_id": org.get("tax_id"),
        "infraspecific_names": org.get("infraspecific_names") or {},
        "assembly_name": asm_name,
        "assembly_level": asm_info.get("assembly_level"),
        "refseq_category": asm_info.get("refseq_category"),
        "release_date": asm_info.get("release_date"),
        "bioproject": asm_info.get("bioproject_accession"),
        "biosample": (asm_info.get("biosample") or {}).get("accession"),
        "total_sequence_length": report.get("assembly_stats", {}).get("total_sequence_length"),
        "scaffold_n50": report.get("assembly_stats", {}).get("scaffold_n50"),
        "annotation_name": ann_info.get("name"),
        "annotation_provider": ann_info.get("provider"),
        "annotation_release_date": ann_info.get("release_date"),
        "annotation_report_url": ann_info.get("report_url"),
        "annotation_gene_counts": (ann_info.get("stats") or {}).get("gene_counts") or {},
        "files": files_downloaded,
        "missing_required": missing_required,
        "downloaded_bytes": total_bytes,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4, help="Parallel assembly download workers (default: 4)")
    parser.add_argument("--accessions", nargs="*", help="Explicit GCF_ accessions (default: 22 curated phylum-balanced RefSeqs)")
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    by_gcf, total_ncbi_refseq = load_genomes_by_gcf()
    ref_gcas = {r["insdc_accession"] for r in json.loads(REF_JSON.read_text(encoding="utf-8"))}

    targets = args.accessions if args.accessions else default_target_accessions(by_gcf)
    log(f"Querying NCBI Datasets API v2 for {len(targets)} curated Fungi RefSeq assemblies (out of {total_ncbi_refseq} total NCBI fungal RefSeqs)...")
    reports = fetch_reports_for_accessions(targets)
    log(f"Found {len(reports)} RefSeq reports. Downloading via NCBI RefSeq FTP (workers={args.workers})...")

    results: list[dict[str, Any]] = []
    errors: list[tuple[str, str]] = []

    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futs = {pool.submit(process_assembly, r, by_gcf, ref_gcas): r["accession"] for r in reports}
        for fut in as_completed(futs):
            acc = futs[fut]
            try:
                results.append(fut.result())
            except Exception as exc:
                log(f"  ERR {acc}: {exc}")
                errors.append((acc, str(exc)))

    results.sort(key=lambda item: (item.get("organism_name") or "", item["refseq_accession"]))
    meta_path = RAW_DIR / "metadata.json"
    meta = {
        "source": "NCBI RefSeq FTP via NCBI Datasets API v2 (curated phylum-balanced core; 9/9 RefSeq phyla)",
        "taxon": {"name": "Fungi", "ncbi_taxid": 4751},
        "total_ncbi_refseq_assemblies": total_ncbi_refseq,
        "downloaded_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "assembly_count": len(results),
        "total_bytes": sum(r["downloaded_bytes"] for r in results),
        "assemblies": results,
        "errors": [{"accession": a, "error": e} for a, e in errors],
    }
    meta_path.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    total_mib = meta["total_bytes"] / (1024 * 1024)
    log(f"\nDone: {len(results)} assemblies downloaded ({total_mib:.1f} MiB total). Metadata: {meta_path}")
    if errors:
        log(f"Errors: {len(errors)}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
