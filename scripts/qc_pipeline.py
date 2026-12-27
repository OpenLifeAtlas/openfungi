#!/usr/bin/env python3
"""Resumable NCBI-only download, assembly-stats, and compleasm QC pipeline for OpenFungi.

Uses the local micromamba environment `~/micromamba/envs/oomycete-qc` (compleasm 0.2.10,
miniprot 0.18-r281, hmmer 3.4, ncbi-datasets-cli 18.44.1, seqkit v2.14.0, pigz 2.8).

Designed for tiered QC:
  - Pilot benchmark: 8-10 representative genomes spanning fungal phyla (--accessions ... --out-dir qc/bench_pilot)
  - Wave 1 target:   RefFungiGenomes + ~810 Complete Genomes (Stage 1: qc/compleasm/, Stage 2: qc/compleasm_stage2/)
  - Wave 2 (future): 1,639 type-material species or 5,635 NCBI references (only after approval)

Keeps busco-data.s3.amazonaws.com lineage downloads & fast-fails busco-data.ezlab.org so
blocked ezlab mirrors never hang workers. Supports --delete-fna-after for storage hygiene.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
GENOMES_GZ = ROOT / "data" / "genomes_all.tsv.gz"
REF_JSON = ROOT / "data" / "ref_genomes.json"
QC_DIR = ROOT / "qc"
ASSEMBLIES_DIR = QC_DIR / "assemblies"
COMPLEASM_DIR = QC_DIR / "compleasm"
MB_DIR = QC_DIR / "mb_downloads"
TMP_DIR = QC_DIR / "tmp"
CHECKPOINT_JSONL = QC_DIR / "assembly_qc.jsonl"
SUMMARY_TSV = QC_DIR / "assembly_qc.tsv"
DATA_STAGE1_TSV = ROOT / "data" / "assembly_qc_stage1.tsv"
FAILED_TSV = QC_DIR / "downloads_failed.tsv"

ENV_BIN = Path.home() / "micromamba" / "envs" / "oomycete-qc" / "bin"

TSV_FIELDS = [
    "assembly_accession",
    "species",
    "genus",
    "phylum",
    "class",
    "order",
    "strain_isolate",
    "assembly_level",
    "is_reference",
    "from_type_material",
    "has_annotation",
    "status",
    "fasta_gz",
    "fasta_gz_bytes",
    "total_bp",
    "scaffolds",
    "max_contig_bp",
    "n50",
    "l50",
    "n90",
    "gc_pct",
    "n_count",
    "n_pct",
    "gap_count",
    "lineage",
    "compleasm_C_pct",
    "compleasm_S_pct",
    "compleasm_D_pct",
    "compleasm_F_pct",
    "compleasm_I_pct",
    "compleasm_M_pct",
    "compleasm_total_genes",
    "compleasm_summary",
    "triage_tier",
    "download_sec",
    "stats_sec",
    "compleasm_sec",
    "total_sec",
    "error",
]

write_lock = threading.Lock()


def tool_env() -> dict[str, str]:
    env = os.environ.copy()
    if ENV_BIN.exists():
        env["PATH"] = f"{ENV_BIN}:{env.get('PATH', '')}"
    return env


def tool_path(name: str) -> str:
    candidate = ENV_BIN / name
    if candidate.exists():
        return str(candidate)
    found = shutil.which(name)
    if found:
        return found
    raise FileNotFoundError(f"Required tool {name!r} not found in {ENV_BIN} or PATH.")


def load_genomes(path: Path = GENOMES_GZ) -> list[dict[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_ref_accessions() -> set[str]:
    if not REF_JSON.exists():
        return set()
    data = json.loads(REF_JSON.read_text(encoding="utf-8"))
    return {r["insdc_accession"] for r in data if r.get("insdc_accession")}


def assign_triage_tier(c_pct: float | str, d_pct: float | str, n_pct: float | str, n50: int | str) -> str:
    if c_pct == "" or d_pct == "":
        return "pending"
    c = float(c_pct)
    d = float(d_pct)
    n = float(n_pct) if n_pct != "" else 0.0
    n50_val = int(n50) if n50 != "" else 0
    if c < 90.0:
        return "D_incomplete"
    if d >= 20.0:
        return "C_high_dup"
    if c >= 95.0 and n <= 2.0 and n50_val >= 100_000:
        return "A_high_quality"
    return "B_usable_draft"


def load_completed(path: Path) -> dict[str, dict[str, Any]]:
    done: dict[str, dict[str, Any]] = {}
    if not path.exists():
        return done
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        rec = json.loads(line)
        if rec.get("status") == "ok":
            done[rec["assembly_accession"]] = rec
    return done


def append_checkpoint(rec: dict[str, Any], checkpoint_path: Path) -> None:
    checkpoint_path.parent.mkdir(parents=True, exist_ok=True)
    with write_lock:
        with checkpoint_path.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(rec, ensure_ascii=False) + "\n")
            handle.flush()


def write_summary_tsv(records_by_acc: dict[str, dict[str, Any]], out_paths: list[Path]) -> None:
    ordered = sorted(
        records_by_acc.values(),
        key=lambda r: (
            0 if str(r.get("is_reference")) == "true" else 1,
            r.get("phylum", ""),
            r.get("species", ""),
            r.get("assembly_accession", ""),
        ),
    )
    for out_path in out_paths:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with out_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=TSV_FIELDS, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            for rec in ordered:
                writer.writerow(rec)


def log_failure(row: dict[str, str], stage: str, msg: str) -> None:
    QC_DIR.mkdir(parents=True, exist_ok=True)
    exists = FAILED_TSV.exists()
    with write_lock:
        with FAILED_TSV.open("a", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=["assembly_accession", "species", "phylum", "assembly_level", "stage", "error"],
                delimiter="\t",
            )
            if not exists:
                writer.writeheader()
            writer.writerow(
                {
                    "assembly_accession": row["assembly_accession"],
                    "species": row["species"],
                    "phylum": row.get("phylum", ""),
                    "assembly_level": row.get("assembly_level", ""),
                    "stage": stage,
                    "error": msg.replace("\n", " ").replace("\t", " ")[:400],
                }
            )


def ensure_lineage_cached(lineage: str) -> Path:
    """Download a BUSCO/compleasm lineage from S3 if not already cached in qc/mb_downloads/."""
    MB_DIR.mkdir(parents=True, exist_ok=True)
    done_marker = MB_DIR / f"{lineage}.done"
    lin_dir = MB_DIR / lineage
    if done_marker.exists() and lin_dir.exists():
        return lin_dir

    # Discover latest tarball for this lineage on busco-data.s3.amazonaws.com
    list_url = f"https://busco-data.s3.amazonaws.com/?list-type=2&prefix=lineages/{lineage}."
    req = urllib.request.Request(list_url, headers={"User-Agent": "OpenFungi/0.1"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        xml_text = resp.read().decode("utf-8", errors="replace")
    keys = sorted(re.findall(r"<Key>(lineages/[^<]+\.tar\.gz)</Key>", xml_text))
    if not keys:
        raise RuntimeError(f"No S3 tarball found for lineage {lineage!r} at {list_url}")
    latest_key = keys[-1]
    tar_url = f"https://busco-data.s3.amazonaws.com/{latest_key}"
    tar_path = MB_DIR / f"{lineage}.tar.gz"
    print(f"Downloading {tar_url} -> {tar_path} ...", flush=True)
    req2 = urllib.request.Request(tar_url, headers={"User-Agent": "OpenFungi/0.1"})
    with urllib.request.urlopen(req2, timeout=300) as resp, tar_path.open("wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)
    subprocess.run(["tar", "-xzf", str(tar_path), "-C", str(MB_DIR)], check=True)
    tar_path.unlink(missing_ok=True)
    done_marker.touch()
    return lin_dir


def download_url_to_file(url: str, dest: Path, timeout: int = 300) -> None:
    req = urllib.request.Request(url, headers={"User-Agent": "OpenFungi/0.1"})
    with urllib.request.urlopen(req, timeout=timeout) as resp, dest.open("wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)


def compress_to_gz(src: Path, dest_gz: Path) -> None:
    pigz = str(ENV_BIN / "pigz") if (ENV_BIN / "pigz").exists() else shutil.which("pigz")
    tmp_gz = dest_gz.with_suffix(dest_gz.suffix + ".part")
    if pigz:
        with tmp_gz.open("wb") as out:
            subprocess.run([pigz, "-c", "-p", "4", str(src)], stdout=out, check=True, env=tool_env())
    else:
        with src.open("rb") as inp, gzip.open(tmp_gz, "wb", compresslevel=6) as out:
            shutil.copyfileobj(inp, out, length=1024 * 1024)
    tmp_gz.replace(dest_gz)


def decompress_gz(src_gz: Path, dest_fna: Path) -> None:
    pigz = str(ENV_BIN / "pigz") if (ENV_BIN / "pigz").exists() else shutil.which("pigz")
    if pigz:
        with dest_fna.open("wb") as out:
            subprocess.run([pigz, "-dc", "-p", "4", str(src_gz)], stdout=out, check=True, env=tool_env())
    else:
        with gzip.open(src_gz, "rb") as inp, dest_fna.open("wb") as out:
            shutil.copyfileobj(inp, out, length=1024 * 1024)


def download_insdc_assembly(acc: str, dest_gz: Path, work_dir: Path) -> None:
    """Download a GenBank/RefSeq GCA_/GCF_ assembly via NCBI datasets CLI, with ENA fallback."""
    zip_path = work_dir / f"{acc}.zip"
    datasets = tool_path("datasets")
    cmd = [datasets, "download", "genome", "accession", acc, "--include", "genome", "--no-progressbar", "--filename", str(zip_path)]
    proc = subprocess.run(cmd, capture_output=True, text=True, env=tool_env(), timeout=600)
    if proc.returncode == 0 and zip_path.exists() and zip_path.stat().st_size > 1000:
        fna_tmp = work_dir / f"{acc}.fna"
        with zipfile.ZipFile(zip_path) as zf:
            fnas = [name for name in zf.namelist() if name.endswith(("_genomic.fna", ".fna", ".fa"))]
            if not fnas:
                raise RuntimeError(f"No FASTA file inside datasets zip for {acc}: {zf.namelist()[:10]}")
            with zf.open(fnas[0]) as src, fna_tmp.open("wb") as dst:
                shutil.copyfileobj(src, dst, length=1024 * 1024)
        compress_to_gz(fna_tmp, dest_gz)
        return

    err_detail = (proc.stderr or proc.stdout or "").strip()[:240]
    if acc.startswith("GCA_"):
        ena_url = f"https://www.ebi.ac.uk/ena/browser/api/fasta/{acc}?download=true&gzip=true"
        try:
            tmp_gz = dest_gz.with_suffix(dest_gz.suffix + ".part")
            download_url_to_file(ena_url, tmp_gz, timeout=300)
            if tmp_gz.stat().st_size < 1000:
                tmp_gz.unlink(missing_ok=True)
                raise RuntimeError(f"ENA returned tiny response for {acc}")
            tmp_gz.replace(dest_gz)
            return
        except Exception as ena_exc:
            raise RuntimeError(f"datasets failed ({err_detail}); ENA fallback failed ({ena_exc})") from ena_exc
    raise RuntimeError(f"datasets failed for {acc}: {err_detail}")


def ensure_assembly_gz(acc: str, work_dir: Path) -> Path:
    dest_gz = ASSEMBLIES_DIR / f"{acc}.fna.gz"
    if dest_gz.exists() and dest_gz.stat().st_size > 1000:
        return dest_gz
    ASSEMBLIES_DIR.mkdir(parents=True, exist_ok=True)
    download_insdc_assembly(acc, dest_gz, work_dir)
    return dest_gz


def compute_assembly_stats(fna_path: Path) -> dict[str, Any]:
    lengths: list[int] = []
    gc = 0
    n_count = 0
    gap_count = 0
    cur_len = 0
    in_n = False

    with fna_path.open("rb") as handle:
        for raw in handle:
            if raw.startswith(b">"):
                if cur_len > 0:
                    lengths.append(cur_len)
                cur_len = 0
                in_n = False
                continue
            line = raw.strip().upper()
            if not line:
                continue
            cur_len += len(line)
            gc += line.count(b"G") + line.count(b"C")
            line_n = line.count(b"N")
            n_count += line_n
            if line_n:
                for seg in re.finditer(rb"N+", line):
                    if seg.start() == 0 and in_n:
                        continue
                    gap_count += 1
                in_n = line.endswith(b"N")
            else:
                in_n = False
    if cur_len > 0:
        lengths.append(cur_len)
    if not lengths:
        raise RuntimeError(f"Empty FASTA: {fna_path}")

    lengths.sort(reverse=True)
    total_bp = sum(lengths)
    half = total_bp * 0.5
    ninety = total_bp * 0.9
    acc = 0
    n50 = lengths[-1]
    l50 = len(lengths)
    n90 = lengths[-1]
    got_50 = False
    for idx, length in enumerate(lengths, start=1):
        acc += length
        if not got_50 and acc >= half:
            n50 = length
            l50 = idx
            got_50 = True
        if acc >= ninety:
            n90 = length
            break

    acgt = total_bp - n_count
    gc_pct = (100.0 * gc / acgt) if acgt > 0 else 0.0
    n_pct = (100.0 * n_count / total_bp) if total_bp > 0 else 0.0

    return {
        "total_bp": total_bp,
        "scaffolds": len(lengths),
        "max_contig_bp": lengths[0],
        "n50": n50,
        "l50": l50,
        "n90": n90,
        "gc_pct": round(gc_pct, 2),
        "n_count": n_count,
        "n_pct": round(n_pct, 3),
        "gap_count": gap_count,
    }


def parse_compleasm_summary(summary_path: Path) -> dict[str, Any]:
    text = summary_path.read_text(encoding="utf-8")
    vals: dict[str, Any] = {
        "compleasm_C_pct": "",
        "compleasm_S_pct": "",
        "compleasm_D_pct": "",
        "compleasm_F_pct": "",
        "compleasm_I_pct": "",
        "compleasm_M_pct": "",
        "compleasm_total_genes": "",
        "compleasm_summary": "",
    }
    for line in text.splitlines():
        line = line.strip()
        m = re.match(r"^([SDFIM]):\s*([\d.]+)%\s*,\s*(\d+)", line)
        if m:
            vals[f"compleasm_{m.group(1)}_pct"] = float(m.group(2))
        elif line.startswith("N:"):
            nm = re.match(r"^N:\s*(\d+)", line)
            if nm:
                vals["compleasm_total_genes"] = int(nm.group(1))
    if vals["compleasm_S_pct"] != "" and vals["compleasm_D_pct"] != "":
        vals["compleasm_C_pct"] = round(float(vals["compleasm_S_pct"]) + float(vals["compleasm_D_pct"]), 2)
    parts = []
    for k in ("S", "D", "F", "I", "M"):
        v = vals[f"compleasm_{k}_pct"]
        if v != "":
            parts.append(f"{k}:{v:.2f}%")
    if vals["compleasm_total_genes"] != "":
        parts.append(f"n:{vals['compleasm_total_genes']}")
    vals["compleasm_summary"] = " ".join(parts)
    return vals


def run_compleasm(fna_path: Path, out_dir: Path, lineage: str, threads: int, keep_tmp_gff: bool = False) -> dict[str, Any]:
    py_bin = str(ENV_BIN / "python") if (ENV_BIN / "python").exists() else sys.executable
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    odb_match = re.search(r"(odb\d+)$", lineage)
    odb = odb_match.group(1) if odb_match else "odb12"

    # Run compleasm offline against pre-cached busco-data.s3.amazonaws.com lineage files
    # so unreachable busco-data.ezlab.org hosts fail immediately instead of stalling workers.
    wrapper = (
        "import os, sys, urllib.request, urllib.error, compleasm\n"
        "_orig = urllib.request.urlretrieve\n"
        "def _fast_retrieve(url, filename=None, *a, **kw):\n"
        "    if 'busco-data.ezlab.org' in str(url):\n"
        "        raise urllib.error.URLError('Fast-fail: busco-data.ezlab.org blocked; using S3 cache')\n"
        "    return _orig(url, filename, *a, **kw)\n"
        "urllib.request.urlretrieve = _fast_retrieve\n"
        "_orig_dl = compleasm.Downloader.download_lineage\n"
        "def _skip_default_dl(self, lineage, odb):\n"
        "    full = f\"{lineage.strip().split('_')[0]}_{odb}\"\n"
        "    if full == 'eukaryota_' + odb and not os.path.exists(os.path.join(self.download_dir, full + '.done')):\n"
        "        return\n"
        "    return _orig_dl(self, lineage, odb)\n"
        "compleasm.Downloader.download_lineage = _skip_default_dl\n"
        "compleasm.Downloader.download_placement = lambda self, *a, **kw: None\n"
        "compleasm.main()\n"
    )
    cmd = [
        py_bin, "-c", wrapper,
        "run",
        "-a", str(fna_path),
        "-o", str(out_dir),
        "-l", lineage,
        "--odb", odb,
        "-L", str(MB_DIR),
        "-t", str(threads),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, env=tool_env(), timeout=1800)
    if proc.returncode != 0:
        raise RuntimeError(f"compleasm failed ({proc.returncode}): {(proc.stderr or proc.stdout).strip()[-400:]}")
    summary = out_dir / "summary.txt"
    if not summary.exists():
        raise RuntimeError(f"compleasm did not produce {summary}")
    parsed = parse_compleasm_summary(summary)

    if not keep_tmp_gff:
        for child in out_dir.rglob("*"):
            if child.is_file() and child.name in {"miniprot_output.gff", "translated_protein.fasta", "gene_marker.fasta"}:
                child.unlink(missing_ok=True)
            elif child.is_file() and child.suffix in {".mpi", ".gff"} and child.name != "full_table.tsv":
                child.unlink(missing_ok=True)
    return parsed


def process_one(
    row: dict[str, str],
    lineage: str,
    threads: int,
    out_root: Path,
    checkpoint_path: Path,
    delete_fna_after: bool = False,
) -> dict[str, Any]:
    t0 = time.monotonic()
    acc = row["assembly_accession"]
    work_dir = TMP_DIR / acc
    work_dir.mkdir(parents=True, exist_ok=True)

    rec: dict[str, Any] = {
        "assembly_accession": acc,
        "species": row.get("species", ""),
        "genus": row.get("genus", ""),
        "phylum": row.get("phylum", ""),
        "class": row.get("class", ""),
        "order": row.get("order", ""),
        "strain_isolate": row.get("strain_isolate", ""),
        "assembly_level": row.get("assembly_level", ""),
        "is_reference": row.get("is_reference", "false"),
        "from_type_material": row.get("from_type_material", "false"),
        "has_annotation": row.get("has_annotation", "false"),
        "lineage": lineage,
        "status": "error",
        "error": "",
    }
    try:
        td0 = time.monotonic()
        fna_gz = ensure_assembly_gz(acc, work_dir)
        rec["download_sec"] = round(time.monotonic() - td0, 2)
        rec["fasta_gz"] = str(fna_gz.relative_to(ROOT))
        rec["fasta_gz_bytes"] = fna_gz.stat().st_size

        tmp_fna = work_dir / f"{acc}.fna"
        decompress_gz(fna_gz, tmp_fna)

        ts0 = time.monotonic()
        rec.update(compute_assembly_stats(tmp_fna))
        rec["stats_sec"] = round(time.monotonic() - ts0, 2)

        tc0 = time.monotonic()
        out_dir = out_root / acc
        rec.update(run_compleasm(tmp_fna, out_dir, lineage=lineage, threads=threads))
        rec["compleasm_sec"] = round(time.monotonic() - tc0, 2)
        rec["triage_tier"] = assign_triage_tier(
            rec.get("compleasm_C_pct", ""),
            rec.get("compleasm_D_pct", ""),
            rec.get("n_pct", ""),
            rec.get("n50", ""),
        )
        rec["status"] = "ok"
        if delete_fna_after:
            fna_gz.unlink(missing_ok=True)
            rec["fasta_gz"] = ""
    except Exception as exc:
        rec["error"] = str(exc).replace("\n", " ").replace("\t", " ")[:400]
        log_failure(row, "pipeline", rec["error"])
    finally:
        rec["total_sec"] = round(time.monotonic() - t0, 2)
        shutil.rmtree(work_dir, ignore_errors=True)

    append_checkpoint(rec, checkpoint_path)
    return rec


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lineage", default="fungi_odb12", help="compleasm lineage (e.g., fungi_odb12 or fungi_odb10)")
    parser.add_argument("--threads", type=int, default=8, help="Threads per compleasm worker")
    parser.add_argument("--workers", type=int, default=1, help="Concurrent genome workers")
    parser.add_argument("--wave1", action="store_true", help="Select RefFungiGenomes + all Complete Genome assemblies")
    parser.add_argument("--ref-only", action="store_true", help="Select only RefFungiGenomes")
    parser.add_argument("--accessions", nargs="*", help="Explicit assembly_accession allowlist")
    parser.add_argument("--limit", type=int, default=0, help="Optional cap on number of genomes to run")
    parser.add_argument("--out-dir", type=Path, default=COMPLEASM_DIR, help="Output dir for compleasm results")
    parser.add_argument("--checkpoint", type=Path, default=CHECKPOINT_JSONL, help="Checkpoint JSONL path")
    parser.add_argument("--summary-tsv", type=Path, default=SUMMARY_TSV, help="Summary TSV path")
    parser.add_argument("--sync-data-stage1", action="store_true", help="Also write summary TSV to data/assembly_qc_stage1.tsv")
    parser.add_argument("--delete-fna-after", action="store_true", help="Delete downloaded .fna.gz after stats+compleasm")
    args = parser.parse_args()

    ensure_lineage_cached(args.lineage)

    rows = load_genomes()
    if args.accessions:
        allow = set(args.accessions)
        rows = [r for r in rows if r["assembly_accession"] in allow]
    elif args.ref_only:
        allow = load_ref_accessions()
        rows = [r for r in rows if r["assembly_accession"] in allow]
    elif args.wave1:
        allow = load_ref_accessions()
        rows = [r for r in rows if r["assembly_accession"] in allow or r.get("assembly_level") == "Complete Genome"]
    else:
        print("Refusing to download all ~27,274 fungal assemblies without --wave1, --ref-only, or --accessions.", file=sys.stderr)
        return 2

    args.out_dir.mkdir(parents=True, exist_ok=True)
    TMP_DIR.mkdir(parents=True, exist_ok=True)

    completed = load_completed(args.checkpoint)
    todo = [r for r in rows if r["assembly_accession"] not in completed]
    todo.sort(key=lambda r: int(r["size_bp"]) if (r.get("size_bp") or "").isdigit() else 10**12)
    if args.limit > 0:
        todo = todo[: args.limit]

    print(
        f"Lineage: {args.lineage} | Target rows: {len(rows)} | Already complete: {len(rows) - len([r for r in rows if r['assembly_accession'] not in completed])} | To run now: {len(todo)}",
        flush=True,
    )
    if not todo:
        return 0

    out_paths = [args.summary_tsv]
    if args.sync_data_stage1:
        out_paths.append(DATA_STAGE1_TSV)

    t_start = time.monotonic()
    ok_count = 0
    err_count = 0

    if args.workers <= 1:
        for idx, row in enumerate(todo, start=1):
            rec = process_one(row, args.lineage, args.threads, args.out_dir, args.checkpoint, args.delete_fna_after)
            if rec["status"] == "ok":
                ok_count += 1
                completed[rec["assembly_accession"]] = rec
                print(
                    f"[{idx}/{len(todo)}] OK  {rec['phylum']:16s} {rec['species']:28s} {rec['assembly_accession']:16s} "
                    f"{rec['total_bp']/1e6:6.1f} Mb  N50={rec['n50']/1e3:7.1f} kb  "
                    f"{rec['compleasm_summary']}  ({rec['total_sec']:.1f}s: dl {rec['download_sec']:.1f}s, c {rec['compleasm_sec']:.1f}s)",
                    flush=True,
                )
            else:
                err_count += 1
                print(f"[{idx}/{len(todo)}] ERR {rec['species']:28s} {rec['assembly_accession']:16s} {rec['error']}", flush=True)
            write_summary_tsv(completed, out_paths)
    else:
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = {
                pool.submit(process_one, row, args.lineage, args.threads, args.out_dir, args.checkpoint, args.delete_fna_after): row
                for row in todo
            }
            for idx, fut in enumerate(as_completed(futs), start=1):
                rec = fut.result()
                if rec["status"] == "ok":
                    ok_count += 1
                    completed[rec["assembly_accession"]] = rec
                    print(
                        f"[{idx}/{len(todo)}] OK  {rec['phylum']:16s} {rec['species']:28s} {rec['assembly_accession']:16s} "
                        f"{rec['total_bp']/1e6:6.1f} Mb  N50={rec['n50']/1e3:7.1f} kb  "
                        f"{rec['compleasm_summary']}  ({rec['total_sec']:.1f}s: dl {rec['download_sec']:.1f}s, c {rec['compleasm_sec']:.1f}s)",
                        flush=True,
                    )
                else:
                    err_count += 1
                    print(f"[{idx}/{len(todo)}] ERR {rec['species']:28s} {rec['assembly_accession']:16s} {rec['error']}", flush=True)
                write_summary_tsv(completed, out_paths)

    elapsed = time.monotonic() - t_start
    print(f"\nDone in {elapsed:.1f}s | OK: {ok_count} | Errors: {err_count} | Summary: {args.summary_tsv}")
    return 0 if err_count == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
