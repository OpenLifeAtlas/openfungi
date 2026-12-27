#!/usr/bin/env python3
"""Run Stage 2 compleasm (e.g. fungi_odb10 or phylum-specific odb12) into qc/compleasm_stage2/."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import qc_pipeline as qp  # noqa: E402

STAGE2_DIR = qp.QC_DIR / "compleasm_stage2"
STAGE2_JSONL = qp.QC_DIR / "assembly_qc_stage2.jsonl"
STAGE2_QC_TSV = qp.QC_DIR / "assembly_qc_stage2.tsv"
STAGE2_DATA_TSV = ROOT / "data" / "assembly_qc_stage2.tsv"

FIELDS = [
    "assembly_accession",
    "species",
    "phylum",
    "order",
    "strain_isolate",
    "lineage",
    "compleasm_C_pct",
    "compleasm_S_pct",
    "compleasm_D_pct",
    "compleasm_F_pct",
    "compleasm_I_pct",
    "compleasm_M_pct",
    "compleasm_total_genes",
    "compleasm_summary",
    "compleasm_sec",
    "status",
    "error",
]


def load_done(path: Path) -> dict[str, dict[str, Any]]:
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


def write_tsvs(done: dict[str, dict[str, Any]]) -> None:
    rows = sorted(done.values(), key=lambda r: (r.get("phylum", ""), r.get("species", ""), r.get("assembly_accession", "")))
    for out_path in (STAGE2_QC_TSV, STAGE2_DATA_TSV):
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with out_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lineage", default="fungi_odb10")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--accessions", nargs="*", help="Explicit accessions (default: RefFungiGenomes).")
    parser.add_argument("--rebuild", action="store_true", help="Run update_manifest.py + build_site.py after each genome.")
    args = parser.parse_args()

    qp.ensure_lineage_cached(args.lineage)
    all_rows = qp.load_genomes()
    if args.accessions:
        allow = set(args.accessions)
        targets = [r for r in all_rows if r["assembly_accession"] in allow]
    else:
        allow = qp.load_ref_accessions()
        targets = [r for r in all_rows if r["assembly_accession"] in allow]

    STAGE2_DIR.mkdir(parents=True, exist_ok=True)
    qp.TMP_DIR.mkdir(parents=True, exist_ok=True)
    done = load_done(STAGE2_JSONL)
    todo = [r for r in targets if r["assembly_accession"] not in done]

    print(f"Stage 2 ({args.lineage}) targets: {len(targets)} | Already complete: {len(targets) - len(todo)} | To run: {len(todo)}")
    ok = 0
    errs = 0
    t_start = time.monotonic()
    for idx, row in enumerate(todo, start=1):
        acc = row["assembly_accession"]
        work_dir = qp.TMP_DIR / f"s2_{acc}"
        work_dir.mkdir(parents=True, exist_ok=True)
        rec: dict[str, Any] = {
            "assembly_accession": acc,
            "species": row.get("species", ""),
            "phylum": row.get("phylum", ""),
            "order": row.get("order", ""),
            "strain_isolate": row.get("strain_isolate", ""),
            "lineage": args.lineage,
            "status": "error",
            "error": "",
        }
        t0 = time.monotonic()
        try:
            gz = qp.ensure_assembly_gz(acc, work_dir)
            tmp_fna = work_dir / f"{acc}.fna"
            qp.decompress_gz(gz, tmp_fna)
            res = qp.run_compleasm(tmp_fna, STAGE2_DIR / acc, lineage=args.lineage, threads=args.threads)
            rec.update(res)
            rec["compleasm_sec"] = round(time.monotonic() - t0, 1)
            rec["status"] = "ok"
            done[acc] = rec
            ok += 1
            print(f"[{idx}/{len(todo)}] OK  {row['species']:28s} {acc:16s} {rec['compleasm_summary']} ({rec['compleasm_sec']:.1f}s)", flush=True)
        except Exception as exc:
            rec["error"] = str(exc).replace("\n", " ").replace("\t", " ")[:400]
            errs += 1
            print(f"[{idx}/{len(todo)}] ERR {row['species']:28s} {acc:16s} {rec['error']}", flush=True)
        finally:
            shutil.rmtree(work_dir, ignore_errors=True)

        with STAGE2_JSONL.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(rec, ensure_ascii=False) + "\n")
            handle.flush()
        write_tsvs(done)
        if rec["status"] == "ok" and args.rebuild:
            subprocess.run([sys.executable, str(ROOT / "scripts" / "update_manifest.py")], check=True)
            subprocess.run([sys.executable, str(ROOT / "scripts" / "build_site.py")], check=True)

    print(f"\nStage 2 finished in {time.monotonic() - t_start:.1f}s | OK: {ok} | Errors: {errs}")
    return 0 if errs == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
