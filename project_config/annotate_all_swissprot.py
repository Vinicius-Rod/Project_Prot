#!/usr/bin/env python3
import argparse
import csv
import json
import re
import sys
import time
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

ARCHIVES_DIR = Path("/home/vinicius/Documentos/Project/foldseek_archives")
RESULTS_DIR = Path("/home/vinicius/Documentos/Project/results")
CACHE_PATH = RESULTS_DIR / "annotation_cache.json"


def extract_protein_folder(tsv_path: Path) -> str:
    m = re.match(r"^([A-Za-z0-9]+_[A-Za-z0-9]+)_foldseek_swissprot\.tsv$", tsv_path.name)
    if m:
        return m.group(1)
    if tsv_path.parent != ARCHIVES_DIR and tsv_path.parent.name:
        return tsv_path.parent.name
    return tsv_path.name.replace("_foldseek_swissprot.tsv", "")


def extract_uniprot_acc(target: str) -> str | None:
    m = re.search(r"AF-([A-Z0-9]+)-", target)
    if m:
        return m.group(1)
    if re.fullmatch(
        r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}",
        target.strip(),
    ):
        return target.strip()
    return None


def fetch_uniprot_info(acc: str, cache: dict) -> dict:
    if acc in cache:
        return cache[acc]

    url = f"https://rest.uniprot.org/uniprotkb/{acc}.json"
    info = {"gene_symbol": "", "protein_name": "", "organism": ""}

    try:
        with urlopen(url, timeout=15) as resp:
            data = json.loads(resp.read().decode("utf-8"))

        genes = data.get("genes") or []
        if genes:
            gene_name = (genes[0].get("geneName") or {}).get("value")
            if gene_name:
                info["gene_symbol"] = gene_name

        prot_desc = data.get("proteinDescription") or {}
        rec_name = prot_desc.get("recommendedName") or {}
        full_name = (rec_name.get("fullName") or {}).get("value")
        if not full_name:
            sub_names = prot_desc.get("submissionNames") or []
            if sub_names:
                full_name = (sub_names[0].get("fullName") or {}).get("value")
        info["protein_name"] = full_name or ""
        info["organism"] = (data.get("organism") or {}).get("scientificName") or ""
    except (HTTPError, URLError, TimeoutError, json.JSONDecodeError):
        pass

    cache[acc] = info
    return info


def annotate_tsv(in_tsv: Path, out_tsv: Path, cache: dict, only_human: bool = True) -> tuple[int, int]:
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    cols = [
        "query", "target", "uniprot_acc", "gene_symbol", "protein_name", "organism",
        "fident", "alnlen", "mismatch", "gapopen", "qstart", "qend",
        "tstart", "tend", "evalue", "bits", "prob",
    ]

    total_rows = 0
    kept_rows = 0

    with in_tsv.open("r", encoding="utf-8", newline="") as fin, out_tsv.open(
        "w", encoding="utf-8", newline=""
    ) as fout:
        reader = csv.reader(fin, delimiter="\t")
        writer = csv.writer(fout, delimiter="\t", lineterminator="\n")
        writer.writerow(cols)

        for row in reader:
            if not row or len(row) < 13:
                continue
            total_rows += 1
            target = row[1].strip()
            acc = extract_uniprot_acc(target) or ""

            if acc:
                prev_len = len(cache)
                meta = fetch_uniprot_info(acc, cache)
                if len(cache) > prev_len:
                    time.sleep(0.05)
            else:
                meta = {"gene_symbol": "", "protein_name": "", "organism": ""}

            organism = meta["organism"].strip()
            if only_human and organism.lower() != "homo sapiens":
                continue

            writer.writerow([
                row[0], target, acc,
                meta["gene_symbol"], meta["protein_name"], organism,
                row[2], row[3], row[4], row[5], row[6], row[7],
                row[8], row[9], row[10], row[11], row[12],
            ])
            kept_rows += 1

    return kept_rows, total_rows


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Anota TSVs do Foldseek Swiss-Prot e salva em results/<PROTEINA>/."
    )
    parser.add_argument(
        "--keep-all-species",
        action="store_true",
        help="Mantém todas as espécies em vez de filtrar apenas Homo sapiens.",
    )
    args = parser.parse_args()
    only_human = not args.keep_all_species

    if not ARCHIVES_DIR.is_dir():
        print(f"[ERRO] Diretório de arquivos não encontrado: {ARCHIVES_DIR}", file=sys.stderr)
        sys.exit(1)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    tsv_files = sorted(ARCHIVES_DIR.glob("*/*_foldseek_swissprot.tsv"))

    if not tsv_files:
        print(f"[AVISO] Nenhum *_foldseek_swissprot.tsv encontrado em {ARCHIVES_DIR}")
        sys.exit(0)

    cache = {}
    if CACHE_PATH.exists():
        try:
            cache = json.loads(CACHE_PATH.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            cache = {}

    suffix = "homo_sapiens.tsv" if only_human else "annotated.tsv"

    for in_tsv in tsv_files:
        protein_id = extract_protein_folder(in_tsv)
        out_tsv = RESULTS_DIR / protein_id / f"{protein_id}_foldseek_swissprot_{suffix}"
        kept, total = annotate_tsv(in_tsv, out_tsv, cache, only_human=only_human)
        print(f"[OK] {protein_id} -> {out_tsv} ({kept}/{total} linhas mantidas)")

    CACHE_PATH.write_text(json.dumps(cache, indent=2, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
