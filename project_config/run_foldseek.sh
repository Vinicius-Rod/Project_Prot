#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# RUN FOLDSEEK
# Busca estrutural em lote para domínios extracelulares (.pdb)
# + anotação automática via UniProt + filtro Homo sapiens
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

FOLDSEEK_BIN="${FOLDSEEK_BIN:-$HOME/foldseek/bin/foldseek}"
SELECT_DOMAIN_DIR="${SELECT_DOMAIN_DIR:-$PROJECT_ROOT/select_domain}"
FOLDSEEK_ARCHIVES="${FOLDSEEK_ARCHIVES:-$PROJECT_ROOT/foldseek_archives}"
RESULTS_DIR="${RESULTS_DIR:-$PROJECT_ROOT/results}"
ANNOTATE_PY="${ANNOTATE_PY:-$SCRIPT_DIR/annotate_foldseek_uniprot.py}"

SWISSPROT_DB="${FOLDSEEK_SWISSPROT_DB:-$FOLDSEEK_ARCHIVES/afdb_swissprot_db/afdb_swissprot}"
PDB_DB="${FOLDSEEK_PDB_DB:-$FOLDSEEK_ARCHIVES/pdb_db/pdb}"

EVALUE_CUTOFF="${FOLDSEEK_EVALUE:-1e-1}"
COV_CUTOFF="${FOLDSEEK_COV:-0.35}"
COV_MODE="${FOLDSEEK_COV_MODE:-0}"
MAX_SEQS="${FOLDSEEK_MAX_SEQS:-2000}"
THREADS="${FOLDSEEK_THREADS:-4}"
ONLY_HUMAN="${ONLY_HUMAN:-1}"

FORMAT_COLS="query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,prob"

if [[ ! -x "$FOLDSEEK_BIN" ]]; then
  echo "[ERRO] Binário do Foldseek não encontrado em: $FOLDSEEK_BIN" >&2
  exit 1
fi

if [[ ! -d "$SELECT_DOMAIN_DIR" ]]; then
  echo "[ERRO] Diretório select_domain não encontrado em: $SELECT_DOMAIN_DIR" >&2
  exit 1
fi

DATABASES=()
if [[ -f "${SWISSPROT_DB}.dbtype" || -f "${SWISSPROT_DB}" ]]; then
  DATABASES+=("swissprot:${SWISSPROT_DB}")
fi
if [[ -f "${PDB_DB}.dbtype" || -f "${PDB_DB}" ]]; then
  DATABASES+=("pdb:${PDB_DB}")
fi

if [[ ${#DATABASES[@]} -eq 0 ]]; then
  echo "[ERRO] Nenhum banco Foldseek válido encontrado em $FOLDSEEK_ARCHIVES" >&2
  exit 1
fi

AMOSTRAS=()
if [[ $# -gt 0 ]]; then
  AMOSTRAS=("$@")
else
  for d in "$SELECT_DOMAIN_DIR"/*; do
    [[ -d "$d" ]] && AMOSTRAS+=("$(basename "$d")")
  done
fi

if [[ ${#AMOSTRAS[@]} -eq 0 ]]; then
  echo "[AVISO] Nenhuma amostra encontrada em $SELECT_DOMAIN_DIR"
  exit 0
fi

mkdir -p "$RESULTS_DIR"

filter_human_tsv() {
  local in_tsv="$1"
  local out_tsv="$2"
  python3 - "$in_tsv" "$out_tsv" <<'PY'
import csv
import sys
from pathlib import Path

in_path = Path(sys.argv[1])
out_path = Path(sys.argv[2])
out_path.parent.mkdir(parents=True, exist_ok=True)

with in_path.open("r", encoding="utf-8", newline="") as fin, out_path.open(
    "w", encoding="utf-8", newline=""
) as fout:
    reader = csv.reader(fin, delimiter="\t")
    writer = csv.writer(fout, delimiter="\t", lineterminator="\n")
    header = next(reader, None)
    if header is None:
        sys.exit(0)
    writer.writerow(header)
    org_idx = header.index("organism") if "organism" in header else 5
    for row in reader:
        if len(row) > org_idx and row[org_idx].strip().lower() == "homo sapiens":
            writer.writerow(row)
PY
}

for amostra in "${AMOSTRAS[@]}"; do
  sample_dom_dir="$SELECT_DOMAIN_DIR/$amostra"
  pdb_query="$(find "$sample_dom_dir" -maxdepth 1 -type f -name "${amostra}_extracellular_*.pdb" | sort | head -n 1)"

  if [[ -z "${pdb_query:-}" || ! -f "$pdb_query" ]]; then
    echo "[AVISO] Nenhum PDB extracelular encontrado para $amostra em $sample_dom_dir; pulando."
    continue
  fi

  out_dir="$FOLDSEEK_ARCHIVES/$amostra"
  sample_results_dir="$RESULTS_DIR/$amostra"
  mkdir -p "$out_dir" "$sample_results_dir"

  for db_entry in "${DATABASES[@]}"; do
    db_tag="${db_entry%%:*}"
    db_path="${db_entry#*:}"
    tmp_dir="$out_dir/tmp_${db_tag}"
    out_tsv="$out_dir/${amostra}_foldseek_${db_tag}.tsv"

    # Foldseek exige que o diretório temporário não exista antes de iniciar
    rm -rf "$tmp_dir"

    echo "[INFO] Foldseek [$amostra] -> banco=$db_tag | query=$(basename "$pdb_query")"
    "$FOLDSEEK_BIN" easy-search \
      "$pdb_query" \
      "$db_path" \
      "$out_tsv" \
      "$tmp_dir" \
      -e "$EVALUE_CUTOFF" \
      -c "$COV_CUTOFF" \
      --cov-mode "$COV_MODE" \
      --max-seqs "$MAX_SEQS" \
      --threads "$THREADS" \
      --format-output "$FORMAT_COLS"

    rm -rf "$tmp_dir"
    echo "[OK] Salvo: $out_tsv ($(wc -l < "$out_tsv") linhas)"

    if [[ "$db_tag" == "swissprot" && -f "$ANNOTATE_PY" ]]; then
      out_annot="$out_dir/${amostra}_foldseek_${db_tag}_annotated.tsv"
      python3 "$ANNOTATE_PY" "$out_tsv" -o "$out_annot"

      if [[ "$ONLY_HUMAN" == "1" ]]; then
        final_human_tsv="$sample_results_dir/${amostra}_foldseek_${db_tag}_homo_sapiens.tsv"
        filter_human_tsv "$out_annot" "$final_human_tsv"
        echo "[OK] Filtrado Homo sapiens em: $final_human_tsv ($(wc -l < "$final_human_tsv") linhas)"
      fi
    fi
  done
done
