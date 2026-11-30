#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
PATH_CONFIG="$SCRIPT_DIR/path_config.py"

ARQUIVO_LISTA=""
ALVOS_CLI=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --arquivo)
      ARQUIVO_LISTA="${2:-}"
      shift 2
      ;;
    --arquivo=*)
      ARQUIVO_LISTA="${1#*=}"
      shift
      ;;
    *)
      ALVOS_CLI+=("$1")
      shift
      ;;
  esac
done

# Lê INPUT_DIR, OUTPUT_ROOT e PROTEINS_LIST_FILE a partir de path_config.py
eval "$(
  python3 - "$PATH_CONFIG" "$PROJECT_ROOT" "$SCRIPT_DIR" << 'EOF'
import importlib.util
from pathlib import Path
import shlex
import sys

cfg_path = Path(sys.argv[1])
project_root = Path(sys.argv[2])
script_dir = Path(sys.argv[3])

spec = importlib.util.spec_from_file_location("path_config", cfg_path)
cfg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cfg)

prot_dir = Path(getattr(cfg, "PROT_ARCHIVES", project_root / "prot_archives"))
dtm_out = Path(
    getattr(cfg, "DEEPTMHMM_ARCHIVES", project_root / "deeptmhmm_archives")
)
lista_padrao = Path(
    getattr(cfg, "PROTEINS_LIST_FILE", script_dir / "proteins_list.txt")
)

for p_var in ("prot_dir", "dtm_out", "lista_padrao"):
    val = locals()[p_var]
    if not val.is_absolute():
        locals()[p_var] = (project_root / val).resolve()

print(f"INPUT_DIR={shlex.quote(str(locals()['prot_dir']))}")
print(f"OUTPUT_ROOT={shlex.quote(str(locals()['dtm_out']))}")
print(f"LISTA_PADRAO={shlex.quote(str(locals()['lista_padrao']))}")
EOF
)"

FILTRO_ATIVO=0
ALVOS_FILTRO=()

if [[ -n "$ARQUIVO_LISTA" ]]; then
  FILTRO_ATIVO=1
  if [[ "$ARQUIVO_LISTA" != /* ]]; then
    ARQUIVO_LISTA="$PROJECT_ROOT/$ARQUIVO_LISTA"
  fi
  if [[ -f "$ARQUIVO_LISTA" ]]; then
    mapfile -t ALVOS_FILTRO < <(
      python3 - "$ARQUIVO_LISTA" << 'EOF'
import re, sys
from pathlib import Path

texto = Path(sys.argv[1]).read_text(encoding="utf-8")
vistos = set()
for linha in texto.splitlines():
    limpa = linha.split("#", 1)[0].strip()
    if not limpa:
        continue
    for tok in re.split(r"[\s,;]+", limpa):
        t = tok.strip().upper()
        if t and t not in vistos:
            vistos.add(t)
            print(t)
EOF
    )
  fi
elif [[ ${#ALVOS_CLI[@]} -gt 0 ]]; then
  FILTRO_ATIVO=1
  mapfile -t ALVOS_FILTRO < <(
    python3 - "${ALVOS_CLI[@]}" << 'EOF'
import re, sys

vistos = set()
for arg in sys.argv[1:]:
    for tok in re.split(r"[\s,;]+", arg.strip()):
        t = tok.strip().upper()
        if t and t not in vistos:
            vistos.add(t)
            print(t)
EOF
  )
elif [[ -f "$LISTA_PADRAO" ]]; then
  FILTRO_ATIVO=1
  mapfile -t ALVOS_FILTRO < <(
    python3 - "$LISTA_PADRAO" << 'EOF'
import re, sys
from pathlib import Path

texto = Path(sys.argv[1]).read_text(encoding="utf-8")
vistos = set()
for linha in texto.splitlines():
    limpa = linha.split("#", 1)[0].strip()
    if not limpa:
        continue
    for tok in re.split(r"[\s,;]+", limpa):
        t = tok.strip().upper()
        if t and t not in vistos:
            vistos.add(t)
            print(t)
EOF
  )
fi

mkdir -p "$OUTPUT_ROOT"

shopt -s nullglob
candidatos_fasta=("$INPUT_DIR"/*.fasta "$INPUT_DIR"/*/*.fasta)
fasta_files=()

if [[ "$FILTRO_ATIVO" -eq 1 && ${#ALVOS_FILTRO[@]} -gt 0 ]]; then
  for fasta_path in "${candidatos_fasta[@]}"; do
    base_sem_ext="$(basename "${fasta_path%.fasta}")"
    base_upper="${base_sem_ext^^}"
    for alvo in "${ALVOS_FILTRO[@]}"; do
      if [[ "$base_upper" == "$alvo" || "$base_upper" == *"_${alvo}" || "$base_upper" == "${alvo}_"* ]]; then
        fasta_files+=("$fasta_path")
        break
      fi
    done
  done
else
  fasta_files=("${candidatos_fasta[@]}")
fi

if [[ ${#fasta_files[@]} -eq 0 ]]; then
  if [[ "$FILTRO_ATIVO" -eq 1 ]]; then
    echo "Nenhum arquivo .fasta correspondente aos alvos (${ALVOS_FILTRO[*]:-nenhum}) encontrado em: $INPUT_DIR" >&2
    exit 1
  else
    echo "Nenhum arquivo .fasta encontrado em: $INPUT_DIR"
    exit 0
  fi
fi

for fasta_path in "${fasta_files[@]}"; do
  filename="$(basename "$fasta_path")"
  sample_name="${filename%.fasta}"
  sample_out_dir="$OUTPUT_ROOT/$sample_name"

  mkdir -p "$sample_out_dir"
  echo "Processando: $filename -> $sample_out_dir"

  dtm2 "$fasta_path" "$sample_out_dir"

  for out_file in "$sample_out_dir"/*; do
    [ -e "$out_file" ] || continue
    out_name="$(basename "$out_file")"

    # Evita renomear duas vezes caso o arquivo já tenha o prefixo
    if [[ "$out_name" != "${sample_name}_"* ]]; then
      mv "$out_file" "$sample_out_dir/${sample_name}_${out_name}"
    fi
  done
done

echo "Concluído."
