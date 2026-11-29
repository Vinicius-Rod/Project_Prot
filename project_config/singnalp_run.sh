#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
PATH_CONFIG="$SCRIPT_DIR/path_config.py"

# Lê PASTA_FASTA e BASE_SAIDA a partir de project_config/path_config.py
eval "$(
  python3 - "$PATH_CONFIG" "$PROJECT_ROOT" << 'EOF'
import importlib.util
from pathlib import Path
import shlex
import sys

cfg_path = Path(sys.argv[1])
project_root = Path(sys.argv[2])

spec = importlib.util.spec_from_file_location("path_config", cfg_path)
cfg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cfg)

prot_dir = Path(getattr(cfg, "PROT_ARCHIVES", project_root / "prot_archives"))
sigp_out = Path(
    getattr(cfg, "SIGNALP_OUTPUT", project_root / "signalp_archives" / "signalp6_output")
)

if not prot_dir.is_absolute():
    prot_dir = (project_root / prot_dir).resolve()
if not sigp_out.is_absolute():
    sigp_out = (project_root / sigp_out).resolve()

print(f"PASTA_FASTA={shlex.quote(str(prot_dir))}")
print(f"BASE_SAIDA={shlex.quote(str(sigp_out))}")
EOF
)"

SIGNALP_BIN="${SIGNALP_BIN:-$HOME/miniconda3/envs/signalp6/bin/signalp6}"

# Usa signalp6 do PATH se o binário do ambiente não existir no caminho padrão
if [[ ! -x "$SIGNALP_BIN" ]]; then
  SIGNALP_BIN="signalp6"
fi

shopt -s nullglob
arquivos_fasta=("$PASTA_FASTA"/*.fasta "$PASTA_FASTA"/*/*.fasta)

if [[ ${#arquivos_fasta[@]} -eq 0 ]]; then
  echo "Nenhum arquivo .fasta encontrado em: $PASTA_FASTA"
  exit 1
fi

for fasta in "${arquivos_fasta[@]}"; do
  nome_arquivo="$(basename "$fasta")"
  prot="${nome_arquivo%.fasta}"

  pasta_prot="$BASE_SAIDA/$prot"
  pasta_temp="$pasta_prot/.tmp_signalp"

  rm -rf "$pasta_temp"
  mkdir -p "$pasta_prot" "$pasta_temp"

  echo "=== Processando $prot ($nome_arquivo) ==="
  "$SIGNALP_BIN" \
    --fastafile "$fasta" \
    --output_dir "$pasta_temp" \
    --organism other \
    --format txt \
    --mode fast

  # Move e renomeia todos os arquivos e subpastas gerados adicionando "<prot>_" na frente
  for item in "$pasta_temp"/* "$pasta_temp"/.*; do
    base_item="$(basename "$item")"
    if [[ "$base_item" == "." || "$base_item" == ".." || ! -e "$item" ]]; then
      continue
    fi

    if [[ "$base_item" == "${prot}_"* ]]; then
      novo_nome="$base_item"
    else
      novo_nome="${prot}_${base_item}"
    fi

    mv "$item" "$pasta_prot/$novo_nome"
  done

  rmdir "$pasta_temp"
  echo "Resultados salvos em: $pasta_prot"
done
