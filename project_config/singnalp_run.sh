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

# Lê PASTA_FASTA, BASE_SAIDA e PROTEINS_LIST_FILE a partir de path_config.py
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
sigp_out = Path(
    getattr(cfg, "SIGNALP_OUTPUT", project_root / "signalp_archives" / "signalp6_output")
)
lista_padrao = Path(
    getattr(cfg, "PROTEINS_LIST_FILE", script_dir / "proteins_list.txt")
)

for p_var in ("prot_dir", "sigp_out", "lista_padrao"):
    val = locals()[p_var]
    if not val.is_absolute():
        locals()[p_var] = (project_root / val).resolve()

print(f"PASTA_FASTA={shlex.quote(str(locals()['prot_dir']))}")
print(f"BASE_SAIDA={shlex.quote(str(locals()['sigp_out']))}")
print(f"LISTA_PADRAO={shlex.quote(str(locals()['lista_padrao']))}")
EOF
)"

# Resolve lista de alvos alvo (se --arquivo ou argumentos forem passados, filtra estritamente por eles)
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

SIGNALP_BIN="${SIGNALP_BIN:-$HOME/miniconda3/envs/signalp6/bin/signalp6}"

# Usa signalp6 do PATH se o binário do ambiente não existir no caminho padrão
if [[ ! -x "$SIGNALP_BIN" ]]; then
  SIGNALP_BIN="signalp6"
fi

shopt -s nullglob
candidatos_fasta=("$PASTA_FASTA"/*.fasta "$PASTA_FASTA"/*/*.fasta)
arquivos_fasta=()

if [[ "$FILTRO_ATIVO" -eq 1 && ${#ALVOS_FILTRO[@]} -gt 0 ]]; then
  for fasta in "${candidatos_fasta[@]}"; do
    base_sem_ext="$(basename "${fasta%.fasta}")"
    base_upper="${base_sem_ext^^}"
    for alvo in "${ALVOS_FILTRO[@]}"; do
      if [[ "$base_upper" == "$alvo" || "$base_upper" == *"_${alvo}" || "$base_upper" == "${alvo}_"* ]]; then
        arquivos_fasta+=("$fasta")
        break
      fi
    done
  done
else
  arquivos_fasta=("${candidatos_fasta[@]}")
fi

if [[ ${#arquivos_fasta[@]} -eq 0 ]]; then
  if [[ "$FILTRO_ATIVO" -eq 1 ]]; then
    echo "Nenhum arquivo .fasta correspondente aos alvos (${ALVOS_FILTRO[*]:-nenhum}) encontrado em: $PASTA_FASTA" >&2
  else
    echo "Nenhum arquivo .fasta encontrado em: $PASTA_FASTA" >&2
  fi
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
