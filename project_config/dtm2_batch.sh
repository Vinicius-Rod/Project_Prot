#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
PATH_CONFIG="$SCRIPT_DIR/path_config.py"

# Lê INPUT_DIR e OUTPUT_ROOT a partir de project_config/path_config.py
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
dtm_out = Path(
    getattr(cfg, "DEEPTMHMM_ARCHIVES", project_root / "deeptmhmm_archives")
)

if not prot_dir.is_absolute():
    prot_dir = (project_root / prot_dir).resolve()
if not dtm_out.is_absolute():
    dtm_out = (project_root / dtm_out).resolve()

print(f"INPUT_DIR={shlex.quote(str(prot_dir))}")
print(f"OUTPUT_ROOT={shlex.quote(str(dtm_out))}")
EOF
)"

mkdir -p "$OUTPUT_ROOT"

shopt -s nullglob
fasta_files=("$INPUT_DIR"/*.fasta "$INPUT_DIR"/*/*.fasta)

if [ ${#fasta_files[@]} -eq 0 ]; then
    echo "Nenhum arquivo .fasta encontrado em: $INPUT_DIR"
    exit 0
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
