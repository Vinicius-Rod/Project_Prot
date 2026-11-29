#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# RUN PIPELINE (1/6 a 6/6)
# 1. Download PDB e FASTA
# 2. SignalP 6.0
# 3. DeepTMHMM (dtm2_batch.sh)
# 4. Recorte de domínio extracelular com PyMOL (select_domain.sh)
# 5. Busca estrutural em lote com Foldseek (run_foldseek.sh)
# 6. Anotação dos resultados Swiss-Prot em results/ (annotate_all_swissprot.py)
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

SIGNALP_ENV_BIN="${SIGNALP_ENV_BIN:-$HOME/miniconda3/envs/signalp6/bin}"
DTM2_ENV_BIN="${DTM2_ENV_BIN:-$HOME/miniconda3/envs/dtm2_env/bin}"

export SIGNALP_BIN="${SIGNALP_BIN:-$SIGNALP_ENV_BIN/signalp6}"
export DTM2_BIN="${DTM2_BIN:-$DTM2_ENV_BIN/dtm2}"
export DTM2_ENV_BIN

for bin_dir in "$DTM2_ENV_BIN" "$SIGNALP_ENV_BIN"; do
  if [[ -d "$bin_dir" ]]; then
    export PATH="$bin_dir:$PATH"
  fi
done

DOWNLOAD_PY="$SCRIPT_DIR/download_pdb-fasta.py"
SIGNALP_SH="$SCRIPT_DIR/singnalp_run.sh"
DTM2_SH="$SCRIPT_DIR/dtm2_batch.sh"
SELECT_DOMAIN_SH="$SCRIPT_DIR/select_domain.sh"
FOLDSEEK_SH="$SCRIPT_DIR/run_foldseek.sh"
ANNOTATE_SWISSPROT_PY="$SCRIPT_DIR/annotate_all_swissprot.py"

for script in \
  "$DOWNLOAD_PY" \
  "$SIGNALP_SH" \
  "$DTM2_SH" \
  "$SELECT_DOMAIN_SH" \
  "$FOLDSEEK_SH" \
  "$ANNOTATE_SWISSPROT_PY"; do
  if [[ ! -f "$script" ]]; then
    echo "Erro: script não encontrado em $script" >&2
    exit 1
  fi
done

echo "=== [1/6] Baixando arquivos PDB e FASTA ==="
python3 "$DOWNLOAD_PY"

echo ""
echo "=== [2/6] Executando SignalP 6.0 ==="
bash "$SIGNALP_SH"

echo ""
echo "=== [3/6] Executando DeepTMHMM (dtm2_batch.sh) ==="
bash "$DTM2_SH"

echo ""
echo "=== [4/6] Recortando domínio extracelular com PyMOL (select_domain.sh) ==="
if [[ $# -gt 0 ]]; then
  bash "$SELECT_DOMAIN_SH" "$@"
else
  bash "$SELECT_DOMAIN_SH"
fi

echo ""
echo "=== [5/6] Executando busca estrutural com Foldseek (run_foldseek.sh) ==="
if [[ $# -gt 0 ]]; then
  bash "$FOLDSEEK_SH" "$@"
else
  bash "$FOLDSEEK_SH"
fi

echo ""
echo "=== [6/6] Anotando resultados Swiss-Prot em results/ (annotate_all_swissprot.py) ==="
python3 "$ANNOTATE_SWISSPROT_PY"

echo ""
echo "Pipeline concluído com sucesso (etapas 1/6 a 6/6)."
