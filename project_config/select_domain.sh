#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# SELECT DOMAIN
# Recorte de regioes extracelulares com PyMOL
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

SELECT_PY="$SCRIPT_DIR/select_domain.py"
CONFIG_PY="$SCRIPT_DIR/path_config.py"
OUTPUT_DIR="$PROJECT_ROOT/select_domain"

# ------------------------------------------------------------
# 1. VALIDAR ARQUIVOS
# ------------------------------------------------------------

if [[ ! -f "$SELECT_PY" ]]; then
    echo "[ERRO] select_domain.py nao encontrado." >&2
    exit 1
fi

if [[ ! -f "$CONFIG_PY" ]]; then
    echo "[ERRO] path_config.py nao encontrado." >&2
    exit 1
fi

# ------------------------------------------------------------
# 2. LOCALIZAR PYMOL
# ------------------------------------------------------------

PYMOL_BIN="${PYMOL_BIN:-}"

if [[ -z "$PYMOL_BIN" ]]; then
    if command -v pymol >/dev/null 2>&1; then
        PYMOL_BIN="$(command -v pymol)"
    else
        for candidate in \
            "$HOME/pymol/pymol" \
            "$HOME/miniconda3/envs"/*/bin/pymol \
            "$HOME/miniconda3/bin/pymol"; do
            if [[ -x "$candidate" ]]; then
                PYMOL_BIN="$candidate"
                break
            fi
        done
    fi
fi

if [[ -z "$PYMOL_BIN" || ! -x "$PYMOL_BIN" ]]; then
    echo "[ERRO] PyMOL nao encontrado." >&2
    exit 1
fi

# ------------------------------------------------------------
# 3. CONFIGURAR AMBIENTE
# ------------------------------------------------------------

export PATH="$(dirname "$PYMOL_BIN"):$PATH"
export PYTHONPATH="$SCRIPT_DIR:$PROJECT_ROOT${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONDONTWRITEBYTECODE=1

export SELECT_DOMAIN_SCRIPT_DIR="$SCRIPT_DIR"
export SELECT_DOMAIN_PROJECT_ROOT="$PROJECT_ROOT"
export SELECT_DOMAIN_TOLERANCIA="${SELECT_DOMAIN_TOLERANCIA:-2}"

unset SELECT_DOMAIN_AMOSTRAS || true
unset SELECT_DOMAIN_ARGS || true

if [[ $# -gt 0 ]]; then
    # Serializa os argumentos recebidos preservando espacos para SELECT_DOMAIN_ARGS
    SELECT_DOMAIN_ARGS="$(
      python3 - "$@" << 'EOF'
import shlex, sys
print(" ".join(shlex.quote(a) for a in sys.argv[1:]))
EOF
    )"
    export SELECT_DOMAIN_ARGS
fi

# ------------------------------------------------------------
# 4. CRIAR DIRETORIO DE SAIDA
# ------------------------------------------------------------

mkdir -p "$OUTPUT_DIR"

# ------------------------------------------------------------
# 5. INFORMACOES
# ------------------------------------------------------------

echo
echo "============================================================"
echo "                 SELECT DOMAIN"
echo "============================================================"
echo "[INFO] Projeto: $PROJECT_ROOT"
echo "[INFO] Script: $SELECT_PY"
echo "[INFO] Configuracao: $CONFIG_PY"
echo "[INFO] PyMOL: $PYMOL_BIN"

if [[ -n "${SELECT_DOMAIN_ARGS:-}" ]]; then
    echo "[INFO] Argumentos/Alvos: $SELECT_DOMAIN_ARGS"
else
    echo "[INFO] Amostras: conforme --arquivo / CLI / proteins_list.txt (fallback: todas)"
fi

echo "[INFO] Tolerancia: $SELECT_DOMAIN_TOLERANCIA"
echo "============================================================"
echo

# ------------------------------------------------------------
# 6. EXECUTAR PYMOL COM CONTROLE DE STATUS VIA ARQUIVO
# ------------------------------------------------------------

TMP_RUN="$(mktemp "${TMPDIR:-/tmp}/select_domain_XXXXXX.py")"
STATUS_FILE="$(mktemp "${TMPDIR:-/tmp}/select_domain_status_XXXXXX")"
echo "1" > "$STATUS_FILE"

trap 'rm -f "$TMP_RUN" "$STATUS_FILE"' EXIT

cat > "$TMP_RUN" <<'PYTHON'
import os
import runpy
import shlex
import sys
import traceback

script = os.environ["SELECT_DOMAIN_TARGET_PY"]
status_file = os.environ["SELECT_DOMAIN_STATUS_FILE"]
raw_args = os.environ.get("SELECT_DOMAIN_ARGS", "").strip()

if raw_args:
    sys.argv = [script] + shlex.split(raw_args)
else:
    sys.argv = [script]

print("[INFO] PyMOL iniciado.", flush=True)
print("[INFO] Executando:", script, flush=True)

try:
    runpy.run_path(script, run_name="__main__")
except BaseException:
    traceback.print_exc()
    with open(status_file, "w", encoding="utf-8") as fh:
        fh.write("1\n")
else:
    with open(status_file, "w", encoding="utf-8") as fh:
        fh.write("0\n")

print("[INFO] Processamento encerrado.", flush=True)
PYTHON

export SELECT_DOMAIN_TARGET_PY="$SELECT_PY"
export SELECT_DOMAIN_STATUS_FILE="$STATUS_FILE"

echo "[INFO] Inicializando PyMOL..."
echo

"$PYMOL_BIN" -cq "$TMP_RUN"

# ------------------------------------------------------------
# 7. VERIFICAR RESULTADO
# ------------------------------------------------------------

STATUS="$(cat "$STATUS_FILE" 2>/dev/null || echo "1")"

echo
echo "============================================================"

if [[ "$STATUS" -eq 0 ]]; then
    echo "[SUCESSO] Processamento Python finalizado."
else
    echo "[ERRO] Processamento Python falhou."
fi

echo "============================================================"

exit "$STATUS"
