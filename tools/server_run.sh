#!/usr/bin/env bash
# server_run.sh — серверный вход для тяжёлого прогона (Linux + NVIDIA GPU).
# По умолчанию CUDA-бэкенд и 16 потоков. Итоговый прогон ВКР:
#   bash tools/server_run.sh --count 100000 --threads 16
# Прервался — перезапустить с тем же --run-dir и --resume:
#   bash tools/server_run.sh --count 100000 --run-dir results/smean_100k --resume
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

COUNT=1000
THREADS=16
BACKEND=cuda
RUN_DIR=""
RESUME=""

while [ $# -gt 0 ]; do
    case "$1" in
        --count) COUNT="$2"; shift 2;;
        --threads) THREADS="$2"; shift 2;;
        --backend) BACKEND="$2"; shift 2;;
        --run-dir) RUN_DIR="$2"; shift 2;;
        --resume) RESUME="--resume"; shift;;
        *) echo "Неизвестный аргумент: $1"; exit 2;;
    esac
done

echo ">> nvidia-smi:"; nvidia-smi -L 2>/dev/null || echo "  (nvidia-smi недоступна)"

ARGS=(--count "$COUNT" --threads "$THREADS" --backend "$BACKEND")
[ -n "$RUN_DIR" ] && ARGS+=(--run-dir "$RUN_DIR")
[ -n "$RESUME" ] && ARGS+=(--resume)
bash run_smean.sh "${ARGS[@]}"
