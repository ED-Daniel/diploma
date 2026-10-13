#!/usr/bin/env bash
# run_smean.sh — полный прогон измерения S_ср дифференциального метода.
#
#   1. сборка (CPU или CUDA);
#   2. сверка шифра с эталоном;
#   3. контрольный ключ 0xDEADBEEF: C-код против независимого numpy-пересчёта;
#   4. основной прогон по N случайным ключам (все три объёма материала за проход);
#   5. агрегирование (S_ср по ключам).
#
# Прогон переживает прерывание: повторный запуск с тем же --run-dir и --resume
# продолжит с места остановки.
#
# Примеры:
#   bash run_smean.sh --count 1000 --threads 10
#   bash run_smean.sh --count 100000 --threads 16 --backend cuda --run-dir results/smean_100k
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

COUNT=1000
THREADS="$( (nproc 2>/dev/null) || sysctl -n hw.ncpu 2>/dev/null || echo 4)"
SEED=1
BACKEND="cpu"
RUN_DIR="results/smean/run_$(date +%Y%m%d_%H%M%S)"
RESUME=""
# Python для проверок: явный $PYTHON → локальный .venv (если есть numpy) → python3
if [ -n "${PYTHON:-}" ]; then :
elif [ -x "$ROOT/.venv/bin/python" ]; then PYTHON="$ROOT/.venv/bin/python"
else PYTHON=python3
fi

while [ $# -gt 0 ]; do
    case "$1" in
        --count) COUNT="$2"; shift 2;;
        --threads) THREADS="$2"; shift 2;;
        --seed) SEED="$2"; shift 2;;
        --backend) BACKEND="$2"; shift 2;;
        --run-dir) RUN_DIR="$2"; shift 2;;
        --resume) RESUME="--resume"; shift;;
        *) echo "Неизвестный аргумент: $1"; exit 2;;
    esac
done

mkdir -p "$RUN_DIR"
echo "count=$COUNT threads=$THREADS seed=$SEED backend=$BACKEND" | tee "$RUN_DIR/suite_config.txt"

echo "== [1/5] Сборка =="
bash tools/build_diff.sh
cp -f build/build_backend.txt "$RUN_DIR/build_backend.txt" 2>/dev/null || true

echo "== [2/5] Шифр совпадает с эталоном =="
"$PYTHON" scripts/validate_cipher.py | tee "$RUN_DIR/validate_cipher.txt"

echo "== [3/5] Контрольный ключ 0xDEADBEEF: C против numpy =="
REF="$RUN_DIR/reference"; mkdir -p "$REF"
./build/diff_smean --fixed-key 0xDEADBEEF --threads "$THREADS" --backend "$BACKEND" \
    --series-label reference --output-dir "$REF" | tee "$REF/run.log"
REF_ROW="$(tail -n1 "$REF/summary.csv")"
REF_A="$(echo "$REF_ROW" | cut -d, -f5)"
REF_B="$(echo "$REF_ROW" | cut -d, -f6)"
"$PYTHON" verify_smean.py --key 0xDEADBEEF --a "$REF_A" --b "$REF_B" \
    | tee "$REF/verify_numpy.txt"
# FALSE_SUM_FULL из C должен совпасть с суммой из numpy-проверки
C_SUM="$(echo "$REF_ROW" | cut -d, -f23)"
PY_SUM="$(grep -o 'S_ср = [0-9]*' "$REF/verify_numpy.txt" | head -1 | awk '{print $3}')"
if [ "$C_SUM" = "$PY_SUM" ]; then
    echo "   OK: FALSE_SUM_FULL совпал (C=$C_SUM, numpy=$PY_SUM)"
else
    echo "   ВНИМАНИЕ: FALSE_SUM_FULL расходится (C=$C_SUM, numpy=$PY_SUM)" >&2
    exit 1
fi

echo "== [4/5] Основной прогон: $COUNT ключей =="
MAIN="$RUN_DIR/main"; mkdir -p "$MAIN"
./build/diff_smean --count "$COUNT" --seed "$SEED" --threads "$THREADS" \
    --backend "$BACKEND" --series-label "main_${COUNT}" $RESUME \
    --output-dir "$MAIN" 2>&1 | tee -a "$MAIN/run.log"

echo "== [5/5] Агрегирование =="
"$PYTHON" tools/summarize_smean.py "$MAIN"

echo "Готово. Каталог: $RUN_DIR"
echo "Отчёт: $MAIN/aggregate_report.md"
