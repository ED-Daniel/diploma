#!/usr/bin/env bash
# Сборка инструментов дифференциального анализа Мини-ГОСТ.
# Если доступен nvcc — diff_smean собирается с CUDA-бэкендом поиска характеристики
# (-DUSE_CUDA), иначе — CPU-версия на pthreads. Результат — в build/build_backend.txt.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
mkdir -p build

CC="${CC:-gcc}"
CFLAGS="-O3 -Wall -Wextra -pthread -Iinclude -Itools"
# -march=native есть не везде (например, на Apple silicon у части тулчейнов)
if echo 'int main(void){return 0;}' | $CC -march=native -x c - -o /dev/null 2>/dev/null; then
    CFLAGS="$CFLAGS -march=native"
fi

echo ">> Сборка compute_diff_char (CPU)"
$CC $CFLAGS -o build/compute_diff_char tools/compute_diff_char.c -lm

BACKEND="cpu"
if command -v nvcc >/dev/null 2>&1; then
    echo ">> Обнаружен nvcc — сборка diff_smean с CUDA-бэкендом"
    if nvcc -O3 -DUSE_CUDA -Iinclude -Itools \
            -Xcompiler "-O3 -march=native -pthread" \
            tools/diff_smean.c tools/diff_char_cuda.cu \
            -o build/diff_smean -lm; then
        BACKEND="cuda"
    else
        echo ">> CUDA-сборка не удалась, откат на CPU"
        $CC $CFLAGS -o build/diff_smean tools/diff_smean.c -lm
        BACKEND="cpu_fallback"
    fi
else
    echo ">> nvcc не найден — сборка diff_smean на CPU"
    $CC $CFLAGS -o build/diff_smean tools/diff_smean.c -lm
fi

echo "build_backend=$BACKEND" | tee build/build_backend.txt
echo ">> Готово. Бинарники в build/"
