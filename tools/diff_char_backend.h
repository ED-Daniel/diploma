/*
 * diff_char_backend.h — интерфейс GPU-ускорителя поиска дифференциальной
 * характеристики. CPU-версия всегда доступна в diff_smean.c;
 * этот интерфейс реализуется CUDA-файлом diff_char_cuda.cu и используется,
 * только если бинарник собран с -DUSE_CUDA и на машине доступна GPU.
 *
 * Обе функции работают с уже построенной на CPU таблицей префикса
 *   pi_lut[x] = prefix_10(x)  (65536 значений uint16),
 * т.е. GPU выполняет только тяжёлый перебор O(2^16 * 2^16), а не шифрование.
 */
#ifndef DIFF_CHAR_BACKEND_H
#define DIFF_CHAR_BACKEND_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Возвращает 1, если найдена работоспособная CUDA-GPU, иначе 0.
 * В status пишется человекочитаемое описание устройства/ошибки. */
int diff_char_gpu_available(char *status, int status_len);

/* Ищет наилучшую характеристику (a -> b) c максимальным count.
 * Возврат 0 при успехе, -1 при ошибке (текст в err). */
int diff_char_gpu(const uint16_t *pi_lut,
                  uint16_t *out_a, uint16_t *out_b, uint32_t *out_count,
                  char *err, int err_len);

#ifdef __cplusplus
}
#endif

#endif /* DIFF_CHAR_BACKEND_H */
