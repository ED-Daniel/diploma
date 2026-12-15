/*
 * diff_char_cuda.cu — CUDA-ускоритель поиска дифференциальной характеристики.
 *
 * Реализует интерфейс diff_char_backend.h. Логика ПОЛНОСТЬЮ повторяет CPU-версию
 * find_characteristic() из diff_smean.c:
 *   для каждой входной разности a (1..65535) строится гистограмма выходных
 *   разностей d = pi[x] ^ pi[x^a] по всем x, берётся максимум count и
 *   соответствующая b (при равенстве — наименьшая b); затем максимум по a.
 *
 * Схема на GPU: входные разности обрабатываются пачками по BATCH штук.
 * Для пачки в глобальной памяти держится гистограмма [BATCH][65536] (uint32):
 *   - kernel_hist   — атомарно набивает гистограммы для всех a пачки;
 *   - kernel_reduce — для каждого a находит (max count, argmin b).
 * Хост сводит результаты пачек с тем же каноническим правилом, что и CPU.
 *
 * ВАЖНО: этот файл не удалось выполнить в среде разработки (без GPU).
 * Перед большим прогоном ОБЯЗАТЕЛЬНО сверьте результат с CPU-версией
 * (см. RUNBOOK, раздел «Проверка GPU»): для одного ключа значения
 * a, b, count должны совпасть.
 *
 * Сборка: см. tools/build_diff.sh (собирается nvcc с -DUSE_CUDA).
 */
#include <cstdint>
#include <cstdio>
#include <cstring>

#include <cuda_runtime.h>

#include "diff_char_backend.h"

#define DOMAIN 65536
#define BATCH 128   /* сколько входных разностей a обрабатываем за один проход */

static uint16_t *d_pi = nullptr;       /* таблица префикса на устройстве       */
static uint32_t *d_hist = nullptr;     /* [BATCH][DOMAIN] гистограммы          */
static uint32_t *d_batch_count = nullptr; /* [BATCH] лучший count по каждому a  */
static uint16_t *d_batch_b = nullptr;     /* [BATCH] лучшая b по каждому a      */
static uint32_t *h_batch_count = nullptr;
static uint16_t *h_batch_b = nullptr;
static bool g_ready = false;

static bool ensure_alloc(char *err, int err_len) {
    if (g_ready) return true;
    cudaError_t e;
    if ((e = cudaMalloc(&d_pi, DOMAIN * sizeof(uint16_t))) != cudaSuccess) goto fail;
    if ((e = cudaMalloc(&d_hist, (size_t)BATCH * DOMAIN * sizeof(uint32_t))) != cudaSuccess) goto fail;
    if ((e = cudaMalloc(&d_batch_count, BATCH * sizeof(uint32_t))) != cudaSuccess) goto fail;
    if ((e = cudaMalloc(&d_batch_b, BATCH * sizeof(uint16_t))) != cudaSuccess) goto fail;
    h_batch_count = (uint32_t *)malloc(BATCH * sizeof(uint32_t));
    h_batch_b = (uint16_t *)malloc(BATCH * sizeof(uint16_t));
    if (!h_batch_count || !h_batch_b) { if (err) snprintf(err, err_len, "host malloc failed"); return false; }
    g_ready = true;
    return true;
fail:
    if (err) snprintf(err, err_len, "cudaMalloc: %s", cudaGetErrorString(e));
    return false;
}

/* Атомарно набить гистограммы для пачки входных разностей [a0, a0+batch_n). */
__global__ void kernel_hist(const uint16_t *pi, uint32_t *hist,
                            uint32_t a0, uint32_t batch_n) {
    uint64_t total = (uint64_t)batch_n * DOMAIN;
    for (uint64_t tid = blockIdx.x * (uint64_t)blockDim.x + threadIdx.x;
         tid < total; tid += (uint64_t)gridDim.x * blockDim.x) {
        uint32_t local_a = (uint32_t)(tid >> 16);      /* tid / 65536 */
        uint32_t x = (uint32_t)(tid & 0xFFFF);         /* tid % 65536 */
        uint32_t a = a0 + local_a;
        uint16_t d = (uint16_t)(pi[x] ^ pi[x ^ a]);
        atomicAdd(&hist[(size_t)local_a * DOMAIN + d], 1u);
    }
}

/* Для каждого a пачки найти (max count, argmin b). Один блок на один a. */
__global__ void kernel_reduce(const uint32_t *hist, uint32_t batch_n,
                              uint32_t *out_count, uint16_t *out_b) {
    uint32_t local_a = blockIdx.x;
    if (local_a >= batch_n) return;
    const uint32_t *h = hist + (size_t)local_a * DOMAIN;

    __shared__ uint32_t s_count[256];
    __shared__ uint32_t s_b[256];
    uint32_t best_c = 0, best_b = 0xFFFFFFFFu;
    for (uint32_t b = threadIdx.x; b < DOMAIN; b += blockDim.x) {
        uint32_t c = h[b];
        if (c > best_c || (c == best_c && b < best_b)) { best_c = c; best_b = b; }
    }
    s_count[threadIdx.x] = best_c;
    s_b[threadIdx.x] = best_b;
    __syncthreads();
    for (uint32_t stride = blockDim.x / 2; stride > 0; stride >>= 1) {
        if (threadIdx.x < stride) {
            uint32_t c2 = s_count[threadIdx.x + stride];
            uint32_t b2 = s_b[threadIdx.x + stride];
            uint32_t c1 = s_count[threadIdx.x];
            uint32_t b1 = s_b[threadIdx.x];
            if (c2 > c1 || (c2 == c1 && b2 < b1)) { s_count[threadIdx.x] = c2; s_b[threadIdx.x] = b2; }
        }
        __syncthreads();
    }
    if (threadIdx.x == 0) { out_count[local_a] = s_count[0]; out_b[local_a] = (uint16_t)s_b[0]; }
}

extern "C" int diff_char_gpu_available(char *status, int status_len) {
    int dev = 0;
    cudaError_t e = cudaGetDevice(&dev);
    if (e != cudaSuccess) { if (status) snprintf(status, status_len, "cudaGetDevice: %s", cudaGetErrorString(e)); return 0; }
    cudaDeviceProp prop;
    if (cudaGetDeviceProperties(&prop, dev) != cudaSuccess) { if (status) snprintf(status, status_len, "no device properties"); return 0; }
    if (status) snprintf(status, status_len, "CUDA device %d: %s", dev, prop.name);
    return 1;
}

/* Каноническое сравнение как в CPU: больше count; при равенстве меньше b, меньше a. */
static int better(uint32_t c, uint16_t a, uint16_t b, uint32_t bc, uint16_t ba, uint16_t bb) {
    if (c != bc) return c > bc;
    if (b != bb) return b < bb;
    return a < ba;
}

extern "C" int diff_char_gpu(const uint16_t *pi_lut,
                             uint16_t *out_a, uint16_t *out_b, uint32_t *out_count,
                             char *err, int err_len) {
    if (!ensure_alloc(err, err_len)) return -1;
    cudaError_t e;
    if ((e = cudaMemcpy(d_pi, pi_lut, DOMAIN * sizeof(uint16_t), cudaMemcpyHostToDevice)) != cudaSuccess) {
        if (err) snprintf(err, err_len, "H2D pi: %s", cudaGetErrorString(e)); return -1;
    }

    uint32_t best_count = 0; uint16_t best_a = 0, best_b = 0;
    const int threads = 256;
    const int blocks = 4096;

    for (uint32_t a0 = 1; a0 < DOMAIN; a0 += BATCH) {
        uint32_t batch_n = (a0 + BATCH <= DOMAIN) ? BATCH : (DOMAIN - a0);
        cudaMemset(d_hist, 0, (size_t)batch_n * DOMAIN * sizeof(uint32_t));
        kernel_hist<<<blocks, threads>>>(d_pi, d_hist, a0, batch_n);
        kernel_reduce<<<batch_n, 256>>>(d_hist, batch_n, d_batch_count, d_batch_b);
        if ((e = cudaGetLastError()) != cudaSuccess) { if (err) snprintf(err, err_len, "kernel: %s", cudaGetErrorString(e)); return -1; }
        if ((e = cudaMemcpy(h_batch_count, d_batch_count, batch_n * sizeof(uint32_t), cudaMemcpyDeviceToHost)) != cudaSuccess) {
            if (err) snprintf(err, err_len, "D2H count: %s", cudaGetErrorString(e)); return -1;
        }
        if ((e = cudaMemcpy(h_batch_b, d_batch_b, batch_n * sizeof(uint16_t), cudaMemcpyDeviceToHost)) != cudaSuccess) {
            if (err) snprintf(err, err_len, "D2H b: %s", cudaGetErrorString(e)); return -1;
        }
        for (uint32_t i = 0; i < batch_n; i++) {
            uint16_t a = (uint16_t)(a0 + i);
            if (better(h_batch_count[i], a, h_batch_b[i], best_count, best_a, best_b)) {
                best_count = h_batch_count[i]; best_a = a; best_b = h_batch_b[i];
            }
        }
    }

    *out_a = best_a; *out_b = best_b; *out_count = best_count;
    return 0;
}
