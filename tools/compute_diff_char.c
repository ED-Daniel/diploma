/*
 * compute_diff_char.c — поиск наилучшей дифференциальной характеристики (Δin -> Δout)
 * для усечённого (по умолчанию 10-раундового) отображения Мини-ГОСТ.
 *
 * Для фиксированного ключа строится таблица префикса pi[x] = prefix_rounds(x).
 * Затем для каждой ненулевой входной разности a перебираются все x, считается
 * гистограмма выходных разностей d = pi[x] ^ pi[x ^ a] и берётся максимум.
 * Наилучшая характеристика: (a, b) с максимальным числом совпадений count,
 * вероятность p = count / 65536. Это дифференциальный аналог линейного δπ.
 *
 * Сложность: O(2^16 * 2^16). Многопоточность — по диапазонам a.
 *
 * Сборка: gcc -O3 -march=native -pthread -Iinclude -o build/compute_diff_char \
 *             tools/compute_diff_char.c
 */
#define _POSIX_C_SOURCE 200809L
#define _DARWIN_C_SOURCE 1   /* macOS: _SC_NPROCESSORS_ONLN прячется под _POSIX_C_SOURCE */
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#include "minigost_core.h"

#define DOMAIN 65536

static uint16_t PI_LUT[DOMAIN];  /* pi[x] — усечённое шифрование блока x */

typedef struct {
    int a_start, a_end;      /* диапазон входных разностей [a_start, a_end) */
    uint32_t best_count;     /* лучший счётчик в диапазоне                 */
    uint16_t best_a, best_b; /* и соответствующая пара разностей          */
    uint64_t sum_max;        /* сумма максимумов по всем a (для статистики) */
} Worker;

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
}

/* Канонический выбор лучшей пары при равенстве count:
 * меньший b, затем меньший a — детерминированно и воспроизводимо. */
static int better(uint32_t c, uint16_t a, uint16_t b,
                  uint32_t bc, uint16_t ba, uint16_t bb) {
    if (c != bc) return c > bc;
    if (b != bb) return b < bb;
    return a < ba;
}

static void *worker_fn(void *arg) {
    Worker *w = (Worker *)arg;
    uint32_t *hist = (uint32_t *)malloc(DOMAIN * sizeof(uint32_t));
    if (!hist) { fprintf(stderr, "нет памяти под гистограмму\n"); return NULL; }

    w->best_count = 0;
    w->best_a = w->best_b = 0;
    w->sum_max = 0;

    for (int a = w->a_start; a < w->a_end; a++) {
        memset(hist, 0, DOMAIN * sizeof(uint32_t));
        uint32_t local_max = 0;
        uint16_t local_b = 0;
        for (int x = 0; x < DOMAIN; x++) {
            uint16_t d = (uint16_t)(PI_LUT[x] ^ PI_LUT[x ^ a]);
            uint32_t c = ++hist[d];
            if (c > local_max || (c == local_max && d < local_b)) {
                local_max = c;
                local_b = d;
            }
        }
        w->sum_max += local_max;
        if (better(local_max, (uint16_t)a, local_b,
                   w->best_count, w->best_a, w->best_b)) {
            w->best_count = local_max;
            w->best_a = (uint16_t)a;
            w->best_b = local_b;
        }
    }
    free(hist);
    return NULL;
}

static uint32_t default_threads(void) {
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    if (n <= 0) return 4;
    if (n > 64) return 64;
    return (uint32_t)n;
}

int main(int argc, char **argv) {
    uint32_t key = 0xDEADBEEFu;
    int rounds = 10;
    uint32_t threads = default_threads();
    const char *out_path = NULL;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--key") && i + 1 < argc) {
            key = (uint32_t)strtoul(argv[++i], NULL, 0);
        } else if (!strcmp(argv[i], "--rounds") && i + 1 < argc) {
            rounds = atoi(argv[++i]);
        } else if (!strcmp(argv[i], "--threads") && i + 1 < argc) {
            threads = (uint32_t)strtoul(argv[++i], NULL, 0);
        } else if (!strcmp(argv[i], "--out") && i + 1 < argc) {
            out_path = argv[++i];
        } else {
            fprintf(stderr, "Неизвестный аргумент: %s\n", argv[i]);
            fprintf(stderr, "Usage: %s [--key HEX] [--rounds N] [--threads N] [--out FILE]\n", argv[0]);
            return 2;
        }
    }
    if (threads < 1) threads = 1;
    if (rounds < 1 || rounds > 12) { fprintf(stderr, "rounds 1..12\n"); return 2; }

    mg_init();

    uint8_t key_bytes[4];
    mg_split_key(key, key_bytes);
    for (int x = 0; x < DOMAIN; x++) {
        PI_LUT[x] = mg_encrypt_prefix((uint16_t)x, key_bytes, rounds);
    }

    const int a_count = DOMAIN - 1; /* a = 1..65535 */
    if (threads > (uint32_t)a_count) threads = (uint32_t)a_count;

    Worker *workers = (Worker *)calloc(threads, sizeof(Worker));
    pthread_t *tids = (pthread_t *)calloc(threads, sizeof(pthread_t));
    if (!workers || !tids) { fprintf(stderr, "нет памяти\n"); return 1; }

    double t0 = now_sec();
    for (uint32_t t = 0; t < threads; t++) {
        workers[t].a_start = 1 + (int)((uint64_t)t * a_count / threads);
        workers[t].a_end = 1 + (int)((uint64_t)(t + 1) * a_count / threads);
        pthread_create(&tids[t], NULL, worker_fn, &workers[t]);
    }

    uint32_t best_count = 0;
    uint16_t best_a = 0, best_b = 0;
    uint64_t sum_max = 0;
    for (uint32_t t = 0; t < threads; t++) {
        pthread_join(tids[t], NULL);
        sum_max += workers[t].sum_max;
        if (better(workers[t].best_count, workers[t].best_a, workers[t].best_b,
                   best_count, best_a, best_b)) {
            best_count = workers[t].best_count;
            best_a = workers[t].best_a;
            best_b = workers[t].best_b;
        }
    }
    double elapsed = now_sec() - t0;

    double p = (double)best_count / (double)DOMAIN;
    double mean_max = (double)sum_max / (double)a_count;

    printf("=== Дифференциальная характеристика Мини-ГОСТ ===\n");
    printf("Ключ:                 0x%08" PRIX32 "\n", key);
    printf("Раундов (префикс):    %d\n", rounds);
    printf("Потоков:              %" PRIu32 "\n", threads);
    printf("Входная разность  a:  0x%04X\n", best_a);
    printf("Выходная разность b:  0x%04X\n", best_b);
    printf("Число совпадений:     %" PRIu32 " / 65536\n", best_count);
    printf("Вероятность p:        %.10f  (1/%.1f,  2^%.3f)\n",
           p, best_count ? (double)DOMAIN / best_count : 0.0,
           p > 0 ? log2(p) : 0.0);
    printf("Средний максимум по a: %.3f (фон ~1.0 при равномерности разностей)\n",
           mean_max);
    printf("Время поиска:         %.3f сек\n", elapsed);

    if (out_path) {
        FILE *f = fopen(out_path, "w");
        if (f) {
            fprintf(f, "key,rounds,threads,alpha_in,beta_out,count,denominator,probability,log2p,mean_max,elapsed_sec\n");
            fprintf(f, "0x%08" PRIX32 ",%d,%" PRIu32 ",0x%04X,0x%04X,%" PRIu32 ",65536,%.10f,%.4f,%.4f,%.4f\n",
                    key, rounds, threads, best_a, best_b, best_count, p,
                    p > 0 ? log2(p) : 0.0, mean_max, elapsed);
            fclose(f);
            printf("Результат записан в: %s\n", out_path);
        } else {
            fprintf(stderr, "Не удалось открыть %s для записи\n", out_path);
        }
    }
    free(workers);
    free(tids);
    return 0;
}
