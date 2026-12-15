/*
 * diff_smean.c — измерение среднего фона S_ср дифференциального метода на Мини-ГОСТ.
 *
 * Что считается (для каждого случайного истинного ключа K = (K3,K2,K1) ∈ V24):
 *
 *   1. π'  — первые 7 раундов без финальной перестановки, π'' — раунды 8,9 (+T).
 *      Находим наилучший дифференциал префикса:
 *          (A,B) = argmax_{α≠0, β}  P{ π'(x) ⊕ π'(x⊕α) = β },
 *          P_AB  = count(A,B) / 2^16.
 *
 *   2. Берём M пар (x, x⊕A) — канонических, т.е. x < x⊕A (всего их ровно 2^15).
 *      Три вложенных объёма материала:
 *          M1   = ceil( 1/P_AB),
 *          M10  = ceil(10/P_AB),
 *          MFULL= 2^15 (весь материал; даёт точное S_ср без ошибки выборки).
 *      Выборки вложены: первые M1 пар ⊂ первые M10 ⊂ все.
 *
 *   3. Для каждой догадки K' = (K'1,K'2) ∈ V16 снимаем два последних раунда
 *      и считаем, у скольких пар восстановленная разность равна B:
 *          u   = C_lo ⊕ g(K'1, C_hi)            (= R8 = L7)
 *          R7 = C_hi ⊕ g(K'2, u)
 *          правильная пара  <=>  (u0⊕u1) = B_hi  и  (R7_0⊕R7_1) = B_lo
 *      S(K') = счётчик(K') / M.
 *
 *   4. Итоговые величины:
 *          S_ист = S(K1,K2)                        ≈ P_AB      (сигнал)
 *          S_ср  = ( Σ_{K'≠ист} S(K') ) / (2^16-1)             (фон)
 *      По теории S_ср = 2^-16 (случайная 16-битная разность). Гипотеза работы —
 *      что на практике фон заметно выше, потому что B выбрана как САМАЯ вероятная
 *      выходная разность и остаётся «популярной» даже после снятия раундов
 *      неверным ключом. Именно это и измеряется усреднением по многим ключам.
 *
 * Стоимость: поиск (A,B) — O(2^32) на ключ (99%+ времени), подсчёт S — O(2^9·M).
 * Поэтому все три объёма материала считаются за ОДИН поиск характеристики.
 *
 * Сборка: см. tools/build_diff.sh
 */
#define _POSIX_C_SOURCE 200809L
#define _DARWIN_C_SOURCE 1
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#include <sys/file.h>

#include "minigost_core.h"

#ifdef USE_CUDA
#include "diff_char_backend.h"
#endif

#define MG_DOMAIN 65536
#define PAIR_CAP  32768   /* всего канонических пар при фиксированной разности A */
#define N_SERIES  3       /* M1, M10, MFULL */

static const char *SERIES_SUFFIX[N_SERIES] = {"M1", "M10", "FULL"};

/* Активен ли GPU-бэкенд (решается в main по --backend и доступности CUDA). */
#ifdef USE_CUDA
static int g_gpu_active = 0;
#else
static int g_gpu_active __attribute__((unused)) = 0;
#endif

/* ------------------------- вспомогательное ------------------------- */

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
}

static uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

/* Множество уже выданных ключей (открытая адресация): прогон должен состоять из
 * РАЗЛИЧНЫХ ключей. Повторы в 24-битном пространстве пропускаем. */
typedef struct { uint32_t *slot; uint8_t *used; uint32_t mask; } KeySet;

static void keyset_init(KeySet *s, uint32_t n) {
    uint32_t cap = 1024;
    while (cap < n * 2u) cap <<= 1;
    s->slot = (uint32_t *)malloc((size_t)cap * sizeof(uint32_t));
    s->used = (uint8_t *)calloc(cap, 1);
    s->mask = cap - 1;
}

/* 1 — ключ новый и добавлен, 0 — уже встречался. */
static int keyset_add(KeySet *s, uint32_t k) {
    uint32_t i = (k * 2654435761u) & s->mask;
    while (s->used[i]) {
        if (s->slot[i] == k) return 0;
        i = (i + 1) & s->mask;
    }
    s->used[i] = 1; s->slot[i] = k;
    return 1;
}

static uint32_t default_threads(void) {
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    if (n <= 0) return 4;
    if (n > 64) return 64;
    return (uint32_t)n;
}

/* ------------------------- поиск характеристики ------------------------- */

typedef struct {
    const uint16_t *pi;
    int a_start, a_end;
    uint32_t best_count;
    uint16_t best_a, best_b;
} CharWorker;

static int char_better(uint32_t c, uint16_t a, uint16_t b,
                       uint32_t bc, uint16_t ba, uint16_t bb) {
    if (c != bc) return c > bc;
    if (b != bb) return b < bb;
    return a < ba;
}

static void *char_worker(void *arg) {
    CharWorker *w = (CharWorker *)arg;
    uint32_t *hist = (uint32_t *)malloc(MG_DOMAIN * sizeof(uint32_t));
    if (!hist) return NULL;
    w->best_count = 0; w->best_a = 0; w->best_b = 0;
    for (int a = w->a_start; a < w->a_end; a++) {
        memset(hist, 0, MG_DOMAIN * sizeof(uint32_t));
        uint32_t lmax = 0; uint16_t lb = 0;
        for (int x = 0; x < MG_DOMAIN; x++) {
            uint16_t d = (uint16_t)(w->pi[x] ^ w->pi[x ^ a]);
            uint32_t c = ++hist[d];
            if (c > lmax || (c == lmax && d < lb)) { lmax = c; lb = d; }
        }
        if (char_better(lmax, (uint16_t)a, lb, w->best_count, w->best_a, w->best_b)) {
            w->best_count = lmax; w->best_a = (uint16_t)a; w->best_b = lb;
        }
    }
    free(hist);
    return NULL;
}

static void find_characteristic(const uint16_t *pi, uint32_t threads,
                                uint16_t *out_a, uint16_t *out_b, uint32_t *out_count) {
    const int a_count = MG_DOMAIN - 1;
    if (threads < 1) threads = 1;
    if (threads > (uint32_t)a_count) threads = (uint32_t)a_count;
    CharWorker *w = (CharWorker *)calloc(threads, sizeof(CharWorker));
    pthread_t *tid = (pthread_t *)calloc(threads, sizeof(pthread_t));
    for (uint32_t t = 0; t < threads; t++) {
        w[t].pi = pi;
        w[t].a_start = 1 + (int)((uint64_t)t * a_count / threads);
        w[t].a_end = 1 + (int)((uint64_t)(t + 1) * a_count / threads);
        pthread_create(&tid[t], NULL, char_worker, &w[t]);
    }
    uint32_t bc = 0; uint16_t ba = 0, bb = 0;
    for (uint32_t t = 0; t < threads; t++) {
        pthread_join(tid[t], NULL);
        if (char_better(w[t].best_count, w[t].best_a, w[t].best_b, bc, ba, bb)) {
            bc = w[t].best_count; ba = w[t].best_a; bb = w[t].best_b;
        }
    }
    *out_a = ba; *out_b = bb; *out_count = bc;
    free(w); free(tid);
}

/* ------------------------- конфигурация ------------------------- */

typedef struct {
    uint32_t iterations;
    bool use_fixed_key;
    uint32_t fixed_key;
    uint64_t seed;
    uint32_t threads;
    const char *output_dir;
    const char *series_label;
    bool resume;
    const char *backend;         /* "cpu" | "cuda" | "auto" */
} Config;

/* Снимок статистики счётчиков при заданном объёме материала M. */
typedef struct {
    uint32_t m;             /* число использованных пар                      */
    uint32_t true_cnt;      /* счётчик истинного (K1,K2)                     */
    uint64_t false_sum;     /* сумма счётчиков по всем 2^16-1 ложным догадкам */
    uint32_t max_false;     /* максимум счётчика среди ложных догадок        */
    uint32_t true_rank;     /* ранг истинного ключа (1 = лучший)             */
    double   s_mean;        /* S_ср = false_sum / (M * (2^16 - 1))           */
} Snapshot;

/* глобальные буферы, переиспользуемые между итерациями */
static uint16_t PI_LUT[MG_DOMAIN];
static uint16_t PAIR_LEFT[PAIR_CAP];   /* канонические левые элементы пар */
static uint8_t  C0_HI[PAIR_CAP], C0_LO[PAIR_CAP];
static uint8_t  C1_HI[PAIR_CAP], C1_LO[PAIR_CAP];
static uint32_t COUNTER[MG_DOMAIN];

/* Добавить в COUNTER вклад пар с индексами [lo, hi). */
static void accumulate(uint32_t lo, uint32_t hi, uint8_t b_hi, uint8_t b_lo) {
    for (int k1 = 0; k1 < 256; k1++) {
        const uint8_t *gk1 = MG_ROUND_TABLE[k1];
        uint32_t *row = &COUNTER[(uint32_t)k1 << 8];
        for (uint32_t i = lo; i < hi; i++) {
            uint8_t u0 = (uint8_t)(C0_LO[i] ^ gk1[C0_HI[i]]);
            uint8_t u1 = (uint8_t)(C1_LO[i] ^ gk1[C1_HI[i]]);
            if ((uint8_t)(u0 ^ u1) != b_hi) continue;          /* фильтр по k1 */
            uint8_t need = (uint8_t)(b_lo ^ (C0_HI[i] ^ C1_HI[i]));
            for (int k2 = 0; k2 < 256; k2++) {
                uint8_t gd = (uint8_t)(MG_ROUND_TABLE[k2][u0] ^ MG_ROUND_TABLE[k2][u1]);
                if (gd == need) row[k2]++;
            }
        }
    }
}

/* Снять статистику с текущего COUNTER при объёме материала m. */
static void snapshot(Snapshot *s, uint32_t m, uint32_t true_index) {
    s->m = m;
    s->true_cnt = COUNTER[true_index];
    s->false_sum = 0;
    s->max_false = 0;
    s->true_rank = 1;
    for (uint32_t idx = 0; idx < MG_DOMAIN; idx++) {
        if (idx == true_index) continue;
        uint32_t c = COUNTER[idx];
        s->false_sum += c;
        if (c > s->max_false) s->max_false = c;
        if (c > s->true_cnt) s->true_rank++;
    }
    s->s_mean = (double)s->false_sum / ((double)m * (double)(MG_DOMAIN - 1));
}

/* ------------------------- одна итерация ------------------------- */

typedef struct {
    uint32_t key;
    uint8_t true_k1, true_k2;   /* K1 (раунд 9), K2 (раунд 8) */
    uint16_t alpha_in, beta_out;
    uint32_t char_count;
    double p_ab;
    Snapshot ser[N_SERIES];
    double char_time, count_time, total_time;
} IterResult;

static uint32_t pairs_for_factor(double factor, double p_ab) {
    double raw = ceil(factor / p_ab);
    if (raw < 1.0) raw = 1.0;
    if (raw > (double)PAIR_CAP) raw = (double)PAIR_CAP;
    return (uint32_t)raw;
}

static int run_iteration(const Config *cfg, uint32_t iter, uint32_t key32, FILE *summary) {
    IterResult r;
    memset(&r, 0, sizeof(r));
    r.key = key32;
    uint8_t key[3];
    mg_split_key(key32, key);
    r.true_k1 = key[2];  /* K1 — подключ раунда 9 */
    r.true_k2 = key[1];  /* K2 — подключ раунда 8 */

    double t_total = now_sec();

    /* 1. Наилучший дифференциал (A,B) 7-раундового префикса π'. */
    double tc = now_sec();
    for (int x = 0; x < MG_DOMAIN; x++)
        PI_LUT[x] = mg_encrypt_prefix((uint16_t)x, key, 7);
#ifdef USE_CUDA
    if (g_gpu_active) {
        char gerr[256] = {0};
        if (diff_char_gpu(PI_LUT, &r.alpha_in, &r.beta_out, &r.char_count, gerr, sizeof(gerr)) != 0) {
            fprintf(stderr, "GPU-поиск характеристики не удался: %s\n", gerr);
            return -1;
        }
    } else
#endif
    {
        find_characteristic(PI_LUT, cfg->threads, &r.alpha_in, &r.beta_out, &r.char_count);
    }
    r.char_time = now_sec() - tc;
    r.p_ab = (double)r.char_count / (double)MG_DOMAIN;

    uint16_t a = r.alpha_in, b = r.beta_out;
    uint8_t b_hi = (uint8_t)((b >> 8) & 0xFF);
    uint8_t b_lo = (uint8_t)(b & 0xFF);

    /* 2. Канонические пары (x, x^A), x < x^A — ровно 2^15 штук. */
    uint32_t np = 0;
    for (uint32_t x = 0; x < MG_DOMAIN && np < PAIR_CAP; x++) {
        uint16_t y = (uint16_t)(x ^ a);
        if ((uint16_t)x < y) PAIR_LEFT[np++] = (uint16_t)x;
    }
    /* Полное перемешивание: тогда префиксы длины M1 ⊂ M10 ⊂ np — случайные
     * вложенные выборки, и три серии сравнимы на одном ключе. */
    uint64_t rng = cfg->seed ^ ((uint64_t)iter << 32) ^ (uint64_t)key32 ^ 0xA5A5A5A5D00Dull;
    splitmix64(&rng);
    for (uint32_t i = 0; i + 1 < np; i++) {
        uint32_t j = i + (uint32_t)(splitmix64(&rng) % (np - i));
        uint16_t tmp = PAIR_LEFT[i]; PAIR_LEFT[i] = PAIR_LEFT[j]; PAIR_LEFT[j] = tmp;
    }

    /* 3. Шифртексты всех пар. */
    for (uint32_t i = 0; i < np; i++) {
        uint16_t p0 = PAIR_LEFT[i];
        uint16_t p1 = (uint16_t)(p0 ^ a);
        uint16_t c0 = mg_encrypt_full(p0, key);
        uint16_t c1 = mg_encrypt_full(p1, key);
        C0_HI[i] = (uint8_t)(c0 >> 8); C0_LO[i] = (uint8_t)(c0 & 0xFF);
        C1_HI[i] = (uint8_t)(c1 >> 8); C1_LO[i] = (uint8_t)(c1 & 0xFF);
    }

    /* 4. Три вложенных объёма материала за один проход по парам. */
    uint32_t bounds[N_SERIES];
    bounds[0] = pairs_for_factor(1.0, r.p_ab);
    bounds[1] = pairs_for_factor(10.0, r.p_ab);
    bounds[2] = np;

    uint32_t true_index = ((uint32_t)r.true_k1 << 8) | r.true_k2;
    double t_cnt = now_sec();
    memset(COUNTER, 0, sizeof(COUNTER));
    uint32_t lo = 0;
    for (int s = 0; s < N_SERIES; s++) {
        accumulate(lo, bounds[s], b_hi, b_lo);
        lo = bounds[s];
        snapshot(&r.ser[s], bounds[s], true_index);
    }
    if (np != PAIR_CAP || 2 * r.ser[2].true_cnt != r.char_count) {
        fprintf(stderr, "Ошибка проверки полного материала для ключа 0x%06" PRIX32 "\n", key32);
        return -1;
    }
    r.count_time = now_sec() - t_cnt;
    r.total_time = now_sec() - t_total;

    /* 5. Строка summary.csv. */
    if (summary) {
        fprintf(summary, "%" PRIu32 ",0x%06" PRIX32 ",0x%02X,0x%02X,0x%04X,0x%04X,%" PRIu32 ",%.12e",
                iter + 1, r.key, r.true_k1, r.true_k2, r.alpha_in, r.beta_out,
                r.char_count, r.p_ab);
        for (int s = 0; s < N_SERIES; s++) {
            fprintf(summary, ",%" PRIu32 ",%" PRIu32 ",%" PRIu64 ",%" PRIu32 ",%" PRIu32 ",%.12e",
                    r.ser[s].m, r.ser[s].true_cnt, r.ser[s].false_sum,
                    r.ser[s].max_false, r.ser[s].true_rank, r.ser[s].s_mean);
        }
        fprintf(summary, ",%.4f,%.4f,%.4f\n", r.char_time, r.count_time, r.total_time);
        if (fflush(summary) != 0 || ferror(summary)) { perror("summary.csv"); return -1; }
    }

    printf("[%" PRIu32 "/%" PRIu32 "] key=0x%06" PRIX32
           " A=0x%04X B=0x%04X cnt=%" PRIu32 " P=2^%.2f"
           " | S_ср: M1=2^%.2f M10=2^%.2f FULL=2^%.2f"
           " | S_ист(FULL)=2^%.2f | %.2fs\n",
           iter + 1, cfg->iterations, r.key, r.alpha_in, r.beta_out, r.char_count,
           log2(r.p_ab),
           r.ser[0].s_mean > 0 ? log2(r.ser[0].s_mean) : -99.0,
           r.ser[1].s_mean > 0 ? log2(r.ser[1].s_mean) : -99.0,
           r.ser[2].s_mean > 0 ? log2(r.ser[2].s_mean) : -99.0,
           r.ser[2].true_cnt > 0 ? log2((double)r.ser[2].true_cnt / r.ser[2].m) : -99.0,
           r.total_time);
    return 0;
}

/* ------------------------- CSV / resume ------------------------- */

static const char *CSV_HEADER =
    "ITERATION,KEY,TRUE_K1,TRUE_K2,ALPHA_IN,BETA_OUT,DIFF_COUNT,P_AB,"
    "M_M1,TRUE_CNT_M1,FALSE_SUM_M1,MAX_FALSE_M1,TRUE_RANK_M1,S_MEAN_M1,"
    "M_M10,TRUE_CNT_M10,FALSE_SUM_M10,MAX_FALSE_M10,TRUE_RANK_M10,S_MEAN_M10,"
    "M_FULL,TRUE_CNT_FULL,FALSE_SUM_FULL,MAX_FALSE_FULL,TRUE_RANK_FULL,S_MEAN_FULL,"
    "CHAR_TIME_SEC,COUNT_TIME_SEC,TOTAL_TIME_SEC\n";

/* Незавершённую последнюю запись можно пересчитать при следующем запуске. */
static int read_checkpoint(FILE *f, uint32_t *done) {
    char line[4096];
    off_t start = 0;
    unsigned fields = 1;
    for (const char *p = CSV_HEADER; *p; ++p) fields += (*p == ',');
    while (fgets(line, sizeof(line), f)) {
        if (!strchr(line, '\n')) {
            if (!feof(f) || ferror(f)) return -1;
            return ftruncate(fileno(f), start);
        }
        if (start == 0) {
            if (strcmp(line, CSV_HEADER)) return -1;
        } else {
            char *end;
            unsigned long it = strtoul(line, &end, 10);
            unsigned n = 1;
            for (const char *p = line; *p; ++p) n += (*p == ',');
            if (*end != ',' || it != *done + 1 || n != fields) return -1;
            ++*done;
        }
        start = ftello(f);
    }
    return ferror(f) ? -1 : 0;
}

static void usage(const char *a0) {
    fprintf(stderr,
        "Usage: %s --output-dir DIR [--count N | --fixed-key HEX] [опции]\n"
        "  --count N          число случайных ключей (по умолч. 100)\n"
        "  --fixed-key HEX    ровно один фиксированный 24-битный ключ\n"
        "  --seed N           зерно ГПСЧ (по умолч. 1)\n"
        "  --threads N        потоков для поиска характеристики\n"
        "  --series-label T   метка серии в run_config.txt\n"
        "  --resume           продолжить прогон, пропустив уже посчитанные ключи\n"
        "  --backend MODE     cpu | cuda | auto (cuda требует сборки с -DUSE_CUDA)\n"
        "  --output-dir DIR   каталог для summary.csv\n", a0);
}

int main(int argc, char **argv) {
    Config cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.iterations = 100;
    cfg.seed = 1;
    cfg.threads = default_threads();
    cfg.backend = "cpu";

    for (int i = 1; i < argc; i++) {
        const char *A = argv[i];
        if (!strcmp(A, "--count") && i + 1 < argc) cfg.iterations = (uint32_t)strtoul(argv[++i], NULL, 0);
        else if (!strcmp(A, "--fixed-key") && i + 1 < argc) { cfg.use_fixed_key = true; cfg.fixed_key = (uint32_t)strtoul(argv[++i], NULL, 0); }
        else if (!strcmp(A, "--seed") && i + 1 < argc) cfg.seed = strtoull(argv[++i], NULL, 0);
        else if (!strcmp(A, "--threads") && i + 1 < argc) cfg.threads = (uint32_t)strtoul(argv[++i], NULL, 0);
        else if (!strcmp(A, "--series-label") && i + 1 < argc) cfg.series_label = argv[++i];
        else if (!strcmp(A, "--resume")) cfg.resume = true;
        else if (!strcmp(A, "--backend") && i + 1 < argc) cfg.backend = argv[++i];
        else if (!strcmp(A, "--output-dir") && i + 1 < argc) cfg.output_dir = argv[++i];
        else { usage(argv[0]); return 2; }
    }
    if (!cfg.output_dir) { usage(argv[0]); return 2; }
    if (cfg.use_fixed_key) cfg.iterations = 1;
    if (!cfg.iterations || cfg.iterations > (1u << 24) || cfg.fixed_key > 0xffffffu) { usage(argv[0]); return 2; }
    if (cfg.threads < 1) cfg.threads = 1;

    /* Выбор бэкенда поиска характеристики. */
    char backend_status[256] = "cpu (pthreads)";
    int want_cuda = (!strcmp(cfg.backend, "cuda") || !strcmp(cfg.backend, "auto"));
    if (want_cuda) {
#ifdef USE_CUDA
        char st[256] = {0};
        if (diff_char_gpu_available(st, sizeof(st))) {
            g_gpu_active = 1;
            snprintf(backend_status, sizeof(backend_status), "cuda: %s", st);
        } else if (!strcmp(cfg.backend, "cuda")) {
            fprintf(stderr, "Запрошен --backend cuda, но GPU недоступна: %s\n", st);
            return 1;
        } else {
            snprintf(backend_status, sizeof(backend_status), "cpu (auto: GPU недоступна: %s)", st);
        }
#else
        if (!strcmp(cfg.backend, "cuda")) {
            fprintf(stderr, "Бинарник собран без CUDA. Пересоберите tools/build_diff.sh при наличии nvcc.\n");
            return 1;
        }
#endif
    }

    mg_init();

    char summary_path[1100];
    snprintf(summary_path, sizeof(summary_path), "%s/summary.csv", cfg.output_dir);

    FILE *summary = fopen(summary_path, "a+");
    if (!summary || flock(fileno(summary), LOCK_EX | LOCK_NB) != 0) {
        perror(summary_path);
        return 1;
    }
    rewind(summary);
    uint32_t done = 0;
    if (cfg.resume && read_checkpoint(summary, &done) != 0) {
        fprintf(stderr, "Не удалось прочитать контрольную точку %s\n", summary_path);
        return 1;
    }
    if (done >= cfg.iterations) {
        printf("Уже посчитано %" PRIu32 " итераций.\n", done);
        fclose(summary);
        return 0;
    }
    if (!cfg.resume && ftruncate(fileno(summary), 0) != 0) return 1;
    if (fseeko(summary, 0, SEEK_END) != 0) return 1;
    if (ftello(summary) == 0) fputs(CSV_HEADER, summary);
    if (done > 0) printf("Продолжаем: %" PRIu32 " итераций уже в %s\n", done, summary_path);

    /* run_config.txt */
    char cfg_path[1100];
    snprintf(cfg_path, sizeof(cfg_path), "%s/run_config.txt", cfg.output_dir);
    FILE *cf = fopen(cfg_path, "w");
    if (cf) {
        fputs("rounds=9\nprefix_rounds=7\nkey_bits=24\nschedule=123123321\n", cf);
        fprintf(cf, "iterations=%" PRIu32 "\n", cfg.iterations);
        fprintf(cf, "use_fixed_key=%s\n", cfg.use_fixed_key ? "yes" : "no");
        fprintf(cf, "fixed_key=0x%06" PRIX32 "\n", cfg.fixed_key);
        fprintf(cf, "seed=%" PRIu64 "\n", cfg.seed);
        fprintf(cf, "threads=%" PRIu32 "\n", cfg.threads);
        fprintf(cf, "series_label=%s\n", cfg.series_label ? cfg.series_label : "default");
        fprintf(cf, "series=%s,%s,%s\n", SERIES_SUFFIX[0], SERIES_SUFFIX[1], SERIES_SUFFIX[2]);
        fprintf(cf, "material=ceil(1/P_AB),ceil(10/P_AB),32768\n");
        fprintf(cf, "backend_mode=%s\n", cfg.backend);
        fprintf(cf, "active_backend=%s\n", backend_status);
        fclose(cf);
    }

    double t0 = now_sec();
    uint64_t key_rng = cfg.seed ^ 0x123456789ABCDEF0ull;
    KeySet seen;
    keyset_init(&seen, cfg.iterations);
    for (uint32_t it = 0; it < cfg.iterations; it++) {
        uint32_t key32;
        if (cfg.use_fixed_key) {
            key32 = cfg.fixed_key;
        } else {
            do { key32 = (uint32_t)(splitmix64(&key_rng) & 0xFFFFFFull); }
            while (!keyset_add(&seen, key32));
        }
        if (it < done) continue;   /* ГПСЧ прокручен, работа пропущена */
        if (run_iteration(&cfg, it, key32, summary) != 0) { fclose(summary); return 1; }
        if ((it + 1 - done) % 100 == 0) {
            double per = (now_sec() - t0) / (double)(it + 1 - done);
            double left = per * (double)(cfg.iterations - it - 1);
            printf("    ... %" PRIu32 "/%" PRIu32 ", %.2f с/ключ, осталось ~%.1f %s\n",
                   it + 1, cfg.iterations, per,
                   left < 3600.0 ? left / 60.0 : left / 3600.0,
                   left < 3600.0 ? "мин" : "ч");
            fflush(stdout);
        }
    }

    fclose(summary);
    free(seen.slot); free(seen.used);
    printf("\nГотово. summary.csv: %s\n", summary_path);
    return 0;
}
