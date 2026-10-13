/*
 * minigost_core.h — ядро учебного шифра Мини-ГОСТ для дифференциального анализа.
 *
 * Блок 16 бит = (L,R) по 8 бит. Ключ 32 бита = (K4|K3|K2|K1).
 * Раунд Фейстеля: (L,R) -> (R ^ g(k,L), L),  g(k,x) = ROTL8(PI((x+k) mod 256), 5).
 * 12 раундов, расписание подключей [K1,K2,K3,K4,K1,K2,K3,K4,K4,K3,K2,K1],
 * после 12 раундов — перестановка полублоков T:(L,R)->(R,L).
 *
 * Всё табулировано: G_TABLE[s] = g(0,s); ROUND_TABLE[k][x] = g(k,x).
 */
#ifndef MINIGOST_CORE_H
#define MINIGOST_CORE_H

#include <stdint.h>
#include <stddef.h>

/* Тетрадные подстановки: PI_HI — старшая тетрада, PI_LO — младшая. */
static const uint8_t MG_PI_LO[16] = {6, 8, 2, 3, 9, 10, 5, 12, 1, 14, 4, 7, 11, 13, 0, 15};
static const uint8_t MG_PI_HI[16] = {12, 4, 6, 2, 10, 5, 11, 9, 14, 8, 13, 7, 0, 3, 15, 1};

/* Расписание индексов подключей в массиве key[4] = {K4,K3,K2,K1}. */
static const uint8_t MG_SCHEDULE[12] = {3, 2, 1, 0, 3, 2, 1, 0, 0, 1, 2, 3};

static uint8_t MG_G_TABLE[256];        /* g(0,x) = ROTL8(PI(x),5)          */
static uint8_t MG_ROUND_TABLE[256][256];/* g(k,x) = G_TABLE[(x+k) mod 256] */

static inline uint8_t mg_rotl8(uint8_t v, int s) {
    return (uint8_t)(((v << s) | (v >> (8 - s))) & 0xFF);
}

static inline uint8_t mg_substitute(uint8_t b) {
    uint8_t hi = (uint8_t)((b >> 4) & 0x0F);
    uint8_t lo = (uint8_t)(b & 0x0F);
    return (uint8_t)(((MG_PI_HI[hi] & 0x0F) << 4) | (MG_PI_LO[lo] & 0x0F));
}

/* Инициализация табличек. Вызвать один раз в начале main(). */
static inline void mg_init(void) {
    for (int s = 0; s < 256; s++) {
        MG_G_TABLE[s] = mg_rotl8(mg_substitute((uint8_t)s), 5);
    }
    for (int k = 0; k < 256; k++) {
        for (int x = 0; x < 256; x++) {
            MG_ROUND_TABLE[k][x] = MG_G_TABLE[(x + k) & 0xFF];
        }
    }
}

static inline uint8_t mg_g(uint8_t k, uint8_t x) {
    return MG_ROUND_TABLE[k][x];
}

static inline uint16_t mg_swap(uint16_t x) {
    return (uint16_t)((x << 8) | (x >> 8));
}

static inline void mg_split_key(uint32_t raw, uint8_t key[4]) {
    key[0] = (uint8_t)((raw >> 24) & 0xFF); /* K4 */
    key[1] = (uint8_t)((raw >> 16) & 0xFF); /* K3 */
    key[2] = (uint8_t)((raw >> 8) & 0xFF);  /* K2 */
    key[3] = (uint8_t)(raw & 0xFF);         /* K1 */
}

/* Один раунд Фейстеля на месте: (L,R) -> (R ^ g(k,L), L). */
static inline void mg_round(uint16_t *block, uint8_t subkey) {
    uint8_t left = (uint8_t)((*block >> 8) & 0xFF);
    uint8_t right = (uint8_t)(*block & 0xFF);
    uint8_t new_left = (uint8_t)(right ^ mg_g(subkey, left));
    *block = (uint16_t)(((uint16_t)new_left << 8) | left);
}

/* Полное 12-раундовое шифрование с финальной перестановкой T. */
static inline uint16_t mg_encrypt_full(uint16_t block, const uint8_t key[4]) {
    for (int r = 0; r < 12; r++) {
        mg_round(&block, key[MG_SCHEDULE[r]]);
    }
    return mg_swap(block);
}

/* Усечённое шифрование первыми `rounds` раундами БЕЗ перестановки T.
 * Дифференциальный метод атакует именно это отображение (rounds=10). */
static inline uint16_t mg_encrypt_prefix(uint16_t block, const uint8_t key[4], int rounds) {
    for (int r = 0; r < rounds; r++) {
        mg_round(&block, key[MG_SCHEDULE[r]]);
    }
    return block;
}

#endif /* MINIGOST_CORE_H */
