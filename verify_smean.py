#!/usr/bin/env python3
"""
verify_smean.py — независимая проверка измерения S_ср (numpy, без C-кода).

Проверяет для одного ключа:
  [1] P_AB = count(A→B)/2^16 для 10-раундового префикса π';
  [2] снятие двух последних раундов истинными (K1,K2) точно восстанавливает π'
      (0 расхождений на всех 65536 блоках);
  [3] S_ист = счётчик(K1,K2)/M равно P_AB при полном материале;
  [4] S_ср = Σ_{K'≠ист} счётчик(K') / (M·(2^16−1)) — сравнение с теорией 2^-16;
  [5] разложение S_ср на три части — догадки с верным K1, с верным K2 и
      «полностью ложные». Показывает, чем именно поднят фон.

Запуск:
    python3 verify_smean.py --key 0xDEADBEEF
    python3 verify_smean.py --key 0xDEADBEEF --find-char   # + полный поиск (A,B), ~30 с
"""
import argparse
import math

import numpy as np

PI_LO = np.array([6, 8, 2, 3, 9, 10, 5, 12, 1, 14, 4, 7, 11, 13, 0, 15], dtype=np.uint8)
PI_HI = np.array([12, 4, 6, 2, 10, 5, 11, 9, 14, 8, 13, 7, 0, 3, 15, 1], dtype=np.uint8)
SCHEDULE = [3, 2, 1, 0, 3, 2, 1, 0, 0, 1, 2, 3]   # индексы в [K4,K3,K2,K1]


def build_g_table():
    s = np.arange(256, dtype=np.uint8)
    sub = (PI_HI[s >> 4].astype(np.uint16) << 4) | PI_LO[s & 0x0F]
    sub = sub.astype(np.uint8)
    return (((sub.astype(np.uint16) << 5) | (sub.astype(np.uint16) >> 3)) & 0xFF).astype(np.uint8)


G = build_g_table()


def g(k, x):
    """Раундовая функция g(k,x) = G[(x+k) mod 256] — векторизованно по x."""
    return G[(x.astype(np.uint16) + np.uint16(k)) & 0xFF]


def run_rounds(key_bytes, rounds, final_swap):
    """Прогнать ВСЕ 65536 блоков через `rounds` раундов."""
    x = np.arange(65536, dtype=np.uint32)
    L = (x >> 8).astype(np.uint8)
    R = (x & 0xFF).astype(np.uint8)
    for r in range(rounds):
        k = key_bytes[SCHEDULE[r]]
        L, R = (R ^ g(k, L)), L
    if final_swap:
        L, R = R, L
    return (L.astype(np.uint32) << 8) | R


def find_char(pi):
    """Полный перебор (A,B) = argmax count. Правило ничьих как в C: меньшая B, меньшая A."""
    best = (0, 0, 0)  # count, a, b
    for a in range(1, 65536):
        d = (pi ^ pi[np.arange(65536) ^ a]).astype(np.int64)
        h = np.bincount(d, minlength=65536)
        b = int(np.argmax(h))
        c = int(h[b])
        if c > best[0] or (c == best[0] and b < best[2]):
            best = (c, a, b)
    return best


def count_all_guesses(enc, A, b_hi, b_lo, m=None, rng=None):
    """counter[k1*256+k2] — число правильных пар для каждой догадки (K'1,K'2)."""
    xs = np.arange(65536, dtype=np.uint32)
    xs = xs[xs < (xs ^ A)]                     # канонические пары, ровно 32768
    if m is not None and m < xs.size:
        xs = rng.permutation(xs)[:m]
    c0, c1 = enc[xs], enc[xs ^ A]
    c0h = (c0 >> 8).astype(np.uint8); c0l = (c0 & 0xFF).astype(np.uint8)
    c1h = (c1 >> 8).astype(np.uint8); c1l = (c1 & 0xFF).astype(np.uint8)

    counter = np.zeros(65536, dtype=np.int64)
    k2 = np.arange(256, dtype=np.uint16)[:, None]
    for k1 in range(256):
        u0 = c0l ^ g(k1, c0h)
        u1 = c1l ^ g(k1, c1h)
        sel = (u0 ^ u1) == b_hi                # фильтр по k1: ΔL10 == B_hi
        if not sel.any():
            continue
        a0 = u0[sel].astype(np.uint16)[None, :]
        a1 = u1[sel].astype(np.uint16)[None, :]
        need = (b_lo ^ (c0h[sel] ^ c1h[sel]))[None, :]
        gd = G[(a0 + k2) & 0xFF] ^ G[(a1 + k2) & 0xFF]
        counter[k1 * 256:(k1 + 1) * 256] = (gd == need).sum(axis=1)
    return counter, xs.size


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--key", type=lambda s: int(s, 0), default=0xDEADBEEF)
    ap.add_argument("--a", type=lambda s: int(s, 0), help="входная разность A (иначе — найти)")
    ap.add_argument("--b", type=lambda s: int(s, 0), help="выходная разность B (иначе — найти)")
    ap.add_argument("--find-char", action="store_true", help="полный перебор (A,B), ~30 с")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    key = args.key
    kb = [(key >> 24) & 0xFF, (key >> 16) & 0xFF, (key >> 8) & 0xFF, key & 0xFF]  # K4,K3,K2,K1
    K1, K2 = kb[3], kb[2]
    print(f"Ключ 0x{key:08X}   истинные K1=0x{K1:02X} (раунд 12), K2=0x{K2:02X} (раунд 11)")

    pi = run_rounds(kb, 10, final_swap=False)   # π' — префикс 10 раундов
    enc = run_rounds(kb, 12, final_swap=True)   # полное шифрование

    if args.find_char or args.a is None or args.b is None:
        print("\nПоиск наилучшего дифференциала (A,B) перебором всех A...")
        cnt, A, B = find_char(pi)
        print(f"    найдено: A=0x{A:04X}  B=0x{B:04X}  count={cnt}")
    else:
        A, B = args.a, args.b
        idx = np.arange(65536)
        cnt = int(((pi ^ pi[idx ^ A]) == B).sum())

    p_ab = cnt / 65536
    b_hi, b_lo = (B >> 8) & 0xFF, B & 0xFF
    print(f"\n[1] P_AB = {cnt}/65536 = {p_ab:.6e} = 2^{math.log2(p_ab):.3f}")

    # [2] снятие двух раундов истинным ключом == префикс
    ch = (enc >> 8).astype(np.uint8)
    cl = (enc & 0xFF).astype(np.uint8)
    u = cl ^ g(K1, ch)                       # = R11 = L10
    r10 = ch ^ g(K2, u)                      # = R10
    peeled = (u.astype(np.uint32) << 8) | r10
    mism = int((peeled != pi).sum())
    print(f"[2] снятие 2 раундов (K1,K2) == π' : расхождений {mism} / 65536")
    assert mism == 0, "снятие раундов не совпадает с префиксом"

    # [3]-[5] счётчики по всем догадкам, полный материал
    counter, M = count_all_guesses(enc, A, b_hi, b_lo)
    true_idx = K1 * 256 + K2
    true_cnt = int(counter[true_idx])
    s_true = true_cnt / M
    print(f"\n[3] M = {M} канонических пар (весь материал)")
    print(f"    S_ист = {true_cnt}/{M} = {s_true:.6e} = 2^{math.log2(s_true):.3f}")
    print(f"    P_AB  = {p_ab:.6e} = 2^{math.log2(p_ab):.3f}   -> {'СОВПАДАЕТ' if abs(s_true-p_ab) < 1e-12 else 'РАСХОЖДЕНИЕ'}")
    assert abs(s_true - p_ab) < 1e-12, "S_ист должно равняться P_AB при полном материале"

    mask_false = np.ones(65536, dtype=bool)
    mask_false[true_idx] = False
    false_sum = int(counter[mask_false].sum())
    s_mean = false_sum / (M * 65535)
    theory = 2.0 ** -16
    print(f"\n[4] S_ср = {false_sum}/({M}·65535) = {s_mean:.6e} = 2^{math.log2(s_mean):.3f}")
    print(f"    теория (равномерный фон) = {theory:.6e} = 2^-16.000")
    print(f"    практика/теория = {s_mean/theory:.3f}×")
    print(f"    S_max (худшая ложная догадка) = {int(counter[mask_false].max())}/{M} "
          f"= 2^{math.log2(counter[mask_false].max()/M):.3f}")
    print(f"    ранг истинного (K1,K2) = {int((counter > true_cnt).sum()) + 1}")

    # [5] откуда берётся превышение фона
    print("\n[5] Разложение фона по группам ложных догадок:")
    grid = counter.reshape(256, 256)          # [k1][k2]
    row = grid[K1].copy()                     # верный K1, ложный k2 — 255 штук
    col = grid[:, K2].copy()                  # ложный k1, верный K2 — 255 штук
    row[K2] = 0
    col[K1] = 0
    rest_sum = false_sum - int(row.sum()) - int(col.sum())
    groups = [
        ("верный K1, ложный K2", 255, int(row.sum())),
        ("ложный K1, верный K2", 255, int(col.sum())),
        ("оба ложные", 65535 - 510, rest_sum),
    ]
    print(f"    {'группа':<24} {'догадок':>8} {'сумма':>8} {'S группы':>14} {'× теории':>9}")
    for name, cnt_g, ssum in groups:
        s_g = ssum / (M * cnt_g)
        print(f"    {name:<24} {cnt_g:>8} {ssum:>8} "
              f"{s_g:.4e} (2^{math.log2(s_g):+.2f}) {s_g/theory:>8.2f}×")

    print("\nВСЕ ПРОВЕРКИ ПРОЙДЕНЫ ✓")


if __name__ == "__main__":
    main()
