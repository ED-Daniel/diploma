#!/usr/bin/env python3
"""
summarize_smean.py — агрегирование измерений по множеству ключей.

Главная метрика — **среднее отношение** сигнала к фону:

    R = (1/K) · Σ_k  P_AB(k) / S_ср(k)

то есть отношение считается ДЛЯ КАЖДОГО КЛЮЧА ОТДЕЛЬНО, и усредняются уже
отношения. Это не то же самое, что отношение средних mean(P_AB)/mean(S_ср) —
оба значения выводятся рядом, расхождение между ними обсуждается в тексте ВКР.

Отдельно выделяются **вырожденные ключи** — те, у которых старший байт выходной
разности характеристики нулевой (B_hi == 0). Для них условие Δ_left = 0 даёт
u0 = u1, а тогда g(u0,k2) ⊕ g(u1,k2) = 0 при любом k2: счётчик одинаков для всех
256 значений k2 внутри строки k1, и метод в принципе не различает K2. Все
величины приводятся в трёх разрезах: все ключи / без вырожденных / только они.

Требуется numpy.

Запуск:
    python3 tools/summarize_smean.py <run_dir>
    python3 tools/summarize_smean.py <run_dir>/summary.csv
"""
import csv
import math
import os
import sys

import numpy as np

SERIES = [("M1", "M = ceil(1/P_AB)"),
          ("M10", "M = ceil(10/P_AB)"),
          ("FULL", "M = 2^15 (весь материал)")]

THEORY = 2.0 ** -16
GROUPS = ["все ключи", "без вырожденных", "только вырожденные"]


def ci95(v):
    """Полуширина 95% доверительного интервала для среднего."""
    return 1.96 * v.std(ddof=1) / math.sqrt(v.size) if v.size > 1 else float("nan")


def fmt_log2(v):
    return "—" if v <= 0 else f"2^{math.log2(v):.3f}"


def histogram(values, width=44):
    """Текстовая гистограмма log2(S_ср) по ключам."""
    vals = np.log2(values[values > 0])
    if vals.size == 0:
        return ["    (нет данных)"]
    lo, hi = vals.min(), vals.max()
    if hi - lo < 1e-9:
        return [f"    все ключи: 2^{lo:.3f}"]
    nb = 20
    counts, edges = np.histogram(vals, bins=nb, range=(lo, hi))
    top = counts.max()
    out = []
    for c, a in zip(counts, edges[:-1]):
        bar = "#" * int(round(width * c / top)) if top else ""
        out.append(f"    2^{a:+7.3f} | {bar:<{width}} {c}")
    return out


def main():
    arg = sys.argv[1] if len(sys.argv) > 1 else "."
    path = arg if arg.endswith(".csv") else os.path.join(arg, "summary.csv")
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        print("Пустой summary.csv")
        return

    n = len(rows)
    col = lambda name, cast=float: np.array([cast(r[name]) for r in rows])
    p_ab = col("P_AB")
    beta = np.array([int(r["BETA_OUT"], 16) for r in rows])
    degen = (beta >> 8) == 0
    masks = [np.ones(n, dtype=bool), ~degen, degen]

    data = {}
    for suf, _ in SERIES:
        s_mean = col(f"S_MEAN_{suf}")
        m = col(f"M_{suf}", int).astype(float)
        s_max = col(f"MAX_FALSE_{suf}", int).astype(float) / m
        s_true = col(f"TRUE_CNT_{suf}", int).astype(float) / m
        data[suf] = dict(s_mean=s_mean, m=m, s_max=s_max, s_true=s_true,
                         rank=col(f"TRUE_RANK_{suf}", int))

    L = ["# Сводка: отношение сигнала к фону в дифференциальном методе (Мини-ГОСТ)", ""]
    L.append(f"Ключей в выборке: **{n:,}**")
    L.append("")
    L.append(f"Вырожденных ключей (`B_hi == 0`): **{int(degen.sum()):,}** "
             f"({100*degen.mean():.2f}%). Для них счётчик одинаков для всех 256 значений")
    L.append("`k2` внутри строки `k1` — метод не различает `K2`, и фон ведёт себя иначе.")
    L.append("")
    L.append("Обозначения: `P_AB` — вероятность характеристики 10-раундового префикса;")
    L.append("`S_ср` — средний счётчик по `2^16−1` ложным подключам, нормированный на `M`;")
    L.append("`S_max` — счётчик худшей ложной догадки.")
    L.append("")

    # --- 1. Главная метрика -------------------------------------------------
    L.append("## 1. Главная метрика: среднее отношение `P_AB / S_ср`")
    L.append("")
    L.append("Отношение считается для каждого ключа отдельно, затем усредняется:")
    L.append("`R = (1/K) · Σ_k P_AB(k) / S_ср(k)`.")
    L.append("")
    L.append(f"| серия | M (сред.) | {' | '.join(GROUPS)} |")
    L.append("|---|---|" + "---|" * len(GROUPS))
    flat = {}
    for suf, _ in SERIES:
        d = data[suf]
        cells = []
        for gi, mask in enumerate(masks):
            ok = mask & (d["s_mean"] > 0)
            if ok.sum() == 0:
                cells.append("—"); continue
            r = p_ab[ok] / d["s_mean"][ok]
            cells.append(f"**{r.mean():.2f}** ± {ci95(r):.2f}")
            if gi == 0:
                flat[f"RATIO_MEAN_{suf}"] = r.mean()
        L.append(f"| `{suf}` | {d['m'].mean():.0f} | {' | '.join(cells)} |")
    L.append("")

    zero = {suf: int(((data[suf]["s_mean"] == 0)).sum()) for suf, _ in SERIES}
    if any(zero.values()):
        L.append("Ключи с `S_ср = 0` исключены из усреднения отношений: " +
                 ", ".join(f"`{s}` — {c}" for s, c in zero.items() if c) + ".")
        L.append("")

    L.append("### Для сравнения — отношение средних `mean(P_AB) / mean(S_ср)`")
    L.append("")
    L.append(f"| серия | {' | '.join(GROUPS)} |")
    L.append("|---|" + "---|" * len(GROUPS))
    for suf, _ in SERIES:
        d = data[suf]
        cells = []
        for mask in masks:
            cells.append(f"{p_ab[mask].mean()/d['s_mean'][mask].mean():.2f}"
                         if mask.sum() else "—")
        L.append(f"| `{suf}` | {' | '.join(cells)} |")
    L.append("")
    L.append("Расхождение со средним отношений — неравенство Йенсена: `E[1/X] > 1/E[X]`.")
    L.append("При малом материале `S_ср` оценивается шумно, отдельные ключи дают")
    L.append("заниженный знаменатель и завышенное отношение.")
    L.append("")

    L.append("### Отношение к максимальному фону `P_AB / S_max`")
    L.append("")
    L.append(f"| серия | {' | '.join(GROUPS)} |")
    L.append("|---|" + "---|" * len(GROUPS))
    for suf, _ in SERIES:
        d = data[suf]
        cells = []
        for gi, mask in enumerate(masks):
            ok = mask & (d["s_max"] > 0)
            if ok.sum() == 0:
                cells.append("—"); continue
            r = p_ab[ok] / d["s_max"][ok]
            cells.append(f"{r.mean():.3f}")
            if gi == 0:
                flat[f"RATIO_SMAX_{suf}"] = r.mean()
        L.append(f"| `{suf}` | {' | '.join(cells)} |")
    L.append("")
    L.append("В отличие от `S_ср`, максимум фона зависит от объёма материала:")
    L.append("с ростом `M` истинный подключ отрывается от лучшего конкурента.")
    L.append("")

    L.append("### Статистическая значимость `z`")
    L.append("")
    L.append("`z = (P_AB − S_ср) / sqrt(S_ср / M)` — превышение сигнала над фоном,")
    L.append("выраженное в стандартных отклонениях оценки `S(K')`, а не в разах.")
    L.append("Это прямой аналог метрики линейного метода, где знаменателем служит")
    L.append("шум оценки ложного кандидата. Ожидаемый рост — `z ∝ sqrt(M)`.")
    L.append("")
    L.append(f"| серия | M (сред.) | {' | '.join(GROUPS)} | рост к `M1` | `sqrt(M/M1)` |")
    L.append("|---|---|" + "---|" * len(GROUPS) + "---|---|")
    z_base = None
    for suf, _ in SERIES:
        d = data[suf]
        cells = []
        for gi, mask in enumerate(masks):
            ok = mask & (d["s_mean"] > 0)
            if ok.sum() == 0:
                cells.append("—"); continue
            z = (p_ab[ok] - d["s_mean"][ok]) / np.sqrt(d["s_mean"][ok] / d["m"][ok])
            cells.append(f"**{z.mean():.2f}**")
            if gi == 0:
                flat[f"Z_{suf}"] = z.mean()
                if z_base is None:
                    z_base, m_base = z.mean(), d["m"].mean()
        growth = f"{flat[f'Z_{suf}'] / z_base:.2f}×"
        pred = f"{math.sqrt(d['m'].mean() / m_base):.2f}×"
        L.append(f"| `{suf}` | {d['m'].mean():.0f} | {' | '.join(cells)} | {growth} | {pred} |")
    L.append("")
    L.append("Совпадение фактического роста с `sqrt(M/M1)` подтверждает, что фон —")
    L.append("не артефакт выборки, а постоянная вероятность: растёт только значимость,")
    L.append("пропорционально корню из объёма материала.")
    L.append("")

    # --- 2. Фон -------------------------------------------------------------
    L.append("## 2. Фон `S_ср` против теории `2^-16`")
    L.append("")
    L.append(f"| серия | {' | '.join(GROUPS)} |")
    L.append("|---|" + "---|" * len(GROUPS))
    for suf, _ in SERIES:
        d = data[suf]
        cells = []
        for gi, mask in enumerate(masks):
            if mask.sum() == 0:
                cells.append("—"); continue
            v = d["s_mean"][mask]
            cells.append(f"{fmt_log2(v.mean())} = **{v.mean()/THEORY:.4f}×**")
            if gi == 0:
                flat[f"S_MEAN_{suf}"] = v.mean()
                flat[f"S_VS_THEORY_{suf}"] = v.mean() / THEORY
        L.append(f"| `{suf}` | {' | '.join(cells)} |")
    L.append("")

    # --- 3. Детально по сериям ---------------------------------------------
    L.append("## 3. Детально по сериям")
    L.append("")
    for suf, title in SERIES:
        d = data[suf]
        s = d["s_mean"]
        L.append(f"### Серия `{suf}` — {title}")
        L.append("")
        L.append(f"- объём материала M: среднее `{d['m'].mean():.1f}`, "
                 f"min `{int(d['m'].min())}`, max `{int(d['m'].max())}`")
        pos = s[s > 0]
        zeros = int((s == 0).sum())
        L.append(f"- `S_ср`: медиана `{fmt_log2(float(np.median(s)))}`, "
                 f"min `{fmt_log2(pos.min())}`, max `{fmt_log2(s.max())}` "
                 f"(`{s.max()/THEORY:.2f}×` теории)"
                 + (f"; ровно `0` у {zeros} ключей (исключены из min и гистограммы)"
                    if zeros else ""))
        L.append(f"- СКО `S_ср` по ключам: `{s.std(ddof=1):.4e}` "
                 f"({100*s.std(ddof=1)/s.mean():.1f}% от среднего)")
        L.append(f"- `S_ист = TRUE_CNT/M`: `{fmt_log2(d['s_true'].mean())}`, "
                 f"`P_AB`: `{fmt_log2(p_ab.mean())}`")
        L.append(f"- ранг истинного `(K1,K2)`: средний `{d['rank'].mean():.3f}`, "
                 f"медиана `{int(np.median(d['rank']))}`, максимум `{int(d['rank'].max())}`")
        topk = " ".join(f"top-{k} `{100*(d['rank'] <= k).mean():.2f}%`"
                        for k in (1, 3, 32))
        L.append(f"- доля ключей, у которых истинный подключ в: {topk}")
        for k in (1, 3, 32):
            flat[f"TOP{k}_{suf}"] = (d["rank"] <= k).mean()
        L.append("")
        L.append("Доля ключей с фоном выше заданного порога:")
        L.append("")
        L.append("| порог | доля |")
        L.append("|---|---|")
        for thr in (1.0, 1.5, 2.0, 3.0, 5.0, 8.0):
            c = int((s / THEORY >= thr).sum())
            L.append(f"| ≥ {thr:.1f}× теории | {c:,} / {n:,} ({100*c/n:.3f}%) |")
        L.append("")
        L.append("Распределение `log2(S_ср)` по ключам:")
        L.append("")
        L.append("```")
        L += histogram(s)
        L.append("```")
        L.append("")

    # --- 4. Время -----------------------------------------------------------
    char_t, cnt_t, tot_t = col("CHAR_TIME_SEC"), col("COUNT_TIME_SEC"), col("TOTAL_TIME_SEC")
    L.append("## 4. Время")
    L.append("")
    L.append(f"- поиск характеристики: `{char_t.mean():.4f}` с/ключ "
             f"({100*char_t.mean()/tot_t.mean():.1f}% времени)")
    L.append(f"- подсчёт всех трёх серий: `{cnt_t.mean():.4f}` с/ключ")
    L.append(f"- полное: `{tot_t.mean():.4f}` с/ключ, суммарно "
             f"`{tot_t.sum()/3600:.1f}` ч на `{n:,}` ключей")
    L.append("")

    report = "\n".join(L) + "\n"
    out_dir = os.path.dirname(os.path.abspath(path))
    with open(os.path.join(out_dir, "aggregate_report.md"), "w") as f:
        f.write(report)
    with open(os.path.join(out_dir, "aggregate_report.csv"), "w") as f:
        f.write("METRIC,VALUE\n")
        f.write(f"KEYS,{n}\nDEGENERATE_KEYS,{int(degen.sum())}\n")
        for k, v in flat.items():
            f.write(f"{k},{v:.10g}\n")
        f.write(f"CHAR_TIME_MEAN,{char_t.mean():.4f}\n")
        f.write(f"TOTAL_TIME_MEAN,{tot_t.mean():.4f}\n")

    print(report)
    print(f"Записано: {os.path.join(out_dir, 'aggregate_report.md')} и aggregate_report.csv")


if __name__ == "__main__":
    main()
