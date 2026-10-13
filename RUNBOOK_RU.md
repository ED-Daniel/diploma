# RUNBOOK — измерение `S_ср` дифференциального метода на Мини-ГОСТ

Что запускать, как и что считать. Математика — в [docs/METHOD_RU.md](docs/METHOD_RU.md).

## 0. Состав

| Файл | Назначение |
|------|------------|
| `include/minigost_core.h` | ядро шифра Мини-ГОСТ (таблицы, раунды, префикс) |
| `src/minigost.py` | эталонная реализация шифра на Python |
| `tools/diff_smean.c` | **основной эксперимент**: поиск `(A,B)` и измерение `S_ист`/`S_ср` |
| `tools/compute_diff_char.c` | поиск наилучшего дифференциала `(A→B)` для одного ключа |
| `tools/diff_char_cuda.cu` + `diff_char_backend.h` | опциональный GPU-ускоритель поиска `(A,B)` |
| `tools/summarize_smean.py` | агрегирование `S_ср` по множеству ключей |
| `verify_smean.py` | независимая проверка на numpy + разложение фона по группам догадок |
| `tools/build_diff.sh` | сборка (CPU или CUDA) |
| `run_smean.sh` | полный прогон: сборка → проверки → эксперимент → отчёт |
| `tools/server_run.sh` | серверный вход (CUDA, 16 потоков) |
| `scripts/validate_cipher.py` | сверка шифра с эталоном примера |

Требуется `numpy` (для `verify_smean.py` и `tools/summarize_smean.py`). Если его
нет в системном Python, положите рядом venv — `run_smean.sh` сам подхватит
`.venv/bin/python`:

```bash
python3 -m venv .venv && .venv/bin/pip install numpy
```

## 1. Сборка

```bash
bash tools/build_diff.sh
```

Скрипт печатает `build_backend=cpu` или `build_backend=cuda` (если найден `nvcc`)
в `build/build_backend.txt`. Бинарники — в `build/`.

Ручная сборка только CPU:

```bash
gcc -O3 -march=native -pthread -Iinclude -Itools -o build/compute_diff_char tools/compute_diff_char.c -lm
gcc -O3 -march=native -pthread -Iinclude -Itools -o build/diff_smean         tools/diff_smean.c         -lm
```

Сборка с CUDA вручную:

```bash
nvcc -O3 -DUSE_CUDA -Iinclude -Itools -Xcompiler "-O3 -march=native -pthread" \
     tools/diff_smean.c tools/diff_char_cuda.cu -o build/diff_smean -lm
```

## 2. Проверка корректности (обязательно, до больших прогонов)

### 2.1. Шифр совпадает с эталоном

```bash
python3 scripts/validate_cipher.py
```

Ожидается: g-таблица совпадает с `PREP_PHASE_TABLE`, обратимость enc/dec на всех
65536 блоках, совпадение шифртекста с эталонным `minigost.py` примера.

### 2.2. Дифференциал для одного ключа

```bash
./build/compute_diff_char --key 0xDEADBEEF --rounds 10 --out results/char_DEADBEEF.txt
```

Ожидается: `a = 0x0040`, `b = 0x0800`, `count = 36`, `P = 2^-10.83`.

### 2.3. Контрольный ключ: C против numpy

```bash
./build/diff_smean --fixed-key 0xDEADBEEF --output-dir results/ref
python3 verify_smean.py --key 0xDEADBEEF --a 0x0040 --b 0x0800
```

Ожидается одно и то же в обоих:

```
P_AB  = 36/65536           = 2^-10.830
S_ист = 18/32768           = 2^-10.830     (= P_AB, точное тождество)
S_ср  = 58922/(32768·65535) = 2^-15.153    (1.798× теоретических 2^-16)
```

Поле `FALSE_SUM_FULL` в `results/ref/summary.csv` должно равняться числителю
`S_ср` из numpy-проверки (`58922`). `run_smean.sh` сверяет это автоматически.

Полный перебор `(A,B)` в numpy (медленно, ~30 с) — для проверки, что C-код
действительно нашёл глобальный максимум:

```bash
python3 verify_smean.py --key 0xDEADBEEF --find-char
```

## 3. Прогон

```bash
# локально
bash run_smean.sh --count 1000 --threads 10

# на сервере с GPU (итоговый прогон ВКР)
bash tools/server_run.sh --count 100000 --threads 16 --run-dir results/smean_100k
```

`run_smean.sh` делает: сборку → сверку шифра → контрольный ключ (C против
numpy) → основной прогон → агрегирование. Результат — `<run-dir>/main/`.

**Продолжение прерванного прогона.** `summary.csv` пишется построчно с `fflush`,
поэтому прогон можно прервать в любой момент:

```bash
bash tools/server_run.sh --count 100000 --run-dir results/smean_100k --resume
```

`--resume` дочитывает `summary.csv`, определяет последнюю посчитанную итерацию и
продолжает с неё, прокручивая ГПСЧ так, чтобы последовательность ключей осталась
той же. Для этого нужно указать **тот же** `--run-dir` и `--seed`.

## 4. Что считается (метрики)

В `<run-dir>/main/aggregate_report.md` и `.csv`, по каждой из трёх серий
(`M1`, `M10`, `FULL`) и в трёх разрезах по ключам (все / без вырожденных /
только вырожденные):

- **среднее отношение `P_AB / S_ср`** — главный результат; считается по ключу,
  затем усредняется, с 95% доверительным интервалом;
- для сравнения — отношение средних `mean(P_AB)/mean(S_ср)` и отношение к
  максимальному фону `P_AB / S_max`;
- `S_ср` против теории `2^-16`;
- медиана / min / max / СКО `S_ср` по ключам + гистограмма `log2(S_ср)`;
- доля ключей с фоном выше порога (`≥1×`, `≥1.5×`, `≥2×`, `≥3×`, `≥5×`, `≥8×`);
- `S_ист` против `P_{A,B}` — проверка тождества `S_ист = P_{A,B}`;
- статистическая значимость `z = (P_{A,B} − S_ср) / sqrt(S_ср / M)` и её рост
  относительно `M1` рядом с предсказанием `sqrt(M/M1)`;
- ранг истинного `(K1,K2)` и доли `top-1 / top-3 / top-32` — побочный контроль
  работоспособности различителя;
- времена: поиск характеристики, подсчёт, полное.

**Вырожденные ключи** — те, у которых `B_hi = 0` (около `1.9%`). Для них метод
не различает `K2` (счётчик одинаков по всем 256 значениям `k2`), и фон
существенно выше. Подробнее — `docs/METHOD_RU.md`, п. 8.

Построчные данные по каждому ключу — в `<run-dir>/main/summary.csv`:

```
ITERATION, KEY, TRUE_K1, TRUE_K2, ALPHA_IN, BETA_OUT, DIFF_COUNT, P_AB,
M_M1,   TRUE_CNT_M1,   FALSE_SUM_M1,   MAX_FALSE_M1,   TRUE_RANK_M1,   S_MEAN_M1,
M_M10,  TRUE_CNT_M10,  FALSE_SUM_M10,  MAX_FALSE_M10,  TRUE_RANK_M10,  S_MEAN_M10,
M_FULL, TRUE_CNT_FULL, FALSE_SUM_FULL, MAX_FALSE_FULL, TRUE_RANK_FULL, S_MEAN_FULL,
CHAR_TIME_SEC, COUNT_TIME_SEC, TOTAL_TIME_SEC
```

Счётчики (`TRUE_CNT`, `FALSE_SUM`, `MAX_FALSE`) — целые, это источник истины;
`S_MEAN` и остальные `S` из них однозначно пересчитываются.

## 5. Оценка масштаба

Узкое место — поиск `(A,B)`: `O(2^32)` на ключ, 99%+ времени. Подсчёт `S` для
всех трёх серий занимает ~1.5% и не зависит от их числа (один проход по парам).

Замер: `0.69` с/ключ на 10 потоках Apple M3 Pro (`≈6.5` CPU·с).

| Потоков | Время/ключ | 1000 ключей | 100000 ключей |
|---------|------------|-------------|----------------|
| 10 (ноутбук M3 Pro) | 0.69 с | ~12 мин | ~19 ч |
| 16 (сервер CPU) | ~0.41 с | ~7 мин | ~11 ч |
| GPU (RTX 4090) | ориентир десятки мс | минуты | часы |

## 6. Проверка GPU-бэкенда (если собрано с CUDA)

CUDA-код (`diff_char_cuda.cu`) написан по той же логике, что и CPU, но **не был
выполнен в среде разработки** (там нет GPU). Перед большим прогоном обязательно
сверьте GPU с CPU на одном ключе — `ALPHA_IN`, `BETA_OUT`, `DIFF_COUNT` должны
совпасть:

```bash
./build/diff_smean --fixed-key 0xDEADBEEF --backend cpu  --output-dir results/gpu_check_cpu
./build/diff_smean --fixed-key 0xDEADBEEF --backend cuda --output-dir results/gpu_check_gpu
diff <(cut -d, -f5-8 results/gpu_check_cpu/summary.csv) \
     <(cut -d, -f5-8 results/gpu_check_gpu/summary.csv) && echo "GPU == CPU"
nvidia-smi   # контроль загрузки GPU
```

В `run_config.txt` каждого прогона записаны `backend_mode` и `active_backend` —
по ним видно, считалось на CPU или на CUDA.

## 7. Резюме команд

```bash
bash tools/build_diff.sh                                # сборка
python3 scripts/validate_cipher.py                      # шифр == эталон
python3 verify_smean.py --key 0xDEADBEEF                # независимая проверка + разложение фона
bash run_smean.sh --count 1000 --threads 10             # прогон
python3 tools/summarize_smean.py results/smean/<run>/main   # пересчёт метрик
```
