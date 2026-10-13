"""Валидация шифра: сверка с эталоном примера и проверка обратимости."""
import importlib.util
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from minigost import MiniGost, build_g_table  # noqa: E402

# Эталонная таблица g(0,x) = ROTL8(PI(x),5) из C-кода примера (PREP_PHASE_TABLE).
REFERENCE_G_TABLE = [
    216, 25, 88, 120, 57, 89, 184, 153, 56, 217, 152, 248, 121, 185, 24, 249,
    200, 9, 72, 104, 41, 73, 168, 137, 40, 201, 136, 232, 105, 169, 8, 233,
    204, 13, 76, 108, 45, 77, 172, 141, 44, 205, 140, 236, 109, 173, 12, 237,
    196, 5, 68, 100, 37, 69, 164, 133, 36, 197, 132, 228, 101, 165, 4, 229,
    212, 21, 84, 116, 53, 85, 180, 149, 52, 213, 148, 244, 117, 181, 20, 245,
    202, 11, 74, 106, 43, 75, 170, 139, 42, 203, 138, 234, 107, 171, 10, 235,
    214, 23, 86, 118, 55, 87, 182, 151, 54, 215, 150, 246, 119, 183, 22, 247,
    210, 19, 82, 114, 51, 83, 178, 147, 50, 211, 146, 242, 115, 179, 18, 243,
    220, 29, 92, 124, 61, 93, 188, 157, 60, 221, 156, 252, 125, 189, 28, 253,
    208, 17, 80, 112, 49, 81, 176, 145, 48, 209, 144, 240, 113, 177, 16, 241,
    218, 27, 90, 122, 59, 91, 186, 155, 58, 219, 154, 250, 123, 187, 26, 251,
    206, 15, 78, 110, 47, 79, 174, 143, 46, 207, 142, 238, 111, 175, 14, 239,
    192, 1, 64, 96, 33, 65, 160, 129, 32, 193, 128, 224, 97, 161, 0, 225,
    198, 7, 70, 102, 39, 71, 166, 135, 38, 199, 134, 230, 103, 167, 6, 231,
    222, 31, 94, 126, 63, 95, 190, 159, 62, 223, 158, 254, 127, 191, 30, 255,
    194, 3, 66, 98, 35, 67, 162, 131, 34, 195, 130, 226, 99, 163, 2, 227,
]


def load_reference_module():
    """Пробуем подгрузить эталонный minigost.py примера, если он рядом."""
    for cand in [
        "/mnt/user-data/uploads/diploma/example/minigost.py",
    ]:
        if os.path.exists(cand):
            spec = importlib.util.spec_from_file_location("ref_minigost", cand)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            return mod
    return None


def main():
    cipher = MiniGost()

    # 1. Таблица g(0,x)
    assert build_g_table() == REFERENCE_G_TABLE, "g-таблица не совпадает с эталоном"
    print("[1] g-таблица (ROTL8(PI(x),5)) совпадает с PREP_PHASE_TABLE примера: OK")

    # 2. Обратимость шифрования на всём пространстве блоков для случайного ключа
    rng = random.Random(2024)
    for _ in range(20):
        key = rng.randint(0, 0xFFFFFFFF)
        bad = 0
        for block in range(0x10000):
            if cipher.decrypt_block(cipher.encrypt_block(block, key), key) != block:
                bad += 1
        assert bad == 0
    print("[2] Обратимость enc/dec для 20 ключей на всех 65536 блоках: OK")

    # 3. Сверка с эталонным minigost.py примера (если доступен)
    ref = load_reference_module()
    if ref is not None:
        RefCipher = ref.MiniGost
        refc = RefCipher()
        mism = 0
        for _ in range(5000):
            key = rng.randint(0, 0xFFFFFFFF)
            block = rng.randint(0, 0xFFFF)
            if cipher.encrypt_block(block, key) != refc.encrypt_block(block, key):
                mism += 1
        assert mism == 0, f"расхождений с эталоном: {mism}"
        print("[3] Совпадение шифртекста с эталонным minigost.py примера (5000 проб): OK")
    else:
        print("[3] Эталонный minigost.py примера не найден рядом — пропуск сверки")

    # 4. Ключ восстановления 0xDEADBEEF — демонстрация
    key = 0xDEADBEEF
    demo = {b: cipher.encrypt_block(b, key) for b in [0x0000, 0x1234, 0xFFFF]}
    print("[4] Пример шифрования ключом 0xDEADBEEF:",
          ", ".join(f"0x{b:04X}->0x{c:04X}" for b, c in demo.items()))

    print("\nВСЕ ПРОВЕРКИ ПРОЙДЕНЫ")


if __name__ == "__main__":
    main()
