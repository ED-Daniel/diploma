"""
Мини-ГОСТ - учебный блочный шифр (сеть Фейстеля) на базе ГОСТ 28147-89.

Параметры:
    - блок:  16 бит  = (L, R), по 8 бит на полублок;
    - ключ:  32 бита = (K4 || K3 || K2 || K1), K4 — старший байт, K1 — младший;
    - раундов: 12;
    - раундовая функция g(k, x) = ROTL8( PI( (x + k) mod 256 ), 5 );
    - раундовое преобразование Фейстеля: (L, R) -> (R XOR g(k, L), L);
    - после 12 раундов выполняется финальная перестановка полублоков T: (L, R) -> (R, L).

Расписание раундовых ключей (12 раундов):
    K1, K2, K3, K4, K1, K2, K3, K4, K4, K3, K2, K1

Этот модуль — эталонная (медленная, но прозрачная) реализация. Используется
как «золотой стандарт» при проверке быстрого C-кода дифференциального анализа.
"""
from __future__ import annotations

# Две 4-битные подстановки (тетрадные). PI_HI применяется к старшей тетраде,
# PI_LO — к младшей. Значения согласованы с эталоном проекта.
PI_LO = [6, 8, 2, 3, 9, 10, 5, 12, 1, 14, 4, 7, 11, 13, 0, 15]
PI_HI = [12, 4, 6, 2, 10, 5, 11, 9, 14, 8, 13, 7, 0, 3, 15, 1]

# Расписание индексов раундовых подключей в массиве [K4, K3, K2, K1].
# Индекс 3 -> K1 (младший байт), индекс 0 -> K4 (старший байт).
ROUND_SCHEDULE = [3, 2, 1, 0, 3, 2, 1, 0, 0, 1, 2, 3]


def rotl8(value: int, shift: int) -> int:
    """Циклический сдвиг 8-битного слова влево."""
    value &= 0xFF
    shift &= 7
    return ((value << shift) | (value >> (8 - shift))) & 0xFF


def substitute(byte: int) -> int:
    """Тетрадная подстановка PI над одним байтом."""
    byte &= 0xFF
    hi = (byte >> 4) & 0x0F
    lo = byte & 0x0F
    return ((PI_HI[hi] & 0x0F) << 4) | (PI_LO[lo] & 0x0F)


def round_g(subkey: int, half: int) -> int:
    """Раундовая функция g(k, x) = ROTL8(PI((x + k) mod 256), 5)."""
    return rotl8(substitute((half + subkey) & 0xFF), 5)


def build_g_table() -> list:
    """Табулированная раундовая подстановка g(0, x) = ROTL8(PI(x), 5).

    Возвращает список из 256 значений: T[s] = ROTL8(PI(s), 5).
    В C-коде это массив PREP_PHASE_TABLE, а полная раундовая функция —
    ROUND_TABLE[k][x] = T[(x + k) mod 256].
    """
    return [rotl8(substitute(s), 5) for s in range(256)]


class MiniGost:
    """Эталонная реализация Мини-ГОСТ."""

    def __init__(self, pi_lo=None, pi_hi=None):
        self.pi_lo = list(PI_LO if pi_lo is None else pi_lo)
        self.pi_hi = list(PI_HI if pi_hi is None else pi_hi)
        self._check(self.pi_lo, "pi_lo")
        self._check(self.pi_hi, "pi_hi")

    @staticmethod
    def _check(sbox, name):
        if len(sbox) != 16 or sorted(sbox) != list(range(16)):
            raise ValueError(f"{name} должна быть перестановкой чисел 0..15")

    def _sub(self, byte):
        hi = (byte >> 4) & 0x0F
        lo = byte & 0x0F
        return ((self.pi_hi[hi] & 0x0F) << 4) | (self.pi_lo[lo] & 0x0F)

    def g(self, subkey, half):
        return rotl8(self._sub((half + subkey) & 0xFF), 5)

    @staticmethod
    def _subkeys(key32):
        k4 = (key32 >> 24) & 0xFF
        k3 = (key32 >> 16) & 0xFF
        k2 = (key32 >> 8) & 0xFF
        k1 = key32 & 0xFF
        table = [k4, k3, k2, k1]
        return [table[i] for i in ROUND_SCHEDULE]

    def encrypt_block(self, block, key32, rounds=12, final_swap=True):
        """Зашифровать 16-битный блок.

        rounds     — число раундов (для усечённой версии префикса);
        final_swap — применять ли финальную перестановку полублоков T.
        """
        left = (block >> 8) & 0xFF
        right = block & 0xFF
        for subkey in self._subkeys(key32)[:rounds]:
            left, right = (right ^ self.g(subkey, left)), left
        if final_swap:
            left, right = right, left
        return ((left & 0xFF) << 8) | (right & 0xFF)

    def decrypt_block(self, block, key32):
        left = (block >> 8) & 0xFF
        right = block & 0xFF
        left, right = right, left  # T^{-1} = T
        for subkey in reversed(self._subkeys(key32)):
            left, right = right, (self.g(subkey, right) ^ left)
        return ((left & 0xFF) << 8) | (right & 0xFF)

    def prefix_state(self, block, key32, rounds=10):
        """Состояние блока после `rounds` раундов БЕЗ финальной перестановки.

        Именно эту функцию (10 раундов) атакует дифференциальный метод:
        последние 2 раунда снимаются перебором двух подключей.
        """
        return self.encrypt_block(block, key32, rounds=rounds, final_swap=False)


if __name__ == "__main__":
    cipher = MiniGost()
    key = 0xA1B2C3D4
    block = 0x1234
    enc = cipher.encrypt_block(block, key)
    dec = cipher.decrypt_block(enc, key)
    print(f"key       = 0x{key:08X}")
    print(f"plain     = 0x{block:04X}")
    print(f"encrypted = 0x{enc:04X}")
    print(f"decrypted = 0x{dec:04X}")
    assert dec == block, "roundtrip failed"
    print("roundtrip OK")
