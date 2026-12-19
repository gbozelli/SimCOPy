"""Mapeamento de bits em símbolos e decisão: BPSK, QPSK, 16QAM e 64QAM."""
from __future__ import annotations
import numpy as np

BITS_PER_SYMBOL = {"BPSK": 1, "QPSK": 2, "16QAM": 4, "64QAM": 6}
PAM_BITS_PER_SYMBOL = {"OOK": 1, "PAM4": 2}   # IMDD: níveis entre 0 e 1 (pam_drive_levels)
BINARY_PER_QUADRATURE = ("BPSK", "QPSK")     # cada bit e uma decisao entre dois niveis
SQUARE_QAM = ("16QAM", "64QAM")              # grade quadrada com Gray por eixo
ROTATIONAL_SYMMETRY = {"BPSK": 2, "QPSK": 4, "16QAM": 4, "64QAM": 4}   # giros que repetem a constelacao

def gray_to_index(bits) -> np.ndarray:
    """Índice do nível (0 = mais baixo) de cada palavra de Gray refletido (n, k), bit mais
    significativo primeiro.
    """
    b = np.asarray(bits).astype(int)
    idx = np.zeros(b.shape[0], dtype=int)
    acc = np.zeros(b.shape[0], dtype=int)
    for j in range(b.shape[1]):               # binario: cada bit e o xor dos bits de Gray ate ele
        acc = acc ^ b[:, j]
        idx = (idx << 1) | acc
    return idx

def index_to_gray(index, k: int) -> np.ndarray:
    """Palavra de Gray (n, k) do índice do nível: o inverso de `gray_to_index`."""
    idx = np.asarray(index).astype(int)
    g = idx ^ (idx >> 1)
    return ((g[:, None] >> np.arange(k - 1, -1, -1)) & 1).astype(np.uint8)

def pam_levels(bits, k: int) -> np.ndarray:
    """Níveis de um eixo com 2^k níveis de Gray, de −1 a 1."""
    m = 2 ** k
    return (2.0 * gray_to_index(bits) - (m - 1)) / (m - 1)

def pam_decide(values, k: int) -> np.ndarray:
    """Índice do nível mais próximo num eixo com 2^k níveis de −1 a 1."""
    m = 2 ** k
    return np.clip(np.round((np.asarray(values) * (m - 1) + (m - 1)) / 2.0), 0, m - 1).astype(int)

def _check(name: str) -> int:
    if name not in BITS_PER_SYMBOL:
        raise ValueError(f"formato {name!r} sem mapeamento; disponiveis: {sorted(BITS_PER_SYMBOL)}")
    return BITS_PER_SYMBOL[name]

def constellation(name: str) -> np.ndarray:
    """Pontos da constelação, na ordem do valor inteiro dos bits de cada símbolo."""
    k = _check(name)
    bits = (np.arange(2 ** k)[:, None] >> np.arange(k - 1, -1, -1)) & 1
    return map_bits(bits.ravel(), name)

def map_bits(bits, name: str) -> np.ndarray:
    """Bits (0/1), `bits_per_symbol` por símbolo em sequência -> símbolos complexos."""
    k = _check(name)
    b = np.asarray(bits).astype(int)
    if b.size % k:
        raise ValueError(f"{b.size} bits nao formam simbolos de {k} bits ({name})")
    if name == "BPSK":
        return (1 - 2 * b).astype(complex)
    if name in SQUARE_QAM:
        b = b.reshape(-1, k)
        return pam_levels(b[:, :k // 2], k // 2) + 1j * pam_levels(b[:, k // 2:], k // 2)
    b = b.reshape(-1, 2)
    return (1 - 2 * b[:, 1]) + 1j * (1 - 2 * b[:, 0])

def demap(symbols, name: str) -> np.ndarray:
    """Decisão pelo ponto mais próximo: símbolos (n,) -> bits, na ordem de `map_bits`."""
    k = _check(name)
    s = np.asarray(symbols)
    if name == "BPSK":
        return (s.real < 0).astype(np.uint8)
    if name in SQUARE_QAM:
        h = k // 2
        return np.hstack([index_to_gray(pam_decide(s.real, h), h),
                          index_to_gray(pam_decide(s.imag, h), h)]).astype(np.uint8).ravel()
    return np.column_stack([s.imag < 0, s.real < 0]).astype(np.uint8).ravel()

def nearest_points(symbols, name: str) -> np.ndarray:
    """Ponto da constelação mais próximo de cada símbolo, para entrada de qualquer forma."""
    k = _check(name)
    s = np.asarray(symbols)
    if name in SQUARE_QAM:
        m = 2 ** (k // 2)
        level = lambda v: (2.0 * pam_decide(v, k // 2) - (m - 1)) / (m - 1)
        return level(s.real) + 1j * level(s.imag)
    sign = lambda v: np.where(v < 0, -1.0, 1.0)
    if name == "BPSK":
        return sign(s.real).astype(complex)
    return sign(s.real) + 1j * sign(s.imag)

def decision_components(symbols, bits, name: str) -> tuple[np.ndarray, np.ndarray]:
    """(valores, nível alto): a componente que decide cada bit e se o bit transmitido está no nível
    +1. Só BPSK e QPSK.
    """
    if name not in BINARY_PER_QUADRATURE:
        raise ValueError(f"{name}: o fator Q de decisao binaria so vale para {BINARY_PER_QUADRATURE}")
    s = np.asarray(symbols)
    b = np.asarray(bits).astype(int)
    if name == "BPSK":
        return s.real, b == 0
    b = b.reshape(-1, 2)
    return np.concatenate([s.imag, s.real]), np.concatenate([b[:, 0] == 0, b[:, 1] == 0])

def pam_drive_levels(bits, bits_per_symbol: int) -> np.ndarray:
    """Níveis em [0, 1] de um PAM de 2^bits_per_symbol níveis igualmente espaçados, escolhidos pelo
    código de Gray (PAM4: 00, 01, 11, 10, do mais baixo ao mais alto).
    """
    k = int(bits_per_symbol)
    b = np.asarray(bits).astype(int)
    if k == 1:
        return b.astype(float)
    if b.size % k:
        raise ValueError(f"{b.size} bits nao formam simbolos de {k} bits")
    return gray_to_index(b.reshape(-1, k)) / (2.0 ** k - 1.0)
