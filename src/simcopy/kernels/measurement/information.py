"""Informação mútua (MI) e informação mútua generalizada (GMI)."""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from scipy.special import logsumexp
from ..common.mapping import constellation, map_bits

# Símbolos por bloco no cálculo das métricas: limita a matriz (n, M) na memória
CHUNK = 16384

@dataclass(frozen=True)
class InformationMeasurement:
    mi: float                     # informacao mutua [bits por simbolo, por polarizacao]
    gmi: float                    # informacao mutua generalizada [bits por simbolo, por polarizacao]
    mi_pol: tuple = ()
    gmi_pol: tuple = ()

def information_rates(received, sent, points, noise_variance: float | None = None,
                      chunk: int = CHUNK) -> tuple[float, float]:
    """(MI, GMI) em bits por símbolo, de símbolos recebidos e transmitidos (n,), para a constelação
    `points` na ordem do valor inteiro dos bits. `noise_variance`: variância do ruído complexo;
    None = medida, mean|y − x|².
    """
    y = np.asarray(received, dtype=complex)
    x = np.asarray(sent, dtype=complex)
    c = np.asarray(points, dtype=complex)
    m = c.size
    k = int(round(np.log2(m)))
    if 2 ** k != m:
        raise ValueError(f"constelacao de {m} pontos: precisa ser potencia de 2")
    s2 = float(np.mean(np.abs(y - x) ** 2)) if noise_variance is None else float(noise_variance)
    if s2 <= 0.0:
        return float(k), float(k)
    labels = ((np.arange(m)[:, None] >> np.arange(k - 1, -1, -1)) & 1).astype(bool)     # (M, k)
    index = np.argmin(np.abs(x[:, None] - c[None, :]), axis=1) if x.size <= chunk else None
    mi_loss, gmi_loss = 0.0, 0.0
    for start in range(0, y.size, chunk):
        yb, xb = y[start:start + chunk], x[start:start + chunk]
        metric = -np.abs(yb[:, None] - c[None, :]) ** 2 / s2                              # (n, M)
        own = -np.abs(yb - xb) ** 2 / s2
        mi_loss += float(np.sum(logsumexp(metric, axis=1) - own))
        sent_index = index[start:start + chunk] if index is not None else \
            np.argmin(np.abs(xb[:, None] - c[None, :]), axis=1)
        bits = labels[sent_index]                                                          # (n, k)
        for i in range(k):
            zero = logsumexp(metric[:, ~labels[:, i]], axis=1)
            one = logsumexp(metric[:, labels[:, i]], axis=1)
            llr = np.where(bits[:, i], one - zero, zero - one)       # a favor do bit transmitido
            gmi_loss += float(np.sum(np.logaddexp(0.0, -llr)))
    scale = 1.0 / (y.size * np.log(2.0))
    return k - mi_loss * scale, k - gmi_loss * scale

def measure_information(received, bits, modulation: str) -> InformationMeasurement:
    """MI e GMI de símbolos já normalizados e alinhados (n_pol, n) contra os bits transmitidos
    (n_pol, n·k), por polarização e na média das polarizações.
    """
    y = np.atleast_2d(np.asarray(received, dtype=complex))
    b = np.atleast_2d(np.asarray(bits)).astype(np.uint8)
    a = np.array([map_bits(row, modulation) for row in b])
    points = constellation(modulation)
    rates = [information_rates(y[p], a[p], points) for p in range(y.shape[0])]
    return InformationMeasurement(
        mi=float(np.mean([r[0] for r in rates])), gmi=float(np.mean([r[1] for r in rates])),
        mi_pol=tuple(float(r[0]) for r in rates), gmi_pol=tuple(float(r[1]) for r in rates))
