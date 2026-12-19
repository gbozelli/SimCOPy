"""Divisor e combinador de feixe por polarização (PBS e PBC)."""
from __future__ import annotations
import numpy as np

def axes_rotation(angle: float) -> np.ndarray:
    """Matriz de Jones que leva o campo (X, Y) aos eixos do componente, girados de `angle` [rad]."""
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, s], [-s, c]])

def port_matrix(extinction_ratio_db: float, insertion_loss_db: float) -> np.ndarray:
    """Cada porta leva o seu eixo e uma fração 10^(−ER/10) da potência do outro, e as duas perdem
    10^(−IL/10) da potência."""
    leak = np.sqrt(10.0 ** (-extinction_ratio_db / 10.0))
    t = 10.0 ** (-insertion_loss_db / 20.0)
    return t * np.array([[1.0, leak], [leak, 1.0]])

def split(field, angle: float, extinction_ratio_db: float,
          insertion_loss_db: float) -> np.ndarray:
    """PBS: campo (2, N) em X e Y -> as duas portas (2, N), nos eixos do componente."""
    m = port_matrix(extinction_ratio_db, insertion_loss_db) @ axes_rotation(angle)
    return m @ np.asarray(field)

def combine(ports, angle: float, extinction_ratio_db: float,
            insertion_loss_db: float) -> np.ndarray:
    """PBC: as duas portas (2, N) -> campo (2, N) em X e Y. É o caminho inverso do PBS."""
    m = axes_rotation(angle).T @ port_matrix(extinction_ratio_db, insertion_loss_db)
    return m @ np.asarray(ports)
