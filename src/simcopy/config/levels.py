"""Nível de cada parâmetro da configuração, para a interface mostrar só o que convém.

Todo campo das classes de configuração leva o nível em `metadata["nivel"]`. O arquivo YAML
aceita todos os níveis: o nível só diz o que a interface mostra.
"""

from __future__ import annotations
from dataclasses import MISSING, Field, field, fields
from enum import Enum

KEY = "nivel"

class Level(str, Enum):
    BASIC = "basico"                 # o que o usuário muda em todo cenário
    ADVANCED = "avancado"            # o modelo de cada componente
    DEVELOPMENT = "desenvolvimento"  # só pelo arquivo: testes, validação e ajustes numéricos

def _field(level: Level, default, factory) -> Field:
    kw = {"metadata": {KEY: level}}
    if factory is not MISSING:
        return field(default_factory=factory, **kw)
    return field(default=default, **kw)

def basic(default=MISSING, *, factory=MISSING) -> Field:
    return _field(Level.BASIC, default, factory)

def advanced(default=MISSING, *, factory=MISSING) -> Field:
    return _field(Level.ADVANCED, default, factory)

def development(default=MISSING, *, factory=MISSING) -> Field:
    return _field(Level.DEVELOPMENT, default, factory)

def level(cls, name: str) -> Level:
    """Nível do campo `name` da classe (ou instância) de configuração `cls`."""
    for f in fields(cls):
        if f.name == name:
            return f.metadata[KEY]
    raise KeyError(f"{getattr(cls, '__name__', type(cls).__name__)} não tem o campo {name!r}.")

def fields_up_to(cls, top: Level) -> tuple[str, ...]:
    """Campos de `cls` que a interface mostra no nível `top` (o básico vem em todos)."""
    order = list(Level)
    return tuple(f.name for f in fields(cls)
                 if order.index(f.metadata[KEY]) <= order.index(top))
