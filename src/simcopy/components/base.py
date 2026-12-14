"""Contrato de bloco: configuração no construtor e processo em __call__(x, ctx)."""
from __future__ import annotations
from typing import Any, Protocol, runtime_checkable
from ..core.context import SimContext

@runtime_checkable
class Block(Protocol):
    def __call__(self, x: Any, ctx: SimContext) -> Any: ...
