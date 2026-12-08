"""FastAPI application and routes (lazy exports to avoid pulling web deps into chemistry workers)."""

from typing import Any

__all__ = ["app", "run"]


def __getattr__(name: str) -> Any:
    if name in ("app", "run"):
        from moleculens.api import main

        return getattr(main, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
