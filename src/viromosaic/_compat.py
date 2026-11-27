"""API-stability helpers: deprecations follow the policy in API_STABILITY.md."""
from __future__ import annotations

import functools
import warnings

__all__ = ["VIROMOSAICDeprecationWarning", "deprecated", "renamed_kwarg"]


class VIROMOSAICDeprecationWarning(FutureWarning):
    """Shown to end users by default (FutureWarning), unlike DeprecationWarning."""


def deprecated(since: str, removed_in: str, alternative: str | None = None):
    """Mark a public function as deprecated. It keeps working until ``removed_in``."""

    def deco(fn):
        msg = (f"{fn.__module__}.{fn.__qualname__} is deprecated since VIROMOSAIC {since} and will be removed "
               f"in {removed_in}." + (f" Use {alternative} instead." if alternative else ""))

        @functools.wraps(fn)
        def wrapper(*a, **k):
            warnings.warn(msg, VIROMOSAICDeprecationWarning, stacklevel=2)
            return fn(*a, **k)

        wrapper.__deprecated__ = msg
        wrapper.__doc__ = f".. deprecated:: {since}\n    {msg}\n\n" + (fn.__doc__ or "")
        return wrapper

    return deco


def renamed_kwarg(old: str, new: str, since: str, removed_in: str):
    """Accept ``old=`` as an alias of ``new=`` with a deprecation warning."""

    def deco(fn):
        @functools.wraps(fn)
        def wrapper(*a, **k):
            if old in k:
                if new in k:
                    raise TypeError(f"{fn.__qualname__}() got both {old!r} (deprecated) and {new!r}")
                warnings.warn(f"{fn.__qualname__}(): argument {old!r} is deprecated since {since} and will be removed "
                              f"in {removed_in}; use {new!r}.", VIROMOSAICDeprecationWarning, stacklevel=2)
                k[new] = k.pop(old)
            return fn(*a, **k)

        return wrapper

    return deco
