# src/interferosim/_typing.py -- interferosim._typing (internal type aliases)
"""Internal type aliases for annotations (not part of the public API).

Version 1.0.8 (2026-12-26): first version (type hints for ty).
"""

from __future__ import annotations

from typing import TypeAlias

import numpy as np

#: A float or an array of floats: most physical quantities in the package
#: (hour angles, times, frequencies, uv coordinates) accept both.
FloatArray: TypeAlias = float | np.ndarray

__all__ = ["FloatArray"]
