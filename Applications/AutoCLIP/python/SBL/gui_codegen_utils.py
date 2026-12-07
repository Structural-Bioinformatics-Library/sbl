"""Shared helper utilities for GUI code generators.

This module centralizes small helper functions used across code generator
backends, such as generating short unique IDs for variable names and sanitizing
arbitrary strings into Python-safe identifiers.
"""
from __future__ import annotations

import random
import re
import time


def generate_unique_id() -> str:
    """Generate a short unique identifier for variable names.

    The identifier combines the current microsecond timestamp (modulo
    1,000,000) with a random 4-digit suffix. This is not cryptographically
    secure and is intended only for avoiding collisions in generated code.

    Returns:
        A unique identifier string such as "123456_9876".
    """
    return f"{int(time.time() * 1000000) % 1000000:06d}_{random.randint(1000, 9999)}"


def sanitize_name(name: str) -> str:
    """Return a string sanitized for safe Python identifiers.

    Replaces non-word characters with underscores and guards against
    leading digits by prepending an underscore if needed.

    Args:
        name: Original, possibly unsafe name.

    Returns:
        A Python-safe identifier (lower fidelity but robust). If ``name`` is
        falsy, a default value like "group" is used.
    """
    return re.sub(r"\W|^(?=\d)", "_", name or "group")
