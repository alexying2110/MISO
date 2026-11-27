"""Reproduce Python 2 behaviours that leak into MISO's output.

Upstream MISO ran on Python 2.7. A few of its results depend on interpreter
details that changed in Python 3; to keep output byte-identical to the
original these are emulated here, in one place:

* ``py2_dict_order``: the iteration order of a Python 2 ``dict`` keyed by
  ``str``. Paired-end reads reach the C sampler in the order of a dict keyed by
  read name (``sam_utils.pair_sam_reads``), and read order changes the MCMC
  trajectory.
* ``py2_round``: ``round()`` rounded halves away from zero in Python 2
  (Python 3 rounds half to even).
* ``py2_str_float``: ``str(float)`` printed 12 significant digits in Python 2.
"""
import math
from typing import Hashable, Iterable, List, Sequence

try:  # Rust implementation (repo/native); identical results, ~20x faster.
    from misopy import miso_native as _native
except ImportError:  # pragma: no cover
    _native = None

_MASK64 = (1 << 64) - 1
_PY2_DICT_MINSIZE = 8
_PERTURB_SHIFT = 5


def py2_str_hash(s: str) -> int:
    """CPython 2.7 ``hash(str)`` on a 64-bit build (no -R), as an unsigned int.

    Objects/stringobject.c:string_hash with _Py_HashSecret = {0, 0}.
    """
    data = s.encode("latin-1") if isinstance(s, str) else bytes(s)
    if not data:
        return 0
    x = (data[0] << 7) & _MASK64
    for byte in data:
        x = ((1000003 * x) & _MASK64) ^ byte
    x ^= len(data)
    if x == _MASK64:  # -1 is reserved for errors
        x = _MASK64 - 1
    return x


def _probe_insert(table: List, key, h: int, mask: int) -> None:
    """Insert ``key`` into the first free slot of its probe sequence
    (Objects/dictobject.c: lookdict_string / insertdict_clean)."""
    i = h & mask
    if table[i] is None:
        table[i] = key
        return
    perturb = h
    while True:
        i = ((i << 2) + i + perturb + 1) & _MASK64
        slot = i & mask
        if table[slot] is None:
            table[slot] = key
            return
        perturb >>= _PERTURB_SHIFT


def py2_dict_order(keys: Iterable[str]) -> List[str]:
    """Iteration order of a Python 2.7 dict built by inserting ``keys``.

    Uses the Rust implementation (misopy.miso_native) when it is built.
    """
    keys = list(keys)
    if _native is not None:
        return [keys[i] for i in _native.py2_dict_order(keys)]
    return py2_dict_order_python(keys)


def py2_dict_order_python(keys: Iterable[str]) -> List[str]:
    """Iteration order of a Python 2.7 dict built by inserting ``keys``.

    Duplicate keys are ignored after their first insertion (like re-assigning
    an existing key). Deleting keys later does not move the others, so the
    order of any surviving subset is this order filtered.
    """
    size = _PY2_DICT_MINSIZE
    table: List = [None] * size
    hashes = {}
    used = 0
    for key in keys:
        if key in hashes:
            continue
        h = py2_str_hash(key)
        hashes[key] = h
        _probe_insert(table, key, h, size - 1)
        used += 1
        # PyDict_SetItem: resize when fill*3 >= (mask+1)*2 (no dummies here,
        # so fill == used).
        if used * 3 >= size * 2:
            minused = (2 if used > 50000 else 4) * used
            new_size = _PY2_DICT_MINSIZE
            while new_size <= minused:
                new_size <<= 1
            new_table: List = [None] * new_size
            for old_key in table:
                if old_key is not None:
                    _probe_insert(new_table, old_key, hashes[old_key], new_size - 1)
            table, size = new_table, new_size
    return [key for key in table if key is not None]


def py2_round(x: float) -> float:
    """Python 2 ``round(x)``: nearest integer, halves away from zero."""
    r = round(x)
    if abs(x - math.trunc(x)) == 0.5:
        r = math.trunc(x) + math.copysign(1.0, x)
    return float(r)


def py2_str_float(x: float) -> str:
    """Python 2 ``str(float)`` (12 significant digits, ``'%.12g'``)."""
    s = "%.12g" % x
    if "." not in s and "e" not in s and "inf" not in s and "nan" not in s:
        s += ".0"
    return s


def ordered_subset(order: Sequence[Hashable], keep) -> List:
    """Items of ``order`` that are in ``keep`` (preserving ``order``)."""
    return [k for k in order if k in keep]
