"""Python bindings to the C MISO sampler (libsplicing).

The compiled extension is ``pysplicing.pysplicing``; everything is re-exported
here. Random numbers come from a native, CPython-compatible Mersenne Twister:
``seed_like_python(n)`` puts it in exactly the state ``random.seed(n)`` would
put CPython's generator in, so sampler output matches upstream MISO, which
drew from Python's ``random`` module.
"""
from .pysplicing import *  # noqa: F401,F403
from .pysplicing import seed as _seed_words

MISO_START_AUTO = 0
MISO_START_UNIFORM = 1
MISO_START_RANDOM = 2
MISO_START_GIVEN = 3
MISO_START_LINEAR = 4
# stop after fixed no. iterations
MISO_STOP_FIXEDNO = 0
MISO_STOP_CONVERGENT_MEAN = 1
# various algorithms
MISO_ALGO_REASSIGN = 0
MISO_ALGO_MARGINAL = 1
MISO_ALGO_CLASSES = 2


def seed_like_python(n: int) -> None:
    """Seed the sampler RNG exactly like ``random.seed(n)`` for an int ``n``.

    CPython splits ``abs(n)`` into 32-bit words (least significant first) and
    feeds them to MT19937 ``init_by_array``; ``0`` becomes the key ``[0]``.
    """
    n = abs(int(n))
    words = []
    while n:
        words.append(n & 0xFFFFFFFF)
        n >>= 32
    _seed_words(tuple(words) if words else (0,))
