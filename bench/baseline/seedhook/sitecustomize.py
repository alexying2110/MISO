# Golden-output harness for the ORIGINAL, unmodified MISO 0.5.4 (Python 2.7).
#
# Upstream MISO never seeds its RNG: pysplicing draws every random number from
# Python's `random` module, which is seeded from os.urandom at start-up, so two
# runs give different .miso files. To get reproducible golden outputs without
# touching the original code, this sitecustomize (put on PYTHONPATH only for
# baseline runs, active only when MISO_SEED is set) wraps
# MISOSampler.run_sampler and re-seeds `random` before each event:
#
#     random.seed(MISO_SEED * 2**32 + (crc32(event_id) & 0xffffffff))
#
# Per-event seeding makes the output independent of event order / batching,
# which is what the refactored code implements behind `--seed`.
#
# The patch is applied lazily by an import hook when misopy.miso_sampler is
# first imported (sys.argv is not available yet while site runs).
import os
import sys

_TARGET = "misopy.miso_sampler"


class _SeedHook(object):
    def __init__(self, base):
        self.base = base
        self.busy = False

    def find_module(self, name, path=None):
        if name == _TARGET and not self.busy:
            return self
        return None

    def load_module(self, name):
        import importlib
        import random
        import zlib
        self.busy = True
        try:
            mod = importlib.import_module(name)
        finally:
            self.busy = False
        orig = mod.MISOSampler.run_sampler
        base = self.base

        def run_sampler(self_, num_iters, reads, gene, *args, **kwargs):
            random.seed(base * 2 ** 32 + (zlib.crc32(gene.label) & 0xffffffff))
            return orig(self_, num_iters, reads, gene, *args, **kwargs)

        mod.MISOSampler.run_sampler = run_sampler
        sys.modules[name] = mod
        return mod


if os.environ.get("MISO_SEED") is not None:
    sys.meta_path.insert(0, _SeedHook(int(os.environ["MISO_SEED"])))
