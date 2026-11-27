"""Build script for misopy (Python 3) and the pysplicing C sampler extension."""
import glob
import os

from setuptools import Extension, setup

MISO_VERSION = "0.6.0.dev0"  # keep in sync with misopy/__init__.py

PYSPLICING_DIR = "pysplicing"
sources = (
    glob.glob(os.path.join(PYSPLICING_DIR, "src", "*.c"))
    + glob.glob(os.path.join(PYSPLICING_DIR, "src", "lapack", "*.c"))
    + glob.glob(os.path.join(PYSPLICING_DIR, "src", "f2c", "*.c"))
)
include_dirs = [
    os.path.join(PYSPLICING_DIR, "include"),
    os.path.join(PYSPLICING_DIR, "src", "lapack"),
    os.path.join(PYSPLICING_DIR, "src", "f2c"),
]
# Upstream probed for these with distutils.ccompiler.has_function; every C99
# libm provides them, so define them unconditionally.
defines = [(name, "1") for name in (
    "HAVE_RINTF", "HAVE_FINITE", "HAVE_EXPM1", "HAVE_RINT", "HAVE_LOG2",
    "HAVE_LOGBL", "HAVE_SNPRINTF", "HAVE_LOG1P", "HAVE_ROUND", "HAVE_FMIN")]

splicing_extension = Extension(
    "pysplicing.pysplicing",
    sorted(sources),
    include_dirs=include_dirs,
    define_macros=defines,
    # The f2c/LAPACK sources predate modern C; keep the build quiet.
    extra_compile_args=["-w", "-std=gnu89", "-Wno-implicit-function-declaration"],
)

setup(
    name="misopy",
    version=MISO_VERSION,
    description="Mixture of Isoforms model (MISO) for isoform quantitation using RNA-Seq",
    long_description=open("README").read(),
    author="Yarden Katz, Gabor Csardi",
    url="https://github.com/yarden/MISO",
    python_requires=">=3.9",
    ext_modules=[splicing_extension],
    package_dir={"pysplicing": "pysplicing/pysplicing"},
    packages=["misopy", "misopy.cli", "pysplicing"],
    package_data={"misopy": ["settings/miso_settings.txt"]},
    entry_points={
        "console_scripts": [
            # New single entry point with subcommands (also accepts legacy flags).
            "miso = misopy.cli.main:main",
            # Legacy entry points, kept for existing pipelines.
            "run_miso.py = misopy.run_miso:main",
            "summarize_miso = misopy.summarize_miso:main",
            "compare_miso = misopy.compare_miso:main",
            "index_gff = misopy.index_gff:main",
            "pe_utils = misopy.pe_utils:main",
            "exon_utils = misopy.exon_utils:main",
        ],
    },
    install_requires=["numpy", "scipy", "pysam"],
)
