"""`miso` — single entry point with subcommands.

    miso index        GFF3 events -> indexed events
    miso insert-dist  paired-end insert-length distribution (constitutive exons)
    miso run          Psi (MCMC) per event for one or more BAMs
    miso summarize    posterior mean + 95% credible interval per event
    miso compare      Bayes factors between two samples

The pre-0.6 flag interface (`miso --run ...`, `--compare-samples`,
`--summarize-samples`, `--view-gene`) and the separate scripts
(`summarize_miso`, `compare_miso`, `index_gff`, `pe_utils`, `run_miso.py`)
keep working; see docs/*.md.
"""
from __future__ import annotations

import argparse
import contextlib
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, List, Optional, Sequence, Tuple

from misopy.cli import common
from misopy.cli.common import OutputDir, warn, write_metadata

LEGACY_FLAGS = ("--run", "--compare-samples", "--summarize-samples", "--view-gene",
                "--version")
DEFAULT_SETTINGS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                "settings", "miso_settings.txt")
MAX_THREADS = 2  # be a good neighbour by default; raise with -t


# --------------------------------------------------------------------------- index

def is_index_dir(path: str) -> bool:
    """True for a directory produced by `miso index` / `index_gff`."""
    if not os.path.isdir(path):
        return False
    return any(os.path.isdir(os.path.join(path, d)) and
               any(f.endswith(".pickle") for f in os.listdir(os.path.join(path, d)))
               for d in os.listdir(path))


def build_index(gff: str, out_dir: str) -> str:
    """Index a GFF3 of events (quietly) and return the index directory."""
    from misopy import index_gff
    with open(os.devnull, "w") as devnull, contextlib.redirect_stdout(devnull):
        index_gff.index_gff(gff, out_dir)
    return out_dir


def cmd_index(args: argparse.Namespace) -> int:
    gffs = [p for p in common.expand_inputs(args.gff, (".gff", ".gff3"))
            if os.path.isfile(p)]
    if not gffs:
        sys.exit("miso index: no valid GFF3 inputs")
    with OutputDir(args.out) as out:
        write_metadata(out.path, "index", {"gff": gffs, "out": out.path})
        for gff in gffs:
            name = os.path.basename(gff).rsplit(".gff", 1)[0]
            dest = os.path.join(out.path, name) if len(gffs) > 1 else out.path
            build_index(gff, dest)
            warn("indexed %s -> %s" % (gff, dest))
    return 0


# --------------------------------------------------------------------- insert-dist

def read_insert_len_header(path: str) -> Tuple[float, float]:
    """(mean, sdev) from the header of a .insert_len file."""
    from misopy.pe_utils import parse_insert_len_params
    with open(path) as fh:
        params = parse_insert_len_params(fh.readline())
    return float(params["mean"]), float(params["sdev"])


def cmd_insert_dist(args: argparse.Namespace) -> int:
    from misopy import insert_len
    bams = common.valid_bams(args.bams)
    if not bams:
        sys.exit("miso insert-dist: no valid BAM inputs")
    with OutputDir(args.out) as out:
        write_metadata(out.path, "insert-dist", {
            "bams": bams, "const_exons": args.const_exons, "sd_max": args.sd_max,
            "out": out.path})
        for bam in bams:
            insert_len.compute_insert_len_file(bam, args.const_exons, out.path,
                                               sd_max=args.sd_max)
    return 0


# ----------------------------------------------------------------------------- run

_WORKER: Dict[str, object] = {}


def _init_worker(settings: str, log_path: str) -> None:
    """Pool initializer: load settings, send the chatty per-event output to a log."""
    from misopy.settings import Settings
    Settings.load(settings)
    log = open(log_path, "a", buffering=1)
    sys.stdout = log
    _WORKER["log"] = log


def _run_events(job: Tuple) -> int:
    """Run the sampler on a chunk of (event_id, index_file) pairs."""
    from misopy import run_miso
    events, bam, out_dir, read_len, overhang, paired_end, event_type, seed = job
    for event_id, index_file in events:
        run_miso.compute_gene_psi([event_id], index_file, bam, out_dir, read_len,
                                  overhang, paired_end=paired_end,
                                  event_type=event_type, seed=seed)
    return len(events)


def list_events(index_dir: str) -> List[Tuple[str, str]]:
    from misopy import gff_utils
    with open(os.devnull, "w") as devnull, contextlib.redirect_stdout(devnull):
        mapping = gff_utils.get_gene_ids_to_gff_index(index_dir)
    return sorted(mapping.items())


def chunk(items: Sequence, n: int) -> List[List]:
    size = max(1, -(-len(items) // n))
    return [list(items[i:i + size]) for i in range(0, len(items), size)]


def cmd_run(args: argparse.Namespace) -> int:
    bams = common.valid_bams(args.bams)
    if not bams:
        sys.exit("miso run: no valid BAM inputs")
    threads = max(1, args.threads)
    settings = os.path.abspath(args.settings)
    with OutputDir(args.out) as out:
        # Events: an existing index, or a GFF3 that we index into <out>/index.
        if is_index_dir(args.events):
            index_dir = os.path.abspath(args.events)
        elif os.path.isfile(args.events):
            index_dir = build_index(args.events, os.path.join(out.path, "index"))
        else:
            sys.exit("miso run: --events must be a GFF3 file or an index directory")
        events = list_events(index_dir)
        if not events:
            sys.exit("miso run: no events in %s" % index_dir)

        samples = []
        for bam in bams:
            info = common.sniff_bam(bam)
            read_len = args.read_len or info["read_len"]
            if not read_len:
                warn("miso run: skipping %s (cannot infer read length; use -r)" % bam)
                continue
            paired = info["paired"] if args.mode == "auto" else args.mode == "paired"
            paired_end = None
            if paired:
                if args.paired_end:
                    mean, sd = args.paired_end
                elif args.insert_dist:
                    mean, sd = read_insert_len_header(insert_dist_for(args.insert_dist, bam))
                elif args.const_exons:
                    from misopy import insert_len
                    path = insert_len.compute_insert_len_file(
                        bam, args.const_exons, os.path.join(out.path, "insert-dist"))
                    mean, sd = read_insert_len_header(path)
                else:
                    sys.exit("miso run: %s is paired-end; give --paired-end MEAN SD, "
                             "--insert-dist FILE|DIR or --const-exons GFF "
                             "(or --single-end)" % bam)
                # Legacy run_miso receives "%.1f"-formatted values (BUGS.md).
                paired_end = (float("%.1f" % mean), float("%.1f" % sd))
            name = os.path.basename(bam)[:-4]
            samples.append((name, bam, read_len, paired_end))

        write_metadata(out.path, "run", {
            "bams": bams, "events": args.events, "index": index_dir,
            "n_events": len(events), "genome": args.genome, "seed": args.seed,
            "threads": threads, "settings": settings, "overhang_len": args.overhang_len,
            "event_type": args.event_type,
            "samples": ["%s(read_len=%s,paired_end=%s)" % (n, r, p) for n, _, r, p in samples],
            "out": out.path})

        for name, bam, read_len, paired_end in samples:
            sample_dir = os.path.join(out.path, name) if len(samples) > 1 or args.per_sample_dirs \
                else out.path
            os.makedirs(os.path.join(sample_dir, "logs"), exist_ok=True)
            jobs = [(c, bam, sample_dir, read_len, args.overhang_len, paired_end,
                     args.event_type, args.seed) for c in chunk(events, threads * 8)]
            log = os.path.join(sample_dir, "logs", "run.log")
            done = 0
            with ProcessPoolExecutor(threads, initializer=_init_worker,
                                     initargs=(settings, log)) as pool:
                for n in pool.map(_run_events, jobs):
                    done += n
                    warn("  %s: %d/%d events" % (name, done, len(events)))
    return 0


def insert_dist_for(path: str, bam: str) -> str:
    """An .insert_len file, or the one for this BAM inside a directory."""
    if os.path.isdir(path):
        cand = os.path.join(path, os.path.basename(bam) + ".insert_len")
        if not os.path.isfile(cand):
            sys.exit("miso run: no %s in %s" % (os.path.basename(cand), path))
        return cand
    return path


# ----------------------------------------------------------- summarize / compare

def cmd_summarize(args: argparse.Namespace) -> int:
    from misopy.samples_utils import summarize_sampler_results
    dirs = [d for d in (os.path.abspath(p) for p in args.dirs) if os.path.isdir(d)]
    if not dirs:
        sys.exit("miso summarize: no MISO output directories given")
    with OutputDir(args.out) as out:
        write_metadata(out.path, "summarize", {"dirs": dirs, "out": out.path})
        for d in dirs:
            label = os.path.basename(os.path.normpath(d))
            dest = os.path.join(out.path, "%s.miso_summary" % label)
            with contextlib.redirect_stdout(sys.stderr):
                summarize_sampler_results(d, dest)
    return 0


def cmd_compare(args: argparse.Namespace) -> int:
    from misopy import hypothesis_test
    d1, d2 = (os.path.abspath(p) for p in args.dirs)
    for d in (d1, d2):
        if not os.path.isdir(d):
            sys.exit("miso compare: %s is not a directory" % d)
    with OutputDir(args.out) as out:
        write_metadata(out.path, "compare", {"sample1": d1, "sample2": d2,
                                             "labels": args.labels, "out": out.path})
        with contextlib.redirect_stdout(sys.stderr):
            hypothesis_test.output_samples_comparison(d1, d2, out.path,
                                                      sample_labels=args.labels)
    return 0


# ------------------------------------------------------------------------- parser

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="miso", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", metavar="<command>")

    s = sub.add_parser("index", help="index a GFF3 of alternative events")
    s.add_argument("gff", nargs="+", help="GFF3 file(s), globs or directories")
    s.add_argument("-o", "--out", help="output dir (default: ./<DATETIME>_miso)")
    s.set_defaults(func=cmd_index)

    s = sub.add_parser("insert-dist", help="insert-length distribution (paired-end)")
    s.add_argument("bams", nargs="+", help="BAM files, globs or directories")
    s.add_argument("-c", "--const-exons", required=True,
                   help="GFF of long constitutive exons (exon_utils --get-const-exons)")
    s.add_argument("-s", "--sd-max", type=float, default=2,
                   help="drop inserts beyond this many SDs (default: 2)")
    s.add_argument("-o", "--out", help="output dir (default: ./<DATETIME>_miso)")
    s.set_defaults(func=cmd_insert_dist)

    s = sub.add_parser("run", help="estimate Psi for every event")
    s.add_argument("bams", nargs="+", help="sorted, indexed BAMs, globs or directories")
    s.add_argument("-e", "--events", required=True, help="events GFF3 or index directory")
    s.add_argument("-r", "--read-len", type=int, help="read length (default: from BAM)")
    s.add_argument("-o", "--out", help="output dir (default: ./<DATETIME>_miso)")
    mode = s.add_mutually_exclusive_group()
    mode.add_argument("--paired", dest="mode", action="store_const", const="paired")
    mode.add_argument("--single-end", dest="mode", action="store_const", const="single")
    s.set_defaults(mode="auto")
    s.add_argument("-p", "--paired-end", nargs=2, type=float, metavar=("MEAN", "SD"),
                   help="insert length mean and SD")
    s.add_argument("-i", "--insert-dist", help=".insert_len file, or a directory of them")
    s.add_argument("-c", "--const-exons", help="constitutive exons GFF: compute insert dist")
    s.add_argument("-t", "--threads", type=int, default=1,
                   help="worker processes (default: 1)")
    s.add_argument("-s", "--seed", type=int, default=0,
                   help="base RNG seed; per-event seed = seed*2^32 + crc32(event) (default: 0)")
    s.add_argument("-g", "--genome", type=common.normalize_genome,
                   help="genome of BAMs/events (recorded in metadata)")
    s.add_argument("--overhang-len", type=int, default=1,
                   help="min. overhang on junctions (default: 1)")
    s.add_argument("--event-type", help="put .miso files in <out>/<event-type>/<chrom>/")
    s.add_argument("--settings", default=DEFAULT_SETTINGS,
                   help="MISO settings file (sampler iterations etc.)")
    s.add_argument("--per-sample-dirs", action="store_true",
                   help="use <out>/<sample>/ even for a single BAM")
    s.set_defaults(func=cmd_run)

    s = sub.add_parser("summarize", help="posterior mean and 95%% CI per event")
    s.add_argument("dirs", nargs="+", help="`miso run` sample directories")
    s.add_argument("-o", "--out", help="output dir (default: ./<DATETIME>_miso)")
    s.set_defaults(func=cmd_summarize)

    s = sub.add_parser("compare", help="Bayes factors between two samples")
    s.add_argument("dirs", nargs=2, metavar="DIR", help="two `miso run` sample directories")
    s.add_argument("-l", "--labels", nargs=2, metavar=("L1", "L2"), help="sample labels")
    s.add_argument("-o", "--out", help="output dir (default: ./<DATETIME>_miso)")
    s.set_defaults(func=cmd_compare)
    return p


def main(argv: Optional[List[str]] = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] in LEGACY_FLAGS:
        warn("miso: legacy flag interface (%s) is deprecated; see `miso -h`." % argv[0])
        from misopy import miso as legacy
        sys.argv = ["miso"] + argv
        return legacy.main() or 0
    parser = build_parser()
    if not argv:
        parser.print_usage(sys.stderr)
        warn("commands: index, insert-dist, run, summarize, compare  (miso <command> -h)")
        return 1
    args = parser.parse_args(argv)
    if args.command == "run" and args.threads > MAX_THREADS:
        warn("miso run: note: %d worker processes requested" % args.threads)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
