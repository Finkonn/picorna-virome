"""
run_pipeline.py

End-to-end per-cluster pipeline:
  1. extract sequences from master FASTA        (get_cluster_seqs.py)
  2. align with MAFFT                          (mafft.bat)
  3. build tree with IQ-TREE                   (iqtree.exe)

Usage:
    python run_pipeline.py 5 12 34
    python run_pipeline.py --clusters-file clusters_to_run.txt
    python run_pipeline.py --clusters-file clusters_to_run.txt --force

    --force   re-run even if outputs exist
"""

import argparse
import os
import subprocess
import sys
import time

import pandas as pd

# ---- paths (edit if needed) ----
CSV          = "clusters_members_normalized.csv"
MASTER_FASTA = "all_pcr_sequences_together_aln_no_dupes_no_gaps_results_all_seqs.translated.faa"
#MAFFT_EXE    = r"C:\MALICHAVA\Tools\mafft-win\mafft.bat"          # or full path
#IQTREE_EXE   = r"C:\MALICHAVA\Tools\iqtree-3.0.1\iqtree-3.0.1-Windows\bin\iqtree3.exe"         # or full path

MAFFT_EXE = r"C:\Users\Mate_\Downloads\Main\Tools\MAFFT\mafft-win\mafft.bat"
IQTREE_EXE = r"C:\Users\Mate_\Downloads\Main\Tools\iqtree-3.0.1-Windows\bin\iqtree3.exe"

CLUSTER_FASTA_DIR = "cluster_fastas"
ALIGNED_DIR       = "aligned"
TREE_DIR          = "trees"
LOG_DIR           = "logs"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("clusters", nargs="*", type=int, help="Cluster numbers")
    p.add_argument("--clusters-file", default=None,
                   help="File with one cluster number per line")
    p.add_argument("--force", action="store_true",
                   help="Re-run even if outputs exist")
    p.add_argument("--threads", type=int, default=4,
                   help="Threads for MAFFT and IQ-TREE (default: 4)")
    p.add_argument("--model", default="MFP",
                   help="IQ-TREE model (-m). Default: MFP (ModelFinder)")
    p.add_argument("--bootstrap", type=int, default=1000,
                   help="UFBoot replicates (default: 1000)")
    return p.parse_args()


def run(cmd, log_path):
    """Run a command, tee stdout+stderr to log_path. Returns exit code."""
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    with open(log_path, "w") as log:
        log.write(f"$ {' '.join(cmd)}\n\n")
        log.flush()
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    return proc.returncode


def ensure_dirs():
    for d in (CLUSTER_FASTA_DIR, ALIGNED_DIR, TREE_DIR, LOG_DIR):
        os.makedirs(d, exist_ok=True)


def extract_one(cn, force):
    out = os.path.join(CLUSTER_FASTA_DIR, f"cluster_{cn}.fasta")
    if os.path.exists(out) and not force:
        print(f"  [skip] cluster {cn}: {out} exists")
        return out
    print(f"  [extract] cluster {cn}")
    cmd = [
        sys.executable, "get_cluster_seqs.py",
        "--csv", CSV,
        "--fasta", MASTER_FASTA,
        "--outdir", CLUSTER_FASTA_DIR,
        str(cn),
    ]
    log = os.path.join(LOG_DIR, f"cluster_{cn}.extract.log")
    rc = run(cmd, log)
    if rc != 0 or not os.path.exists(out):
        raise RuntimeError(f"extraction failed for cluster {cn} (see {log})")
    return out


def align_one(cn, fasta_path, force, threads):
    out = os.path.join(ALIGNED_DIR, f"cluster_{cn}.aln.fasta")
    if os.path.exists(out) and not force:
        print(f"  [skip] cluster {cn}: {out} exists")
        return out
    print(f"  [align]   cluster {cn}")
    cmd = [MAFFT_EXE, "--auto", "--thread", str(threads), fasta_path]
    log = os.path.join(LOG_DIR, f"cluster_{cn}.align.log")
    # mafft writes to stdout → redirect to the output file
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as out_fh, open(log, "w") as log_fh:
        log_fh.write(f"$ {' '.join(cmd)} > {out}\n\n")
        log_fh.flush()
        proc = subprocess.run(cmd, stdout=out_fh, stderr=log_fh)
    if proc.returncode != 0:
        raise RuntimeError(f"MAFFT failed for cluster {cn} (see {log})")
    return out

def cleanup_tree_outputs(cn):
    """Delete IQ-TREE intermediate files for cluster `cn`, keeping only
    trees/cluster_<cn>.treefile."""
    keep = f"cluster_{cn}.treefile"
    removed = []
    for fname in os.listdir(TREE_DIR):
        if not fname.startswith(f"cluster_{cn}."):
            continue
        if fname == keep:
            continue
        fpath = os.path.join(TREE_DIR, fname)
        try:
            if os.path.isfile(fpath) or os.path.islink(fpath):
                os.remove(fpath)
                removed.append(fname)
        except OSError as e:
            print(f"  [warn] could not remove {fpath}: {e}")
    if removed:
        print(f"  [cleanup] removed {len(removed)} IQ-TREE file(s): "
              f"{', '.join(sorted(removed))}")
        
def tree_one(cn, aln_path, force, threads, model, bootstrap):
    out = os.path.join(TREE_DIR, f"cluster_{cn}.treefile")
    if os.path.exists(out) and not force:
        print(f"  [skip] cluster {cn}: {out} exists")
        cleanup_tree_outputs(cn)
        return out
    print(f"  [tree]    cluster {cn}")
    prefix = os.path.join(TREE_DIR, f"cluster_{cn}")
    cmd = [
        IQTREE_EXE,
        "-s", aln_path,
        "-m", model,
        "-B", str(bootstrap),
        "-T", str(threads),
        "--prefix", prefix,
        "-redo" if force else "-redo",   # always -redo; IQ-TREE refuses otherwise
    ]
    log = os.path.join(LOG_DIR, f"cluster_{cn}.iqtree.log")
    rc = run(cmd, log)
    if rc != 0 or not os.path.exists(out):
        raise RuntimeError(f"IQ-TREE failed for cluster {cn} (see {log})")
    cleanup_tree_outputs(cn)
    return out


def main():
    args = parse_args()

    clusters = list(args.clusters)
    if args.clusters_file:
        with open(args.clusters_file) as f:
            clusters += [int(line.strip()) for line in f if line.strip().isdigit()]

    if not clusters:
        print("No clusters given. Pass numbers or --clusters-file.")
        sys.exit(1)

    clusters = sorted(set(clusters))
    ensure_dirs()

    print(f"\nProcessing {len(clusters)} cluster(s)\n")

    t0 = time.time()
    failures = []
    for cn in clusters:
        print(f"\n=== cluster {cn} ===")
        try:
            fasta = extract_one(cn, args.force)
            aln   = align_one(cn, fasta, args.force, args.threads)
            tree  = tree_one(cn, aln, args.force, args.threads,
                             args.model, args.bootstrap)
            print(f"  ✓ done: {tree}")
        except Exception as e:
            print(f"  ✗ FAILED: {e}")
            failures.append((cn, str(e)))

    dt = time.time() - t0
    print(f"\nFinished in {dt:.1f}s. "
          f"{len(clusters) - len(failures)} ok, {len(failures)} failed.")
    if failures:
        print("\nFailures:")
        for cn, msg in failures:
            print(f"  cluster {cn}: {msg}")


if __name__ == "__main__":
    main()