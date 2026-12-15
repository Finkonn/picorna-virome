"""
run_pipeline.py

Reads `selected_clusters.csv` from the script's directory, extracts the
unique cluster numbers, and for each cluster:
  1. extracts sequences from BOTH master FASTAs   -> cluster_fastas/cluster_<N>.{faa,fna}
  2. aligns the amino-acid sequences with MAFFT   -> aligned/cluster_<N>.aln.fasta
  3. builds a tree with IQ-TREE                   -> trees/cluster_<N>.treefile
"""

import os
import re
import subprocess
import sys
import time
from collections import defaultdict
import pandas as pd

APP_DIR = os.path.dirname(os.path.abspath(__file__))

SELECTED_CSV = os.path.join(APP_DIR, "selected_clusters.csv")
MASTER_FAA = os.path.join(
    APP_DIR,
    "all_pcr_sequences_together_aln_no_dupes_no_gaps_results_all_seqs.translated.faa",
)
MASTER_FNA = os.path.join(
    APP_DIR,
    "all_pcr_sequences_together_aln_no_dupes_no_gaps_results_all_seqs.fna",
)

# Work computer paths
MAFFT_EXE = r"C:\MALICHAVA\Tools\mafft-win\mafft.bat"
IQTREE_EXE = r"C:\MALICHAVA\Tools\iqtree-3.0.1\iqtree-3.0.1-Windows\bin\iqtree3.exe"

# Home computer paths
#MAFFT_EXE = r"C:\Users\Mate_\Downloads\Main\Tools\MAFFT\mafft-win\mafft.bat"
#IQTREE_EXE = r"C:\Users\Mate_\Downloads\Main\Tools\iqtree-3.0.1-Windows\bin\iqtree3.exe"

CLUSTER_FASTA_DIR = os.path.join(APP_DIR, "cluster_fastas")
ALIGNED_DIR = os.path.join(APP_DIR, "aligned")
TREE_DIR = os.path.join(APP_DIR, "trees")
LOG_DIR = os.path.join(APP_DIR, "logs")

THREADS = 4
MODEL = "MFP"
BOOTSTRAP = 1000
FORCE = False

SUFFIX_RE = re.compile(r"/\d+-seqs/\[\d+\]$")
YEAR_RE = re.compile(r"(\d{4})")

def strip_suffix(name):
    return SUFFIX_RE.sub("", name)

def fix_year(y):
    m = YEAR_RE.match(y)
    return m.group(1) if m else "NA"

def normalize(name):
    name = strip_suffix(name)
    parts = name.split("/")

    if len(parts) > 1 and (parts[0].startswith("SRR") or parts[0].startswith("ERR")):
        contig = parts[0] + "_" + parts[1]
        country = parts[2] if len(parts) > 2 else "NA"
        year = fix_year(parts[3]) if len(parts) > 3 else "NA"
        host = parts[4] if len(parts) > 4 else "NA"
        return "/".join([contig, country, year, host, "NA"])

    if len(parts) == 5:
        accession, country, a, b, virus = parts
        if YEAR_RE.match(b):
            year, host = b, a
        elif YEAR_RE.match(a):
            year, host = a, b
        else:
            year, host = "NA", a
        return "/".join([accession, country, fix_year(year), host, virus])

    if len(parts) == 7:
        accession, country, year, host, virus = (
            parts[0], parts[2], parts[3], parts[4], parts[6]
        )
        return "/".join([accession, country, fix_year(year), host, virus])

    return name

def run(cmd, log_path):
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    with open(log_path, "w") as log:
        log.write(f"$ {' '.join(cmd)}\n\n")
        log.flush()
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    return proc.returncode

def ensure_dirs():
    for d in (CLUSTER_FASTA_DIR, ALIGNED_DIR, TREE_DIR, LOG_DIR):
        os.makedirs(d, exist_ok=True)

def read_fasta_records(path):
    header = None
    seq_chunks = []
    with open(path, "r") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_chunks)
                header = line[1:]
                seq_chunks = []
            else:
                seq_chunks.append(line)
    if header is not None:
        yield header, "".join(seq_chunks)

def header_candidates(header):
    parts = header.split("/")
    cands = set()
    if parts:
        cands.add(parts[0])
    if len(parts) > 1:
        cands.add(parts[0] + "_" + parts[1])
    return cands

def load_cluster_members_from_df(df):
    """cluster_number -> {accession: member_norm}"""
    df = df.copy()
    df["cluster_number"] = df["cluster_number"].astype(int)
    df["accession"] = df["accession"].astype(str).str.strip()
    df["member_norm"] = df["member_norm"].astype(str).str.strip()

    out = defaultdict(dict)
    for cn, acc, nm in zip(df["cluster_number"], df["accession"], df["member_norm"]):
        if acc and acc.upper() != "NA":
            out[cn][acc] = nm
    return out

def extract_cluster(cn, members_by_cluster, fasta_path, outdir, ext):
    os.makedirs(outdir, exist_ok=True)
    wanted = members_by_cluster.get(cn, {})
    if not wanted:
        print(f"  [warn] no accessions in CSV for cluster {cn}")
        out_path = os.path.join(outdir, f"cluster_{cn}.{ext}")
        open(out_path, "w").close()
        return out_path

    acc_to_target = set(wanted.keys())
    hits = []
    seen_headers = set()
    matched_accs = set()

    for header, seq in read_fasta_records(fasta_path):
        if not seq or not seq.strip():
            continue
        matched_acc = None
        for cand in header_candidates(header):
            if cand in acc_to_target:
                matched_acc = cand
                break
        if matched_acc is None:
            continue
        if header in seen_headers:
            continue
        seen_headers.add(header)
        matched_accs.add(matched_acc)
        hits.append((wanted[matched_acc], seq))

    out_path = os.path.join(outdir, f"cluster_{cn}.{ext}")
    with open(out_path, "w") as fh:
        for norm_header, seq in hits:
            fh.write(f">{norm_header}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")

    missing = acc_to_target - matched_accs
    #print(f"  cluster {cn} (.{ext}): {len(hits)} sequence(s) -> {out_path}")
    if missing:
        for m in sorted(missing):
            print(f"      missing: {m}")
    return out_path

def extract_one(cn, members_by_cluster):
    faa = os.path.join(CLUSTER_FASTA_DIR, f"cluster_{cn}.faa")
    fna = os.path.join(CLUSTER_FASTA_DIR, f"cluster_{cn}.fna")
    if os.path.exists(faa) and os.path.exists(fna) and not FORCE:
        print(f"  [skip] cluster {cn}: both .faa and .fna exist")
        return faa, fna

    print(f"  [extract] cluster {cn} (.faa + .fna)")
    extract_cluster(cn, members_by_cluster, MASTER_FAA, CLUSTER_FASTA_DIR, "faa")
    extract_cluster(cn, members_by_cluster, MASTER_FNA, CLUSTER_FASTA_DIR, "fna")

    if not (os.path.exists(faa) and os.path.exists(fna)):
        raise RuntimeError(f"extraction failed for cluster {cn}")
    return faa, fna

def align_one(cn, fasta_path):
    out = os.path.join(ALIGNED_DIR, f"cluster_{cn}.aln.fasta")
    if os.path.exists(out) and not FORCE:
        print(f"  [skip] cluster {cn}: {out} exists")
        return out
    print(f"  [align]   cluster {cn}")
    cmd = [MAFFT_EXE, "--auto", "--thread", str(THREADS), fasta_path]
    log = os.path.join(LOG_DIR, f"cluster_{cn}.align.log")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as out_fh, open(log, "w") as log_fh:
        log_fh.write(f"$ {' '.join(cmd)} > {out}\n\n")
        log_fh.flush()
        proc = subprocess.run(cmd, stdout=out_fh, stderr=log_fh)
    if proc.returncode != 0:
        raise RuntimeError(f"MAFFT failed for cluster {cn} (see {log})")
    return out

def cleanup_tree_outputs(cn):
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

def tree_one(cn, aln_path):
    out = os.path.join(TREE_DIR, f"cluster_{cn}.treefile")
    if os.path.exists(out) and not FORCE:
        print(f"  [skip] cluster {cn}: {out} exists")
        cleanup_tree_outputs(cn)
        return out
    print(f"  [tree]    cluster {cn}")
    prefix = os.path.join(TREE_DIR, f"cluster_{cn}")
    cmd = [
        IQTREE_EXE,
        "-s", aln_path,
        "-m", MODEL,
        "-B", str(BOOTSTRAP),
        "-T", str(THREADS),
        "--prefix", prefix,
        "-redo",
    ]
    log = os.path.join(LOG_DIR, f"cluster_{cn}.iqtree.log")
    rc = run(cmd, log)
    if rc != 0 or not os.path.exists(out):
        raise RuntimeError(f"IQ-TREE failed for cluster {cn} (see {log})")
    cleanup_tree_outputs(cn)
    return out

def main():
    if not os.path.exists(SELECTED_CSV):
        print(f"ERROR: {SELECTED_CSV} not found.")
        sys.exit(1)

    df = pd.read_csv(SELECTED_CSV)
    if "cluster_number" not in df.columns:
        print(f"ERROR: {SELECTED_CSV} has no 'cluster_number' column.")
        sys.exit(1)

    clusters = sorted(set(df["cluster_number"].astype(int).tolist()))
    if not clusters:
        print("No clusters in selected_clusters.csv.")
        sys.exit(1)

    members_by_cluster = load_cluster_members_from_df(df)
    ensure_dirs()

    print(f"\nProcessing {len(clusters)} cluster(s): {clusters}\n")

    t0 = time.time()
    failures = []
    for cn in clusters:
        print(f"\n=== cluster {cn} ===")
        try:
            faa, fna = extract_one(cn, members_by_cluster)
            aln = align_one(cn, faa)
            tree = tree_one(cn, aln)
            print(f"  ✓ done: {tree}  (also wrote {fna})")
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