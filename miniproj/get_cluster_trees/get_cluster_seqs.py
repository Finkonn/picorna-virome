"""
get_cluster_seqs.py

Usage:
    python get_cluster_seqs.py 12 34 56
    python get_cluster_seqs.py --csv clusters_members_normalized.csv \
                                    --faa all_pcr_sequences_together_aln_no_dupes_no_gaps_results_all_seqs.translated.faa \
                                    --fna all_pcr_sequences_together_aln_no_dupes_no_gaps_results_all_seqs.fna \
                                    12 34 56
    python get_cluster_seqs.py --list          # show all cluster numbers
    python get_cluster_seqs.py --all           # extract every cluster

Extracts from BOTH the amino-acid FASTA and the nucleotide FASTA by default.
Output: two files per cluster in ./cluster_fastas/:
    cluster_<N>.faa   (amino acid)
    cluster_<N>.fna   (nucleotide)
Headers are rewritten to the normalized format:
    accession/country/year/host/virus
"""

import argparse
import os
import re
from collections import defaultdict

import pandas as pd

DEFAULT_CSV       = "clusters_members_normalized.csv"
DEFAULT_FAA_FASTA = "all_pcr_sequences_together_aln_no_dupes_no_gaps_results_all_seqs.translated.faa"
DEFAULT_FNA_FASTA = "all_pcr_sequences_together_aln_no_dupes_no_gaps_results_all_seqs.fna"
OUT_DIR           = "cluster_fastas"

# must match the pipeline's normalize() rules
SUFFIX_RE = re.compile(r"/\d+-seqs/\[\d+\]$")
YEAR_RE   = re.compile(r"(\d{4})")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("clusters", nargs="*", type=int,
                   help="Cluster number(s) to extract")
    p.add_argument("--csv", default=DEFAULT_CSV,
                   help=f"Path to normalized CSV (default: {DEFAULT_CSV})")
    p.add_argument("--faa", default=DEFAULT_FAA_FASTA,
                   help=f"Path to amino-acid FASTA (default: {DEFAULT_FAA_FASTA})")
    p.add_argument("--fna", default=DEFAULT_FNA_FASTA,
                   help=f"Path to nucleotide FASTA (default: {DEFAULT_FNA_FASTA})")
    p.add_argument("--outdir", default=OUT_DIR,
                   help=f"Output directory (default: {OUT_DIR}/)")
    p.add_argument("--list", action="store_true",
                   help="List available cluster numbers and exit")
    p.add_argument("--all", action="store_true",
                   help="Extract every cluster")
    return p.parse_args()


def load_cluster_members(csv_path):
    """Return dict: cluster_number -> dict of accession -> member_norm."""
    df = pd.read_csv(csv_path, usecols=["cluster_number", "accession", "member_norm"])
    df["cluster_number"] = df["cluster_number"].astype(int)
    df["accession"]    = df["accession"].astype(str).str.strip()
    df["member_norm"]  = df["member_norm"].astype(str).str.strip()
    out = defaultdict(dict)
    for cn, acc, norm in zip(df["cluster_number"], df["accession"], df["member_norm"]):
        if acc and acc.upper() != "NA":
            out[cn][acc] = norm
    return out


def read_fasta_records(path):
    """Yield (header, sequence). Header is the full description line
    (without leading '>'), sequence is the concatenated body."""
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
    """All plausible accession strings a header could map to."""
    parts = header.split("/")
    cands = set()
    if parts:
        cands.add(parts[0])
    if len(parts) > 1:
        cands.add(parts[0] + "_" + parts[1])
    return cands


# ---------- inline copy of the pipeline's normalize() ----------
def strip_suffix(name):
    return SUFFIX_RE.sub("", name)


def fix_year(y):
    m = YEAR_RE.match(y)
    return m.group(1) if m else "NA"


def normalize(name):
    """Same output format as the pipeline's normalize()."""
    name = strip_suffix(name)
    parts = name.split("/")

    if len(parts) > 1 and (parts[0].startswith("SRR") or parts[0].startswith("ERR")):
        contig  = parts[0] + "_" + parts[1]
        country = parts[2] if len(parts) > 2 else "NA"
        year    = fix_year(parts[3]) if len(parts) > 3 else "NA"
        host    = parts[4] if len(parts) > 4 else "NA"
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
        accession, country, year, host, virus = parts[0], parts[2], parts[3], parts[4], parts[6]
        return "/".join([accession, country, fix_year(year), host, virus])

    return name


def extract(clusters, members_by_cluster, fasta_path, outdir, ext="faa"):
    """Extract the requested clusters from `fasta_path` into
    `outdir` as cluster_<N>.<ext>."""
    os.makedirs(outdir, exist_ok=True)

    wanted = {cn: members_by_cluster.get(cn, {}) for cn in clusters}
    empty_clusters = [cn for cn, d in wanted.items() if not d]
    if empty_clusters:
        print(f"[warn] no accessions found in CSV for cluster(s): {empty_clusters}")

    # accession -> list of (cluster_number, member_norm)
    acc_to_targets = defaultdict(list)
    for cn, d in wanted.items():
        for acc, norm in d.items():
            acc_to_targets[acc].append((cn, norm))

    hits          = defaultdict(list)   # cn -> [(norm_header, seq)]
    seen_headers  = defaultdict(set)    # cn -> set of original headers already added
    seen_accs     = defaultdict(set)    # cn -> set of accessions matched
    n_empty_skipped = 0
    n_dup_skipped   = 0

    for header, seq in read_fasta_records(fasta_path):
        if not seq or not seq.strip():
            n_empty_skipped += 1
            continue

        for cand in header_candidates(header):
            if cand not in acc_to_targets:
                continue
            for cn, norm in acc_to_targets[cand]:
                if header in seen_headers[cn]:
                    n_dup_skipped += 1
                    continue
                seen_headers[cn].add(header)
                seen_accs[cn].add(cand)
                hits[cn].append((norm, seq))

    if n_empty_skipped:
        print(f"[info] skipped {n_empty_skipped} empty-sequence record(s)")
    if n_dup_skipped:
        print(f"[info] skipped {n_dup_skipped} duplicate header(s)")

    for cn in clusters:
        records = hits.get(cn, [])
        out_path = os.path.join(outdir, f"cluster_{cn}.{ext}")
        with open(out_path, "w") as fh:
            for norm_header, seq in records:
                fh.write(f">{norm_header}\n")
                for i in range(0, len(seq), 80):
                    fh.write(seq[i:i + 80] + "\n")
        wanted_accs = set(wanted[cn].keys())
        missing = wanted_accs - seen_accs.get(cn, set())
        status = f"{len(records)} sequence(s)"
        if missing:
            status += f", {len(missing)} accession(s) NOT found in FASTA"
        print(f"  cluster {cn} (.{ext}): {status} -> {out_path}")
        if missing:
            for m in sorted(missing):
                print(f"      missing: {m}")


def main():
    args = parse_args()

    if args.list:
        members = load_cluster_members(args.csv)
        for cn in sorted(members):
            print(f"  cluster {cn}: {len(members[cn])} accessions")
        return

    if args.all:
        targets = sorted(load_cluster_members(args.csv).keys())
    elif args.clusters:
        targets = args.clusters
    else:
        print("Nothing to do. Pass cluster number(s), --all, or --list.")
        return

    print(f"Loading {args.csv} ...")
    members = load_cluster_members(args.csv)

    print(f"Extracting {len(targets)} cluster(s) from amino-acid FASTA ...")
    extract(targets, members, args.faa, args.outdir, ext="faa")

    print(f"Extracting {len(targets)} cluster(s) from nucleotide FASTA ...")
    extract(targets, members, args.fna, args.outdir, ext="fna")

    print("Done.")


if __name__ == "__main__":
    main()