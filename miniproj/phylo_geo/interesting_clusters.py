"""
interesting_clusters.py

Rank clusters by spatio-temporal diversity using clusters_members_normalized.csv.

Usage:
    python interesting_clusters.py                       # top 20
    python interesting_clusters.py --top 50
    python interesting_clusters.py --min-countries 3 --min-years 3 --min-hosts 1
    python interesting_clusters.py --write clusters_to_run.txt
"""

import argparse
import math
from collections import Counter

import pandas as pd

DEFAULT_CSV = "clusters_members_normalized.csv"


def shannon_entropy(values):
    counts = Counter(v for v in values if v and v != "NA")
    total = sum(counts.values())
    if total == 0:
        return 0.0
    return -sum((c / total) * math.log(c / total) for c in counts.values())


def year_span(years):
    ys = [int(y) for y in years if str(y).isdigit()]
    return (max(ys) - min(ys)) if len(ys) >= 2 else 0


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--csv", default=DEFAULT_CSV)
    p.add_argument("--top", type=int, default=20)
    p.add_argument("--min-countries", type=int, default=2)
    p.add_argument("--min-years", type=int, default=2)
    p.add_argument("--min-hosts", type=int, default=1)
    p.add_argument("--min-seqs", type=int, default=4,
                   help="minimum sequences in cluster (default: 4)")
    p.add_argument("--write", default=None,
                   help="write cluster numbers (one per line) to this file")
    return p.parse_args()


def main():
    args = parse_args()

    df = pd.read_csv(args.csv)
    df["cluster_number"] = df["cluster_number"].astype(int)
    for col in ("country", "year", "host_names_normalized"):
        df[col] = df[col].astype(str).str.strip()

    rows = []
    for cn, sub in df.groupby("cluster_number"):
        n_seqs      = len(sub)
        countries   = sub["country"].replace("NA", pd.NA).dropna().tolist()
        years       = sub["year"].replace("NA", pd.NA).dropna().tolist()
        hosts       = sub["host_names_normalized"].replace("NA", pd.NA).dropna().tolist()

        n_countries = len(set(countries))
        n_years     = len(set(years))
        n_hosts     = len(set(hosts))
        h_country   = shannon_entropy(countries)
        y_span      = year_span(years)
        score       = n_countries * n_years * n_hosts * (1 + h_country)

        rows.append({
            "cluster_number": cn,
            "n_seqs":         n_seqs,
            "n_countries":    n_countries,
            "n_years":        n_years,
            "n_hosts":        n_hosts,
            "year_span":      y_span,
            "entropy_country": round(h_country, 2),
            "score":          round(score, 2),
        })

    res = pd.DataFrame(rows)

    # apply minimum thresholds
    res = res[
        (res["n_seqs"]       >= args.min_seqs) &
        (res["n_countries"]  >= args.min_countries) &
        (res["n_years"]      >= args.min_years) &
        (res["n_hosts"]      >= args.min_hosts)
    ].sort_values("score", ascending=False)

    print(f"\n=== Top {args.top} interesting clusters "
          f"(min {args.min_seqs} seqs, {args.min_countries} countries, "
          f"{args.min_years} years) ===\n")
    print(res.head(args.top).to_string(index=False))

    if args.write:
        cn_list = res.head(args.top)["cluster_number"].astype(int).tolist()
        with open(args.write, "w") as f:
            f.write("\n".join(str(cn) for cn in cn_list) + "\n")
        print(f"\nWrote {len(cn_list)} cluster numbers to {args.write}")


if __name__ == "__main__":
    main()