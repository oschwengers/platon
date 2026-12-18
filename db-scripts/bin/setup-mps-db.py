#!/usr/bin/env python3

import argparse
from pathlib import Path

from Bio import SeqIO
from scipy import stats
from xopen import xopen


def calc_rds_pval(
    abs_diff_mean: float,
    no_plasmids: int,
    plasmid_hits: int,
    no_chromosomes: int,
    chromosome_hits: int,
) -> tuple[float, float]:
    p_hit_frequency = plasmid_hits / no_plasmids
    c_hit_frequency = chromosome_hits / no_chromosomes
    hit_frequency_ratio = (
        (p_hit_frequency / (p_hit_frequency + c_hit_frequency)) - 0.5
    ) * 2
    _, p_value = stats.fisher_exact(
        [[plasmid_hits, chromosome_hits], [no_plasmids, no_chromosomes]],
        alternative="two-sided",
    )
    abs_diff_norm = abs(p_hit_frequency - c_hit_frequency) / abs_diff_mean
    rds = hit_frequency_ratio * (1 - p_value) * abs_diff_norm
    return rds, p_value


def get_arguments():
    parser = argparse.ArgumentParser(description="Calculate RDS and extract found MPS.")
    parser.add_argument(
        "--plasmids", action="store", help="Path to plasmid fasta file."
    )
    parser.add_argument(
        "--chromosomes", action="store", help="Path to chromosome fasta file."
    )
    parser.add_argument(
        "--counts", action="store", help="Path to protein hit counts tsv file."
    )
    parser.add_argument(
        "--cluster-seqs",
        action="store",
        dest="cluster_seqs",
        help="Path to UniRef90 fasta file.",
    )
    parser.add_argument(
        "--cluster-info",
        action="store",
        dest="cluster_info",
        help="Path to UniRef90 tsv file.",
    )
    parser.add_argument(
        "--threads",
        action="store",
        type=int,
        default=16,
        help="Number of threads to use.",
    )
    args = parser.parse_args()
    return args


def main():
    args = get_arguments()
    counts_path: Path = Path(args.counts).resolve()
    plasmids_path: Path = Path(args.plasmids).resolve()
    chromosomes_path: Path = Path(args.chromosomes).resolve()
    cluster_seqs_path: Path = Path(args.cluster_seqs).resolve()
    cluster_info_path: Path = Path(args.cluster_info).resolve()
    num_threads: int = int(args.threads)

    print("count plasmids...")
    no_plasmids: int = 0
    with xopen(plasmids_path) as fh:
        for _ in SeqIO.parse(fh, "fasta"):
            no_plasmids += 1
    print(f"\tplasmids found: {no_plasmids}")

    print("count chromosomes...")
    no_chromosomes: int = 0
    with xopen(chromosomes_path) as fh:
        for _ in SeqIO.parse(fh, "fasta"):
            no_chromosomes += 1
    print(f"\tchromosomes found: {no_chromosomes}")

    print("store UniRef90 cluster info...")
    clusters: dict[str, dict[str, str | int]] = {}
    with xopen(cluster_info_path) as fh:
        for line in fh:
            (identifier, product, length) = line.split("\t")
            clusters[identifier] = {
                "id": identifier,
                "product": product,
                "length": int(length),
            }
    print("\t...done")

    print("compute mean absolute hit frequency differences...")
    no_mps = 0
    abs_hit_freq_diff_sum = 0.0
    with xopen(counts_path) as fh:
        for line in fh:
            (identifier, plasmid_hits, chromosome_hits) = line.split("\t")
            plasmid_hits = int(plasmid_hits)
            chromosome_hits = int(chromosome_hits)
            if plasmid_hits > 0 or chromosome_hits > 0:
                abs_hit_freq_diff_sum += abs(
                    (plasmid_hits / no_plasmids) - (chromosome_hits / no_chromosomes)
                )
                no_mps += 1
    mahfd = abs_hit_freq_diff_sum / no_mps
    print(f"\tmean abs hit freq diff: {mahfd}")

    print("calculate RDS for all MPS...")
    i_hit = 0
    mpss: dict[str, dict[str, float | int | str]] = {}
    with xopen(counts_path) as fh:
        for i, line in enumerate(fh, start=1):
            (identifier, plasmid_hits, chromosome_hits) = line.split("\t")
            plasmid_hits = int(plasmid_hits)
            chromosome_hits = int(chromosome_hits)
            if plasmid_hits > 0 or chromosome_hits > 0:
                i_hit += 1
                mps = clusters[identifier]
                rds, p_value = calc_rds_pval(
                    mahfd, no_plasmids, plasmid_hits, no_chromosomes, chromosome_hits
                )
                mps["rds"] = rds
                mps["p_value"] = p_value
                mpss[identifier] = mps
            if (i % 1000000) == 0:
                print(f"\t... {i} processed")
    clusters.clear()

    print("write filtered MPS fasta and tsv files...")
    mpss = {k: v for k, v in mpss.items() if v["rds"] != 0.0}
    mps_fasta_path = Path("mps.faa.gz")
    mps_tsv_path = Path("mps.tsv.gz")
    mps_full_tsv_path = Path("mps.raw.tsv.gz")
    with (
        xopen(cluster_seqs_path) as cluster_in_fh,
        xopen(
            mps_fasta_path, mode="wt", threads=num_threads, compresslevel=9
        ) as mps_fasta_fh,
        xopen(
            mps_tsv_path, mode="wt", threads=num_threads, compresslevel=9
        ) as mps_tsv_fh,
        xopen(
            mps_full_tsv_path, mode="wt", threads=num_threads, compresslevel=9
        ) as mps_full_tsv_fh,
    ):
        for record in SeqIO.parse(cluster_in_fh, "fasta"):
            identifier = record.id
            if identifier in mpss:
                mps = mpss[identifier]
                mps_fasta_fh.write(f">{identifier}\n{record.seq}\n")
                mps_tsv_fh.write(
                    f"{identifier}\t{mps['product']}\t{mps['length']}\t{mps['rds']}\n"
                )
                mps_full_tsv_fh.write(
                    f"{identifier}\t{mps['product']}\t{mps['length']}\t{mps['p_value']}\t{mps['rds']}\n"
                )
    print("\t...done")


if __name__ == "__main__":
    main()
