#!/usr/bin/env python3

from argparse import ArgumentParser
from pathlib import Path

from xopen import xopen


def get_arguments():
    parser = ArgumentParser(
        description="Count the protein hits in plasmids an chromosomes."
    )
    parser.add_argument("--plasmid", type=str, help="Path to plasmid diamond hits.")
    parser.add_argument(
        "--chromosome", type=str, help="Path to chromosome diamond hits."
    )
    parser.add_argument(
        "--threads", type=int, default=8, help="Number of threads to use."
    )
    args = parser.parse_args()
    return args


def count_protein_hits(file_path: Path, protein_hits: dict[str, int]) -> dict[str, int]:
    with xopen(file_path, mode="rt") as infile:
        for line in infile:
            hit: str = line.strip()
            protein_hits.setdefault(hit, 0)
            protein_hits[hit] += 1
    return protein_hits


def main():
    args = get_arguments()
    plasmid_tsv: Path = Path(args.plasmid)
    chromosome_tsv: Path = Path(args.chromosome)

    plasmid_protein_hits: dict[str, int] = {}
    plasmid_protein_hits = count_protein_hits(plasmid_tsv, plasmid_protein_hits)

    chromosome_protein_hits: dict[str, int] = {}
    chromosome_protein_hits = count_protein_hits(
        chromosome_tsv, chromosome_protein_hits
    )

    prot_ids: set[str] = set(plasmid_protein_hits.keys()).union(
        set(chromosome_protein_hits.keys())
    )

    with xopen(
        Path("protein-hit-counts.tsv.gz"),
        mode="wt",
        compresslevel=9,
        threads=int(args.threads),
    ) as outfile:
        for prot_id in sorted(prot_ids):
            outfile.write(
                f"{prot_id}\t{plasmid_protein_hits.get(prot_id, 0)}\t{plasmid_protein_hits.get(prot_id, 0)}\n"
            )


if __name__ == "__main__":
    main()
