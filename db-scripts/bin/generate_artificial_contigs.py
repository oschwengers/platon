#!/usr/bin/env python3

import argparse
import random
from collections.abc import Iterator
from pathlib import Path

from xopen import xopen

RANDOM_CONTIG_LENGTHS = [1000, 5000, 10000, 20000, 50000]  # 500,
SUBSEQUENCES_PER_LENGTH = 10


def parse_fasta(file_path: Path) -> Iterator[tuple[str, str]]:
    """
    Parse a fasta file and yield the headers and sequences.
    :param file_path:
    :return: (header, sequence)
    """
    header: str | None = None
    seqs: list[str] = []
    with xopen(file_path, mode="r") as f:
        for line in f:
            line: str = line.strip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seqs)
                    seqs = []
                header = line.lstrip(">")
            else:
                seqs.append(line)
        if header is not None and len(seqs) > 0:
            yield header, "".join(seqs)


def generate_subsequences(
        seq_type: str, header: str, seq: str, rng: random.Random
) -> Iterator[str]:
    for random_contig_length in RANDOM_CONTIG_LENGTHS:
        if len(seq) > random_contig_length:
            num_subsequences: int = min(
                SUBSEQUENCES_PER_LENGTH, len(seq) - random_contig_length + 1
            )
            for i, start_pos in enumerate(
                    rng.sample(
                        range(len(seq) - random_contig_length + 1), num_subsequences
                    ),
                    start=1,
            ):
                sub_seq = seq[start_pos: start_pos + random_contig_length]
                yield f">{seq_type}_{header}_{random_contig_length}_{i}\n{sub_seq}\n"
        else:
            yield f">{seq_type}_{header}_{random_contig_length}_1\n{seq}\n"


def get_arguments():
    parser = argparse.ArgumentParser(
        description="Generate artificial contigs from plasmid or chromosome FASTA files."
    )
    parser.add_argument(
        "--type",
        required=True,
        type=str,
        help="Type: plasmid or chromosome",
    )
    parser.add_argument(
        "--fasta",
        required=True,
        type=str,
        help="FASTA file with sequences",
    )
    parser.add_argument(
        "--output",
        default="artificial-contigs.fna.gz",
        help="Output file",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reproducible results",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=8,
        help="Number of threads to use.",
    )
    args = parser.parse_args()
    return args


def main() -> None:
    args = get_arguments()

    seq_type = args.type
    fasta_path = Path(args.fasta).resolve()
    output_path = Path(args.output).resolve()

    rng = random.Random(int(args.seed))

    with xopen(
            output_path, mode="wt", compresslevel=9, threads=int(args.threads)
    ) as out_file:
        for header, seq in parse_fasta(fasta_path):
            header = header.split(maxsplit=1)[0]
            for subsequence in generate_subsequences(seq_type, header, seq, rng):
                out_file.write(subsequence)


if __name__ == "__main__":
    main()
