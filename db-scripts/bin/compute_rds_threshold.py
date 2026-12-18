#!/usr/bin/env python3

from argparse import ArgumentParser
from collections.abc import Iterator
from pathlib import Path

import polars as pl
from xopen import xopen

PROTEIN_PENALTY: float = 0.0


def get_arguments():
    parser = ArgumentParser(description="Count .")

    parser.add_argument("--mps", type=str, help="Path to mps tsv.")
    parser.add_argument(
        "--plasmid_contigs",
        type=str,
        help="Path to artificial plasmid contig FASTA file.",
    )
    parser.add_argument(
        "--plasmid_faa",
        type=str,
        help="Path to artificial plasmid CDS predictions as FAA file.",
    )
    parser.add_argument(
        "--plasmid_hits", type=str, help="Path to plasmid diamond hits."
    )
    parser.add_argument(
        "--chromosome_contigs",
        type=str,
        help="Path to artificial chromosome contig FASTA file.",
    )
    parser.add_argument(
        "--chromosome_faa",
        type=str,
        help="Path to artificial chromosome CDS predictions as FAA file.",
    )
    parser.add_argument(
        "--chromosome_hits", type=str, help="Path to chromosome diamond hits."
    )
    parser.add_argument(
        "--threads", type=int, default=8, help="Number of threads to use."
    )
    args = parser.parse_args()
    return args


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


def calculate_contig_score(hits: dict[str, list[int | float]], protein_markers: dict[str, float], contig_type: int,
                           contig_path: Path, cdss_path: Path, hits_path: Path):
    hits_df: pl.DataFrame = pl.read_csv(
        hits_path, separator="\t", has_header=False, new_columns=["qseqid", "sseqid"]
    )

    num_orfs_all: dict[str, int] = {
        qseqid: count
        for qseqid, count in
        pl.DataFrame({"cdss": [
            header.lstrip('>').split(maxsplit=1)[0] for header, _ in parse_fasta(cdss_path)
        ]}).group_by('cdss').len().iter_rows(named=False)
    }

    for contig, _ in parse_fasta(contig_path):
        hits["type"].append(contig_type)
        num_orfs: int = num_orfs_all.get(contig, 0)
        if num_orfs == 0:
            hits["score"].append(PROTEIN_PENALTY)
        else:
            num_hits: int = 0
            score_sum: float = 0.0
            for _, sseqid in hits_df.filter(pl.col("qseqid") == contig).iter_rows(named=False):
                num_hits += 1
                score_sum += protein_markers.get(sseqid, PROTEIN_PENALTY)
            if num_hits < num_orfs:  # Does nothing since PROTEIN_PENALTY == 0
                score_sum += (num_orfs - num_hits) * PROTEIN_PENALTY
            hits["score"].append(score_sum / num_orfs)


def calculate_contig_score_vectorized(protein_marker_df: pl.DataFrame, contig_type: int,
                                      contig_path: Path, cdss_path: Path, hits_path: Path) -> pl.LazyFrame:
    contig_df: pl.LazyFrame = pl.scan_csv(
        contig_path,
        has_header=False,
        new_columns=["contig"]
    ).join(
        pl.scan_csv(
            cdss_path,
            has_header=False,
            new_columns=["cdss_hit"]
        ).with_columns(
            pl.col("cdss_hit").str.split(by="_").alias("splitted")
        ).with_columns(
            pl.col("splitted").list.slice(0, pl.col("splitted").list.len() - 1).list.join('_').alias("cdss")
        ).select("cdss").group_by('cdss').len().rename({"len": "num_orfs"}),
        how="left",
        left_on="contig",
        right_on="cdss",
    ).fill_null(0).join(
        pl.scan_csv(
            hits_path,
            separator="\t",
            has_header=False,
            new_columns=["qseqid_with_count", "sseqid"]
        ).with_columns(
            pl.col("qseqid_with_count").str.split(by="_").alias("splitted")
        ).with_columns(
            pl.col("splitted").list.slice(0, pl.col("splitted").list.len() - 1).list.join('_').alias("qseqid")
        ).select(["qseqid", "sseqid"]).join(
            protein_marker_df.lazy(),
            how="left",
            left_on="sseqid",
            right_on="prot_id",
        ).group_by("qseqid").agg(["rds"]),
        how="left",
        left_on="contig",
        right_on="qseqid",
    ).with_columns(
        pl.col("rds").list.len().fill_null(0).alias("num_hits"),
        pl.col("rds").list.sum().fill_null(0).alias("score_sum")
    ).select(
        ["contig", "num_orfs", "num_hits", "score_sum"]
    ).with_columns(
        pl.when(pl.col("num_orfs") == 0).then(
            pl.lit(PROTEIN_PENALTY)
        ).otherwise(
            (pl.col("score_sum") + ((pl.col("num_orfs") - pl.col("num_orfs")) * PROTEIN_PENALTY)) / pl.col("num_orfs")
        ).alias("mean_rds")
    ).select(
        ["contig", "num_orfs", "num_hits", "mean_rds"]
    )

    # print(contig_df.collect())

    return contig_df.with_columns(
        pl.lit(contig_type).alias("type")
    ).select(["type", "mean_rds"])


def main():
    args = get_arguments()

    mps_tsv: Path = Path(args.mps)
    plasmid_contigs_fna: Path = Path(args.plasmid_contigs)
    plasmid_cdss_faa: Path = Path(args.plasmid_faa)
    plasmid_tsv: Path = Path(args.plasmid_hits)
    chromosome_contigs_fna: Path = Path(args.chromosome_contigs)
    chromosome_cdsss_faa: Path = Path(args.chromosome_faa)
    chromosome_tsv: Path = Path(args.chromosome_hits)

    protein_marker_df: pl.DataFrame = pl.read_csv(
        mps_tsv,
        separator="\t",
        has_header=False,
        columns=[0, 3],
        new_columns=["prot_id", "function", "length", "rds"]
    )

    type_map: dict[str, int] = {'p': 1, 'c': 0}
    mean_rds_ldfs: list[pl.LazyFrame] = []
    for contig_type, contig_path, cdss_path, hits_path in zip(
            ("p", "c"),
            (plasmid_contigs_fna, chromosome_contigs_fna),
            (plasmid_cdss_faa, chromosome_cdsss_faa),
            (plasmid_tsv, chromosome_tsv),
    ):
        # calculate_contig_score(hits, protein_markers, type_map[contig_type], contig_path, cdss_path, hits_path)
        mean_rds_ldfs.append(
            calculate_contig_score_vectorized(protein_marker_df, type_map[contig_type], contig_path, cdss_path,
                                              hits_path)
        )

    score_df: pl.DataFrame = pl.concat(mean_rds_ldfs, rechunk=True).collect()
    cutoffs: pl.Series = pl.arange(-500, 101, 1, eager=True) / 10
    cutoff_cols: list[str] = [str(round(cutoff, 1)) for cutoff in cutoffs]

    tested_cutoffs_ldfs = [
        score_df.lazy().with_columns(
            pl.when(pl.col("mean_rds") >= cutoff).then(
                1
            ).otherwise(
                0
            ).alias(cutoff_cols[i])
        ).select(cutoff_cols[i])
        for i, cutoff in enumerate(cutoffs)
    ]

    cutoff_df: pl.DataFrame = pl.concat([score_df.lazy()] + tested_cutoffs_ldfs, how="horizontal").collect()

    # print(score_df)
    # print(cutoff_df)

    cutoff_metrics: list[pl.DataFrame] = pl.concat([
        cutoff_df.lazy().select(
            # 1 = plasmid, 0 = chromosome
            pl.col("type").filter((pl.col("type") == 1) & (pl.col(cutoff) == 1)).len().cast(pl.Float64).alias("tp"),
            pl.col("type").filter((pl.col("type") == 0) & (pl.col(cutoff) == 1)).len().cast(pl.Float64).alias("fp"),
            pl.col("type").filter((pl.col("type") == 1) & (pl.col(cutoff) == 0)).len().cast(pl.Float64).alias("fn"),
            pl.col("type").filter((pl.col("type") == 0) & (pl.col(cutoff) == 0)).len().cast(pl.Float64).alias("tn")
        ).with_columns(
            pl.lit(str(cutoff), dtype=pl.String).alias("cutoff"),
            mcc=(
                    ((pl.col("tp") * pl.col("tn")) - (pl.col("fp") * pl.col("fn"))) /
                    (
                            (pl.col("tp") + pl.col("fp")) *
                            (pl.col("tp") + pl.col("fn")) *
                            (pl.col("tn") + pl.col("fp")) *
                            (pl.col("tn") + pl.col("fn"))
                    ).sqrt()
            ),
            sensitivity=pl.col("tp") / (pl.col("tp") + pl.col("fn")),
            specificity=pl.col("tn") / (pl.col("tn") + pl.col("fp")),
            accuracy=(pl.col("tp") + pl.col("tn")) / (pl.col("tp") + pl.col("fp") + pl.col("tn") + pl.col("fn")),
            ppv=pl.col("tp") / (pl.col("tp") + pl.col("fp")),
            npv=(pl.col("tn") / (pl.col("tn") + pl.col("fn"))),
        ).select(
            ["cutoff", "mcc", "sensitivity", "specificity", "accuracy", "ppv", "npv", "tp", "tn", "fp", "fn"]
        )
        for cutoff in cutoff_cols
    ]).sink_csv(
        "rds-metrics.tsv",
        separator="\t"
    )  # .collect()

    # print(cutoff_metrics)


if __name__ == "__main__":
    main()
