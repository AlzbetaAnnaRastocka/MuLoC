"""HapMap input/output helpers."""

import re

import pandas as pd


def read_hapmap_candidate_positions(hapmap_file, positions):
    """Read only HapMap rows whose position is in positions."""
    positions = {int(pos) for pos in positions}
    rows = []

    with open(hapmap_file, "r", encoding="utf-8") as handle:
        header = handle.readline().strip().split("\t")
        pos_index = header.index("pos")

        for line in handle:
            parts = line.strip().split("\t")
            pos = int(parts[pos_index])

            if pos in positions:
                rows.append(parts)

    return pd.DataFrame(rows, columns=header)


def chromosome_key_to_number(chromosome_key):
    match = re.search(r"Chr0*(\d+)", str(chromosome_key), re.IGNORECASE)

    if not match:
        raise ValueError(f"Cannot read chromosome number from region key: {chromosome_key}")

    return int(match.group(1))


def read_candidate_hapmaps(hapmap_files, candidates):
    hapmap_tables = []

    for chromosome_key, hapmap_file in hapmap_files.items():
        chromosome_number = chromosome_key_to_number(chromosome_key)
        chromosome_candidates = candidates[candidates["#CHROM"] == chromosome_number]
        positions = chromosome_candidates["POS"]

        if len(positions) == 0:
            continue

        hapmap_table = read_hapmap_candidate_positions(hapmap_file, positions)
        #hapmap_table["source_hapmap"] = str(hapmap_file)
        hapmap_tables.append(hapmap_table)

    if hapmap_tables:
        return pd.concat(hapmap_tables, ignore_index=True)

    return pd.DataFrame()
