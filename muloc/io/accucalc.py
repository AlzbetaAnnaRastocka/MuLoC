"""AccuCalc result parsing helpers."""

from pathlib import Path

import pandas as pd


def read_accucalc_results(file_paths):
    """Read one or more AccuCalc CSV files and combine them into one table."""
    if isinstance(file_paths, (str, Path)):
        file_paths = [file_paths]

    tables = []

    for file_path in file_paths:
        file_path = Path(file_path).expanduser()
        table = pd.read_csv(file_path)
        #table["source_file"] = str(file_path)
        tables.append(table)

    if len(tables) == 0:
        return pd.DataFrame()

    return pd.concat(tables, ignore_index=True)
