"""Phenotype table loading."""

import pandas as pd
from pathlib import Path

def read_phenotype(file_path):
    file = Path(file_path).expanduser()
    phenotype = pd.read_csv(file, sep = "\t")

    return phenotype
