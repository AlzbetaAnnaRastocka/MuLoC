"""Bundled AccuCalc package."""

from pathlib import Path
import os
import tempfile


mpl_config_dir = Path(tempfile.gettempdir()) / "muloc_matplotlib"
mpl_config_dir.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(mpl_config_dir))
