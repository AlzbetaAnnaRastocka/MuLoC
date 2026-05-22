"""Output path planning for MuLoC pipeline projects."""

from pathlib import Path


def make_safe_project_name(project_name):
    """Convert a project name into a safe folder name."""
    safe_name = str(project_name).strip().replace(" ", "_")
    safe_name = "".join(character for character in safe_name if character.isalnum() or character in "_-." )
    return safe_name or "muloc_project"


def plan_output_paths(config, base_dir=None):
    """Create a dictionary with all planned output paths."""
    if base_dir is None:
        base_dir = Path.cwd()
    else:
        base_dir = Path(base_dir).expanduser()

    project_name = config["project"]["name"]
    safe_project_name = make_safe_project_name(project_name)
    project_dir = base_dir / "MuLoC_results" / safe_project_name

    paths = {
        "project_dir": project_dir,
        "config_used": project_dir / "config.used.yaml",
        "input_manifest": project_dir / "input_manifest.yaml",
        "logs_dir": project_dir / "logs",
        "muloc_dir": project_dir / "MuLoC",
        "regions": {},
    }

    for vcf_key in config["input"]["vcf"]:
        region_dir = project_dir / vcf_key
        paths["regions"][vcf_key] = {
            "region_dir": region_dir,
            "region_manifest": region_dir / "region_manifest.yaml",
            "hapmap_dir": region_dir / "hapmap",
            "hapmap_file": region_dir / "hapmap" / f"{vcf_key}.hmp.txt",
            "gapit_dir": region_dir / "GAPIT",
            "accucalc_dir": region_dir / "AccuCalc",
        }

    return paths


def create_output_folders(paths):
    """Create folders from a paths dictionary."""
    paths["project_dir"].mkdir(parents=True, exist_ok=True)
    paths["logs_dir"].mkdir(parents=True, exist_ok=True)
    paths["muloc_dir"].mkdir(parents=True, exist_ok=True)

    for region_paths in paths["regions"].values():
        region_paths["region_dir"].mkdir(parents=True, exist_ok=True)
        region_paths["hapmap_dir"].mkdir(parents=True, exist_ok=True)
        region_paths["gapit_dir"].mkdir(parents=True, exist_ok=True)
        region_paths["accucalc_dir"].mkdir(parents=True, exist_ok=True)
