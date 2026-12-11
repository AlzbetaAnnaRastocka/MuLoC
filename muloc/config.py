"""Simple YAML config loading and validation for the MuLoC pipeline."""

from pathlib import Path
import yaml


def load_config(config_path):
    """Read a YAML config file and return it as a Python dictionary."""
    config_path = Path(config_path).expanduser()

    with config_path.open("r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle)

    if config is None:
        return {}

    if not isinstance(config, dict):
        raise ValueError("Config file must contain YAML sections like project:, input:, phenotypes:, etc.")
    
    return config


def validate_config_file(config_path):
    """Load a YAML file and validate it."""
    config_path = Path(config_path).expanduser()
    config = load_config(config_path)
    return validate_config(config, base_dir=config_path.parent)


def validate_config(config, base_dir=None):
    """Validate config and return a simple report dictionary."""
    errors = []
    warnings = []

    if base_dir is None:
        base_dir = Path.cwd()
    else:
        base_dir = Path(base_dir).expanduser()

    if not isinstance(config, dict):
        errors.append("Top-level config must be a dictionary.")
        return make_report(errors, warnings)

    required_sections = ["project", "input", "phenotypes", "gapit", "accucalc", "muloc"]
    for section in required_sections:
        if section not in config:
            errors.append(f"Missing required section: {section}")

    validate_project(config.get("project"), errors)
    validate_input(config.get("input"), errors, warnings, base_dir)
    validate_phenotypes(config.get("phenotypes"), errors, base_dir)
    validate_hapmap(config.get("hapmap"), errors, base_dir)
    validate_gapit(config.get("gapit"), errors, warnings)
    validate_accucalc(config.get("accucalc"), errors)
    validate_plots(config.get("plots"), errors)
    validate_muloc(config.get("muloc"), errors)

    return make_report(errors, warnings)


def make_report(errors, warnings):
    """Create one simple validation report dictionary."""
    return {
        "ok": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
    }


def format_report(report):
    """Turn validation report into readable terminal text."""
    lines = []

    if report["ok"]:
        lines.append("Config validation passed.")
    else:
        lines.append("Config validation failed.")

    if report["errors"]:
        lines.append("")
        lines.append("Errors:")
        for error in report["errors"]:
            lines.append(f"- {error}")

    if report["warnings"]:
        lines.append("")
        lines.append("Warnings:")
        for warning in report["warnings"]:
            lines.append(f"- {warning}")

    return "\n".join(lines)


def validate_project(project, errors):
    if not isinstance(project, dict):
        errors.append("project section must be a dictionary.")
        return

    if not project.get("name"):
        errors.append("project.name is required.")


def validate_input(input_section, errors, warnings, base_dir):
    if not isinstance(input_section, dict):
        errors.append("input section must be a dictionary.")
        return

    if "vcf" not in input_section:
        errors.append("input.vcf is required and must be a dictionary of chromosome/region names to VCF paths.")
        return

    validate_vcf_input(input_section.get("vcf"), errors, warnings, base_dir)


def validate_vcf_input(vcf_value, errors, warnings, base_dir):
    if not isinstance(vcf_value, dict):
        errors.append("input.vcf must be a dictionary, for example: Chr06: /path/to/Chr06.vcf.gz")
        return

    if len(vcf_value) == 0:
        errors.append("input.vcf must contain at least one VCF file.")
        return

    for key, vcf_path in vcf_value.items():
        if not key:
            errors.append("Every input.vcf entry must have a chromosome/region key, for example Chr06.")
            continue
        validate_vcf_file(vcf_path, f"input.vcf.{key}", errors, warnings, base_dir)


def validate_phenotypes(phenotypes, errors, base_dir):
    names = set()

    if not isinstance(phenotypes, list):
        errors.append("phenotypes section must be a list.")
        return

    if len(phenotypes) == 0:
        errors.append("phenotypes must contain at least one phenotype.")
        return

    for index, phenotype in enumerate(phenotypes):
        label = f"phenotypes[{index}]"

        if not isinstance(phenotype, dict):
            errors.append(f"{label} must be a dictionary.")
            continue

        name = phenotype.get("name")
        if not name:
            errors.append(f"{label}.name is required.")
        elif name in names:
            errors.append(f"Duplicate phenotype name: {name}")
        else:
            names.add(name)

        validate_existing_file(phenotype.get("file"), f"{label}.file", errors, base_dir)

        if "wild_type_value" not in phenotype:
            errors.append(f"{label}.wild_type_value is required.")

        if "mutant_value" not in phenotype:
            errors.append(f"{label}.mutant_value is required.")

        if "regions" in phenotype:
            regions = phenotype.get("regions")
            if not isinstance(regions, list) or len(regions) == 0:
                errors.append(f"{label}.regions must be a non-empty list if provided.")
            else:
                for region in regions:
                    if not region:
                        errors.append(f"{label}.regions cannot contain empty values.")



def validate_hapmap(hapmap, errors, base_dir):
    if hapmap is None:
        return

    if not isinstance(hapmap, dict):
        errors.append("hapmap section must be a dictionary.")
        return

    indel_mode = hapmap.get("indel_mode", "code")
    if indel_mode not in {"code", "skip"}:
        errors.append("hapmap.indel_mode must be either 'code' or 'skip'.")

    if "sample_mapping" in hapmap:
        validate_existing_file(hapmap.get("sample_mapping"), "hapmap.sample_mapping", errors, base_dir)

    if "mapping_source_column" in hapmap and not hapmap.get("mapping_source_column"):
        errors.append("hapmap.mapping_source_column cannot be empty.")

    if "mapping_target_column" in hapmap and not hapmap.get("mapping_target_column"):
        errors.append("hapmap.mapping_target_column cannot be empty.")

    if "windows" in hapmap:
        validate_hapmap_windows(hapmap.get("windows"), errors)


def validate_hapmap_windows(windows, errors):
    if not isinstance(windows, dict):
        errors.append("hapmap.windows must be a dictionary keyed by input.vcf names.")
        return

    for region_name, window in windows.items():
        label = f"hapmap.windows.{region_name}"
        if not isinstance(window, dict):
            errors.append(f"{label} must be a dictionary.")
            continue

        if not window.get("chrom"):
            errors.append(f"{label}.chrom is required.")

        if not isinstance(window.get("position"), int) or window.get("position") <= 0:
            errors.append(f"{label}.position must be a positive integer.")

        if not isinstance(window.get("flank"), int) or window.get("flank") < 0:
            errors.append(f"{label}.flank must be a non-negative integer.")


def validate_gapit(gapit, errors, warnings):
    if not isinstance(gapit, dict):
        errors.append("gapit section must be a dictionary.")
        return

    models = gapit.get("models")
    if not isinstance(models, list) or len(models) == 0:
        errors.append("gapit.models must be a non-empty list.")
    else:
        known_models = {"GLM", "MLM", "CMLM", "FarmCPU", "BLINK"}
        for model in models:
            if model not in known_models:
                warnings.append(f"Unknown GAPIT model: {model}")

    if "pca_total" in gapit:
        pca_total = gapit.get("pca_total")
        if not isinstance(pca_total, int) or pca_total < 0:
            errors.append("gapit.pca_total must be a non-negative integer.")

    if "snp_maf" in gapit:
        snp_maf = gapit.get("snp_maf")
        if not isinstance(snp_maf, (int, float)) or snp_maf < 0 or snp_maf > 0.5:
            errors.append("gapit.snp_maf must be a number between 0 and 0.5.")


def validate_accucalc(accucalc, errors):
    if not isinstance(accucalc, dict):
        errors.append("accucalc section must be a dictionary.")
        return

    min_accuracy = accucalc.get("min_accuracy")
    if not isinstance(min_accuracy, (int, float)) or min_accuracy < 0 or min_accuracy > 100:
        errors.append("accucalc.min_accuracy must be a number between 0 and 100.")

    if "enabled" in accucalc and not isinstance(accucalc.get("enabled"), bool):
        errors.append("accucalc.enabled must be true or false.")

    if "flip" in accucalc and not isinstance(accucalc.get("flip"), bool):
        errors.append("accucalc.flip must be true or false.")

    if "plot" in accucalc and not isinstance(accucalc.get("plot"), bool):
        errors.append("accucalc.plot must be true or false.")

    if "cal" in accucalc and accucalc.get("cal") not in {"A", "B"}:
        errors.append("accucalc.cal must be either A or B.")

    if "distance_point" in accucalc:
        distance_point = accucalc.get("distance_point")
        if not isinstance(distance_point, str) or not distance_point:
            errors.append('accucalc.distance_point must be "max_pval" or "chrom,pos".')


def validate_plots(plots, errors):
    if plots is None:
        return

    if not isinstance(plots, dict):
        errors.append("plots section must be a dictionary.")
        return

    manhattan = plots.get("manhattan")
    if manhattan is None:
        return

    if not isinstance(manhattan, dict):
        errors.append("plots.manhattan must be a dictionary.")
        return

    if "enabled" in manhattan and not isinstance(manhattan.get("enabled"), bool):
        errors.append("plots.manhattan.enabled must be true or false.")

    highlight_positions = manhattan.get("highlight_positions", [])
    if not isinstance(highlight_positions, list):
        errors.append("plots.manhattan.highlight_positions must be a list.")
        return

    for index, position in enumerate(highlight_positions):
        label = f"plots.manhattan.highlight_positions[{index}]"

        if not isinstance(position, dict):
            errors.append(f"{label} must be a dictionary.")
            continue

        if not isinstance(position.get("chr"), int) or position.get("chr") <= 0:
            errors.append(f"{label}.chr must be a positive integer.")

        if not isinstance(position.get("pos"), int) or position.get("pos") <= 0:
            errors.append(f"{label}.pos must be a positive integer.")



def validate_muloc(muloc, errors):
    if not isinstance(muloc, dict):
        errors.append("muloc section must be a dictionary.")
        return

    max_loci = muloc.get("max_loci")
    if not isinstance(max_loci, int) or max_loci <= 0:
        errors.append("muloc.max_loci must be a positive integer.")

    min_avr_acc = muloc.get("min_avr_acc")
    if not isinstance(min_avr_acc, (int, float)) or min_avr_acc < 0 or min_avr_acc > 100:
        errors.append("muloc.min_avr_acc must be a number between 0 and 100.")

    if "allow_missing_p_value" in muloc and not isinstance(muloc.get("allow_missing_p_value"), bool):
        errors.append("muloc.allow_missing_p_value must be true or false.")

    method = muloc.get("search_method", "beam")
    if method not in ("beam", "greedy"):
        errors.append("muloc.search_method must be beam or greedy.")
    width = muloc.get("beam_width", 10)
    if isinstance(width, bool) or not isinstance(width, int) or width <= 0:
        errors.append("muloc.beam_width must be a positive integer.")
    if method == "beam" and muloc.get("min_new_class1_resolved", 1) != 1:
        errors.append("min_new_class1_resolved is a greedy-only setting; remove it for beam search.")
    validate_subsampling(muloc.get("subsampling"), errors)
    validate_bootstrapping(muloc.get("bootstrapping"), errors)
    subsampling = muloc.get("subsampling")
    bootstrapping = muloc.get("bootstrapping")
    if (isinstance(subsampling, dict) and subsampling.get("enabled") is True
            and isinstance(bootstrapping, dict) and bootstrapping.get("enabled") is True):
        errors.append("Enable either muloc.subsampling or muloc.bootstrapping, not both.")
    if "save_class1_matrix" in muloc and not isinstance(muloc["save_class1_matrix"], bool):
        errors.append("muloc.save_class1_matrix must be true or false.")


def validate_vcf_file(vcf_path, label, errors, warnings, base_dir):
    path = validate_existing_file(vcf_path, label, errors, base_dir)
    if path is None:
        return

    if not (path.name.endswith(".vcf") or path.name.endswith(".vcf.gz")):
        warnings.append(f"{label} does not look like a VCF file: {path}")

    if path.name.endswith(".vcf.gz"):
        index_path = Path(str(path) + ".tbi")
        if not index_path.is_file():
            warnings.append(f"Tabix index not found for compressed VCF: {index_path}")


def validate_existing_file(file_path, label, errors, base_dir):
    if not file_path:
        errors.append(f"{label} is required.")
        return None

    path = Path(file_path).expanduser()
    if not path.is_absolute():
        path = base_dir / path

    if not path.is_file():
        errors.append(f"{label} does not exist: {path}")

    return path


def validate_subsampling(subsampling, errors):
    if subsampling is None:
        return

    if not isinstance(subsampling, dict):
        errors.append("muloc.subsampling must be a dictionary.")
        return

    enabled = subsampling.get("enabled", False)
    if not isinstance(enabled, bool):
        errors.append("muloc.subsampling.enabled must be true or false.")

    replicates = subsampling.get("replicates", 100)
    if (
        isinstance(replicates, bool)
        or not isinstance(replicates, int)
        or replicates <= 0
    ):
        errors.append(
            "muloc.subsampling.replicates must be a positive integer."
        )

    fraction = subsampling.get("fraction", 0.5)
    if (
        isinstance(fraction, bool)
        or not isinstance(fraction, (int, float))
        or not 0 < fraction <= 1
    ):
        errors.append(
            "muloc.subsampling.fraction must be greater than 0 and at most 1."
        )

    seed = subsampling.get("seed", 42)
    if seed is not None and (
        isinstance(seed, bool)
        or not isinstance(seed, int)
        or seed < 0
    ):
        errors.append(
            "muloc.subsampling.seed must be a nonnegative integer or null."
        )


def validate_bootstrapping(bootstrapping, errors):
    """Check full-size bootstrap settings; a sampling fraction is not used."""
    local_errors = []
    validate_subsampling(bootstrapping, local_errors)
    errors.extend(error.replace("muloc.subsampling", "muloc.bootstrapping") for error in local_errors)
    if isinstance(bootstrapping, dict) and "fraction" in bootstrapping:
        errors.append("muloc.bootstrapping uses full-size draws; remove fraction.")
