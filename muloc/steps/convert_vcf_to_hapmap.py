"""Pipeline step: convert VCF files to GAPIT-compatible HapMap files."""

import csv
import gzip
import shutil
from pathlib import Path

from muloc.selection import phenotype_applies_to_region


HAPMAP_PREFIX_COLUMNS = [
    "rs",
    "alleles",
    "chrom",
    "pos",
    "strand",
    "assembly",
    "center",
    "protLSID",
    "assayLSID",
    "panelLSID",
    "QCcode",
]

IUPAC_CODES = {
    frozenset(("A", "G")): "R",
    frozenset(("C", "T")): "Y",
    frozenset(("C", "G")): "S",
    frozenset(("A", "T")): "W",
    frozenset(("G", "T")): "K",
    frozenset(("A", "C")): "M",
}

IUPAC_ALLELES = {code: set(alleles) for alleles, code in IUPAC_CODES.items()}


def open_maybe_gzip(path, mode):
    """Open plain text or gzip-compressed files."""
    if str(path).endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode, encoding="utf-8")


def build_sample_name_mapping(mapping_file, source_column="Accession", target_column="GRIN_ID"):
    """Read a CSV sample-name mapping file."""
    mapping = {}
    target_counts = {}

    with open(mapping_file, "r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if source_column not in reader.fieldnames or target_column not in reader.fieldnames:
            raise ValueError(
                f"Mapping file must contain columns '{source_column}' and '{target_column}'."
            )

        for row in reader:
            source_name = str(row.get(source_column, "")).strip()
            target_name = str(row.get(target_column, "")).strip()
            if not source_name or not target_name:
                continue
            if target_name.lower() == "nan":
                continue
            mapping[source_name] = target_name
            target_counts[target_name] = target_counts.get(target_name, 0) + 1

    duplicate_targets = {name for name, count in target_counts.items() if count > 1}
    return mapping, duplicate_targets


def rename_and_filter_samples(sample_names, sample_fields, sample_mapping, duplicate_targets, keep_samples=None):
    """Rename samples and remove blank/duplicate target names."""
    renamed_pairs = []

    for sample_name, sample_field in zip(sample_names, sample_fields):
        if sample_mapping is not None and sample_name not in sample_mapping:
            continue

        if sample_mapping is None:
            renamed_name = sample_name
        else:
            renamed_name = sample_mapping[sample_name]

        if not renamed_name or str(renamed_name).strip() == "":
            continue
        renamed_name = str(renamed_name).strip()
        if renamed_name.lower() == "nan":
            continue
        if renamed_name in duplicate_targets:
            continue
        if keep_samples is not None and renamed_name not in keep_samples:
            continue
        renamed_pairs.append((renamed_name, sample_field))

    seen = set()
    filtered_pairs = []
    for renamed_name, sample_field in renamed_pairs:
        if renamed_name in seen:
            continue
        seen.add(renamed_name)
        filtered_pairs.append((renamed_name, sample_field))

    sample_names = [name for name, _sample_field in filtered_pairs]
    sample_fields = [sample_field for _name, sample_field in filtered_pairs]
    return sample_names, sample_fields


def read_phenotype_samples(phenotype_file):
    """Read sample names from a phenotype file with a Taxa column."""
    phenotype_file = Path(phenotype_file).expanduser()
    samples = set()

    with phenotype_file.open("r", encoding="utf-8") as handle:
        header = handle.readline().strip().split()
        if "Taxa" not in header:
            raise ValueError(f"Phenotype file must contain a Taxa column: {phenotype_file}")
        taxa_index = header.index("Taxa")

        for line in handle:
            parts = line.strip().split()
            if len(parts) <= taxa_index:
                continue
            sample_name = parts[taxa_index].strip()
            if sample_name:
                samples.add(sample_name)

    return samples


def collect_region_phenotype_samples(config, region_name):
    """Collect phenotype samples for phenotypes that apply to one region."""
    samples = set()

    for phenotype in config["phenotypes"]:
        if not phenotype_applies_to_region(phenotype, region_name):
            continue
        samples.update(read_phenotype_samples(phenotype["file"]))

    return samples


def normalize_gt_token(sample_field):
    """Extract and normalize the GT field from one VCF sample column."""
    gt = sample_field.split(":", 1)[0]
    if gt in {".", "./.", ".|."}:
        return None
    return gt.replace("|", "/")


def normalize_marker_alleles(ref, alt, indel_mode):
    """Return HapMap alleles, or None when the marker should be skipped."""
    ref_single = ref in {"A", "C", "G", "T"}
    alt_single = alt in {"A", "C", "G", "T"}

    if ref_single and alt_single:
        return ref, alt

    if indel_mode == "code":
        return "D", "E"

    if indel_mode == "skip":
        return None

    raise ValueError("indel_mode must be 'code' or 'skip'.")


def normalize_chromosome_for_hapmap(chrom):
    """Write HapMap chromosome as a number when possible."""
    text = str(chrom).strip()
    digits = "".join(character for character in text if character.isdigit())

    if digits:
        return str(int(digits))

    return text


def genotype_to_hapmap(gt_token, ref, alt, normalized_ref, normalized_alt):
    """Convert one VCF genotype into one HapMap genotype value."""
    if gt_token is None:
        return "N"

    alleles = []
    for allele_index in gt_token.split("/"):
        if allele_index == ".":
            return "N"
        if allele_index == "0":
            alleles.append(normalized_ref)
        elif allele_index == "1":
            alleles.append(normalized_alt)
        else:
            return "N"

    if len(alleles) != 2:
        return "N"

    if normalized_ref == "D" and normalized_alt == "E":
        if alleles[0] == normalized_ref and alleles[1] == normalized_ref:
            return "D"
        if alleles[0] == normalized_alt and alleles[1] == normalized_alt:
            return "E"
        return "F"

    if alleles[0] == alleles[1]:
        return alleles[0]

    if len(ref) == 1 and len(alt) == 1:
        return IUPAC_CODES.get(frozenset(alleles), "N")

    return "N"


def is_custom_marker_heterozygote(gt_token, normalized_ref, normalized_alt):
    """Return True for heterozygous D/E-coded indel markers."""
    if gt_token is None:
        return False
    if normalized_ref != "D" or normalized_alt != "E":
        return False

    allele_indexes = gt_token.split("/")
    if len(allele_indexes) != 2 or "." in allele_indexes:
        return False

    return allele_indexes[0] != allele_indexes[1]


def is_polymorphic_in_samples(genotypes, allele_a, allele_b):
    """Return True when both HapMap alleles are observed in kept samples."""
    allele_counts = {allele_a: 0, allele_b: 0}

    for genotype in genotypes:
        if genotype in {"", "N"}:
            continue

        if genotype == allele_a:
            allele_counts[allele_a] += 2
            continue

        if genotype == allele_b:
            allele_counts[allele_b] += 2
            continue

        for allele in IUPAC_ALLELES.get(genotype, set()):
            if allele in allele_counts:
                allele_counts[allele] += 1

    return allele_counts[allele_a] > 0 and allele_counts[allele_b] > 0


def process_vcf_stream(
    lines,
    outfile,
    region_name,
    indel_mode="code",
    sample_mapping=None,
    duplicate_targets=None,
    keep_samples=None,
    chrom_filter=None,
    start=None,
    end=None,
):
    """Convert VCF lines into HapMap rows."""
    sample_names = None
    original_sample_names = None
    duplicate_targets = duplicate_targets or set()
    variants_read = 0
    markers_written = 0

    for raw_line in lines:
        if raw_line.startswith("##"):
            continue

        if raw_line.startswith("#CHROM"):
            header_parts = raw_line.rstrip("\n").split("\t")
            original_sample_names = header_parts[9:]
            sample_names = original_sample_names
            if sample_mapping is not None:
                sample_names, _unused_fields = rename_and_filter_samples(
                    original_sample_names,
                    original_sample_names,
                    sample_mapping,
                    duplicate_targets,
                    keep_samples=keep_samples,
                )
            elif keep_samples is not None:
                sample_names, _unused_fields = rename_and_filter_samples(
                    original_sample_names,
                    original_sample_names,
                    None,
                    duplicate_targets,
                    keep_samples=keep_samples,
                )
            outfile.write("\t".join(HAPMAP_PREFIX_COLUMNS + sample_names) + "\n")
            continue

        if sample_names is None:
            raise ValueError("VCF header line (#CHROM) was not found.")

        variants_read += 1
        parts = raw_line.rstrip("\n").split("\t")
        chrom, pos, vcf_id, ref, alt = parts[:5]
        pos_int = int(pos)

        if chrom_filter is not None and chrom != chrom_filter:
            continue

        if start is not None and pos_int < start:
            continue

        if end is not None and chrom_filter is not None and chrom == chrom_filter and pos_int > end:
            break

        if end is not None and pos_int > end:
            continue

        if "," in alt:
            continue

        normalized_alleles = normalize_marker_alleles(ref, alt, indel_mode)
        if normalized_alleles is None:
            continue
        normalized_ref, normalized_alt = normalized_alleles

        sample_fields = parts[9:]
        if sample_mapping is not None:
            _renamed_sample_names, sample_fields = rename_and_filter_samples(
                original_sample_names,
                sample_fields,
                sample_mapping,
                duplicate_targets,
                keep_samples=keep_samples,
            )
        elif keep_samples is not None:
            _kept_sample_names, sample_fields = rename_and_filter_samples(
                original_sample_names,
                sample_fields,
                None,
                duplicate_targets,
                keep_samples=keep_samples,
            )

        gt_tokens = [normalize_gt_token(field) for field in sample_fields]

        if any(
            is_custom_marker_heterozygote(gt_token, normalized_ref, normalized_alt)
            for gt_token in gt_tokens
        ):
            continue

        marker_id = vcf_id
        if marker_id == "." or marker_id == "":
            marker_id = f"S{chrom}_{pos}"

        hapmap_chrom = normalize_chromosome_for_hapmap(chrom)

        hapmap_row = [
            marker_id,
            f"{normalized_ref}/{normalized_alt}",
            hapmap_chrom,
            pos,
            "+",
            "",
            "",
            "",
            "",
            "",
            "",
        ]

        genotypes = [
            genotype_to_hapmap(gt_token, ref, alt, normalized_ref, normalized_alt)
            for gt_token in gt_tokens
        ]

        if not is_polymorphic_in_samples(genotypes, normalized_ref, normalized_alt):
            continue

        outfile.write("\t".join(hapmap_row + genotypes) + "\n")
        markers_written += 1

    return {
        "samples": 0 if sample_names is None else len(sample_names),
        "variants_read": variants_read,
        "markers_written": markers_written,
    }


def convert_vcf_to_hapmap(
    vcf_path,
    hapmap_path,
    region_name,
    indel_mode="code",
    sample_mapping_file=None,
    mapping_source_column="Accession",
    mapping_target_column="GRIN_ID",
    keep_samples=None,
    chrom_filter=None,
    position=None,
    flank=None,
):
    """Convert one chromosome/region VCF file to one HapMap file."""
    vcf_path = Path(vcf_path).expanduser()
    hapmap_path = Path(hapmap_path).expanduser()
    hapmap_path.parent.mkdir(parents=True, exist_ok=True)

    sample_mapping = None
    duplicate_targets = set()
    start = None
    end = None
    if position is not None and flank is not None:
        start = max(1, int(position) - int(flank))
        end = int(position) + int(flank)
    if sample_mapping_file:
        sample_mapping, duplicate_targets = build_sample_name_mapping(
            sample_mapping_file,
            source_column=mapping_source_column,
            target_column=mapping_target_column,
        )

    with open_maybe_gzip(vcf_path, "rt") as infile:
        with hapmap_path.open("w", encoding="utf-8") as outfile:
            return process_vcf_stream(
                infile,
                outfile,
                region_name,
                indel_mode=indel_mode,
                sample_mapping=sample_mapping,
                duplicate_targets=duplicate_targets,
                keep_samples=keep_samples,
                chrom_filter=chrom_filter,
                start=start,
                end=end,
            )


def convert_all_vcfs(config, paths):
    """Convert all VCF files listed in the config."""
    hapmap_config = config.get("hapmap", {})
    indel_mode = hapmap_config.get("indel_mode", "code")
    sample_mapping_file = hapmap_config.get("sample_mapping")
    source_column = hapmap_config.get("mapping_source_column", "Accession")
    target_column = hapmap_config.get("mapping_target_column", "GRIN_ID")
    windows = hapmap_config.get("windows", {})
    precomputed_hapmaps = hapmap_config.get("precomputed_hapmaps", {})

    for region_name, vcf_path in config["input"]["vcf"].items():
        hapmap_path = paths["regions"][region_name]["hapmap_file"]
        if region_name in precomputed_hapmaps:
            source_hapmap = Path(precomputed_hapmaps[region_name]).expanduser()
            hapmap_path.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source_hapmap, hapmap_path)
            print(f"  Using precomputed HapMap for {region_name}: {source_hapmap}")
            print(f"  Wrote {hapmap_path}")
            continue

        window = windows.get(region_name, {})
        keep_samples = collect_region_phenotype_samples(config, region_name)
        print(f"  Converting {region_name}: {vcf_path}")
        stats = convert_vcf_to_hapmap(
            vcf_path,
            hapmap_path,
            region_name,
            indel_mode=indel_mode,
            sample_mapping_file=sample_mapping_file,
            mapping_source_column=source_column,
            mapping_target_column=target_column,
            keep_samples=keep_samples,
            chrom_filter=window.get("chrom"),
            position=window.get("position"),
            flank=window.get("flank"),
        )
        print(
            f"  Wrote {hapmap_path} "
            f"({stats['samples']} samples, {stats['markers_written']} markers)"
        )
