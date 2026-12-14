"""Command-line entry points for the MuLoC pipeline."""

import argparse
import shutil
from pathlib import Path

from .config import format_report, load_config, validate_config_file
from .paths import create_output_folders, plan_output_paths
from .steps.convert_vcf_to_hapmap import convert_all_vcfs
from .steps.plot_manhattan import plot_manhattan
from .steps.run_accucalc import run_accucalc
from .steps.run_gapit import run_gapit
from .steps.run_muloc import run_muloc, run_muloc_from_config


def build_parser():
    parser = argparse.ArgumentParser(prog="muloc", description="MuLoC pipeline command-line interface")
    subparsers = parser.add_subparsers(dest="command", required=True)

    validate_parser = subparsers.add_parser("validate-config", help="Validate a MuLoC YAML config")
    validate_parser.add_argument("--config", required=True, type=Path, help="Path to a MuLoC YAML config")

    run_parser = subparsers.add_parser("run", help="Run the full MuLoC pipeline")
    run_parser.add_argument("--config", required=True, type=Path, help="Path to a MuLoC YAML config")
    run_parser.add_argument(
        "--output-base",
        type=Path,
        default=Path.cwd(),
        help="Folder where MuLoC_results will be created. Default: current folder.",
    )

    muloc_parser = subparsers.add_parser("run-muloc", help="Run standalone MuLoC from AccuCalc results")
    muloc_parser.add_argument("--config", required=True, type=Path, help="Path to a MuLoC YAML config")
    muloc_parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Optional CSV path where combined AccuCalc candidates will be saved.",
    )

    muloc_parser.add_argument("--output-dir", type=Path, default=None,
                              help="Folder where all MuLoC results will be saved.")
    return parser


def run_pipeline(config_path, output_base):
    """Run the prepared pipeline steps through MuLoC."""
    report = validate_config_file(config_path)
    print(format_report(report))

    if not report["ok"]:
        raise SystemExit(1)

    config = load_config(config_path)
    paths = plan_output_paths(config, base_dir=output_base)
    create_output_folders(paths)
    shutil.copyfile(config_path, paths["config_used"])

    print(f"Output folder: {paths['project_dir']}")

    print("Step 1/5: Convert VCF files to HapMap")
    convert_all_vcfs(config, paths)

    print("Step 2/5: Run GAPIT")
    run_gapit(config, paths)

    print("Step 3/5: Create highlighted Manhattan plots")
    plot_manhattan(config, paths)

    print("Step 4/5: Run AccuCalc")
    run_accucalc(config, paths)

    print("Step 5/5: Run MuLoC")
    run_muloc(config, paths)

    print("Pipeline finished.")


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "validate-config":
        report = validate_config_file(args.config)
        print(format_report(report))
        raise SystemExit(0 if report["ok"] else 1)

    if args.command == "run":
        run_pipeline(args.config, args.output_base)
        raise SystemExit(0)

    if args.command == "run-muloc":
        config = load_config(args.config)
        run_muloc_from_config(config, output_file=args.output, output_dir=args.output_dir)
        raise SystemExit(0)


    parser.error(f"Unknown command: {args.command}")


if __name__ == "__main__":
    main()
