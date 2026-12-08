"""Command-line entry point."""

from __future__ import annotations

import argparse
import json
import sys

from . import __version__
from .io import load_vaccines
from .model import RandomForestModel
from .pipeline import run_batch


def _run(args: argparse.Namespace) -> int:
    run_dir = run_batch(
        args.input,
        args.output_dir,
        name=args.name,
        vaccines=args.vaccines,
        top_candidates=args.top_candidates,
        prealigned=args.prealigned,
        skip_tree=args.skip_tree,
        phyml_executable=args.phyml,
        max_network_nodes=args.max_network_nodes,
        overwrite=args.overwrite,
    )
    print(f"Results: {run_dir}")
    print(f"Report:  {run_dir / 'report.html'}")
    return 0


def _list_records(args: argparse.Namespace) -> int:
    records = load_vaccines()
    if args.subtype:
        subtype = args.subtype.strip().casefold()
        records = [
            record
            for record in records
            if record.subtype.casefold() == subtype
        ]
    if args.clade:
        clade = args.clade.strip()
        records = [
            record for record in records if record.clade == clade
        ]
    if not records:
        raise ValueError("no reference strains matched the requested filters")

    if args.details:
        print(
            "virus\tsubtype\tclade\tis_vaccine\tsource\tlegacy_name"
        )
        for record in records:
            print(
                f"{record.name}\t{record.subtype}\t{record.clade}\t"
                f"{int(record.role == 'vaccine')}\t{record.source}\t"
                f"{record.legacy_name}"
            )
    else:
        for record in records:
            print(record.name)
    return 0


def _model_info(_: argparse.Namespace) -> int:
    print(json.dumps(RandomForestModel().info(), indent=2))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="predac-h5",
        description="Local batch prediction of H5Nx antigenic variants.",
    )
    parser.add_argument("-V", "--version", action="version", version=__version__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    run_parser = subparsers.add_parser(
        "run", help="predict a batch of HA1 sequences"
    )
    run_parser.add_argument(
        "-i",
        "--input",
        required=True,
        help="query FASTA or CSV with name and sequence columns",
    )
    run_parser.add_argument(
        "-o",
        "--output-dir",
        default="results",
        help="root output directory (default: results)",
    )
    run_parser.add_argument(
        "-n", "--name",
        help="run name; defaults to a timestamp",
    )
    run_parser.add_argument(
        "-v", "--vaccines",
        help=(
            "comma-separated vaccine strains, 'all', or 'auto' "
            "(default: A/Vietnam/1203/2004,A/Vietnam/1194/2004)"
        ),
    )
    run_parser.add_argument(
        "-k", "--top-candidates",
        type=int,
        default=5,
        help="number of nearest vaccines retained per query",
    )
    run_parser.add_argument(
        "-p", "--prealigned",
        action="store_true",
        help="require inputs to be pre-aligned to 320 aa",
    )
    run_parser.add_argument(
        "-s", "--skip-tree",
        action="store_true",
        help="skip phylogenetic tree generation",
    )
    run_parser.add_argument(
        "-P", "--phyml",
        metavar="PATH",
        help="path to PhyML; defaults to PREDAC_H5_PHYML or PATH",
    )
    run_parser.add_argument(
        "-m", "--max-network-nodes",
        type=int,
        default=120,
        help="maximum nodes in the rendered network",
    )
    run_parser.add_argument(
        "-f", "--overwrite",
        action="store_true",
        help="replace an existing result directory",
    )
    run_parser.set_defaults(handler=_run)

    vaccines_parser = subparsers.add_parser(
        "vaccines", help="list bundled vaccine reference strains"
    )
    _add_catalogue_options(vaccines_parser)
    vaccines_parser.set_defaults(handler=_list_records)

    info_parser = subparsers.add_parser(
        "model-info", help="print model metadata"
    )
    info_parser.set_defaults(handler=_model_info)
    return parser


def _add_catalogue_options(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "-d", "--details",
        action="store_true",
        help="show subtype, clade, provenance and vaccine status",
    )
    parser.add_argument(
        "-s", "--subtype",
        help="restrict output to one subtype, for example H5N1",
    )
    parser.add_argument(
        "-c", "--clade",
        help="restrict output to one exact clade value",
    )


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return args.handler(args)
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
