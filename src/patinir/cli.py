"""``patinir``: make what the viewer opens, and serve it.

    patinir genes <gtf> <genes.npz>                     a genome's genes, from a GTF
    patinir convert chromatinhd <folder> <out.zarr.zip> --genome GRCm39 [--genes genes.npz]
    patinir serve <project.toml | store.zarr.zip> [--genome <folder>] [--port 8765]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="patinir", description="A genome viewer for chromatin landscapes")
    sub = parser.add_subparsers(dest="command", required=True)

    genes = sub.add_parser("genes", help="a genome's genes from a GTF, as the file a genome folder keeps")
    genes.add_argument("gtf")
    genes.add_argument("out")

    convert = sub.add_parser("convert", help="make a store the viewer opens")
    kinds = convert.add_subparsers(dest="kind", required=True)
    chd = kinds.add_parser("chromatinhd", help="from a ChromatinHD model's scoring/regionpositional folder")
    chd.add_argument("folder")
    chd.add_argument("out")
    chd.add_argument("--genome", required=True, help="the genome's name, e.g. GRCm39")
    chd.add_argument("--genes", help="genes.npz of that genome (patinir genes), for the genes' names")
    chd.add_argument("--labels", help='the groups\' names as JSON: \'{"KO_PBS": "Lhx2 KO + PBS"}\'')
    chd.add_argument("--positions", help='groups that are steps along an axis: where each lies, as JSON: '
                     '\'{"Hep_PV": 0, "Hep_Mid": 0.5, "Hep_CV": 1}\'')
    chd.add_argument("--axis", help='that axis: its name and its two ends, "Lobule position,portal,central"')

    rates = kinds.add_parser("rates", help="from a model's rates per bin, cell type and axis position (rates.parquet)")
    rates.add_argument("rates", help="rates.parquet")
    rates.add_argument("bed", help="the BED of transcription starts the model was given")
    rates.add_argument("out", help="a folder: a store a cell type is written in it")
    rates.add_argument("--genome", required=True, help="the genome's name, e.g. GRCm39")
    rates.add_argument("--labels", help='the cell types\' names as JSON: \'{"endothelial": "Sinusoidal endothelium"}\'')
    rates.add_argument("--axis", help='the axis of the cell types that have one: its name and its two ends, '
                       '"Zonation,portal,central"')

    serve = sub.add_parser("serve", help="the viewer on a project file or one store")
    serve.add_argument("what")
    serve.add_argument("--genome", help="a genome folder (sequence, genes, motifs), for one store")
    serve.add_argument("--host", default="127.0.0.1")
    serve.add_argument("--port", type=int, default=8765)

    args = parser.parse_args(argv)
    if args.command == "genes":
        from .genes import Annotation

        annotation = Annotation.from_gtf(args.gtf)
        annotation.save(args.out)
        print(f"{len(annotation):,} transcripts -> {args.out}")
    elif args.command == "convert" and args.kind == "rates":
        from .rates import convert as from_rates

        made = from_rates(
            args.rates, args.bed, args.out, args.genome, labels=json.loads(args.labels) if args.labels else None,
            axis=dict(zip(("label", "low", "high"), (x.strip() for x in args.axis.split(",")), strict=True)) if args.axis else None,
            progress=lambda cell_type, name: print(f"{cell_type}: {name}", file=sys.stderr, flush=True))
        for cell_type, path in made.items():
            print(f"{cell_type}: {path} ({path.stat().st_size / 1e6:.0f} MB)")
    elif args.command == "convert":
        from .chromatinhd import convert as from_chromatinhd
        from .genes import Annotation

        def progress(done, total):
            if done % 500 == 0 or done == total:
                print(f"{done:,} of {total:,} genes", file=sys.stderr, flush=True)

        out = from_chromatinhd(
            args.folder, args.out, genome=args.genome, annotation=Annotation.load(args.genes) if args.genes else None,
            labels=json.loads(args.labels) if args.labels else None,
            positions=json.loads(args.positions) if args.positions else None,
            axis=dict(zip(("label", "low", "high"), (x.strip() for x in args.axis.split(",")), strict=True)) if args.axis else None,
            progress=progress)
        print(f"{out} ({out.stat().st_size / 1e6:.0f} MB)")
    else:
        import uvicorn

        from .project import Project
        from .server import create_app

        what = Path(args.what)
        if what.suffix in (".yaml", ".yml"):  # a saved view (View.save)
            project = Project.from_view(what, args.genome)
        else:
            project = Project.from_file(what) if what.suffix == ".toml" else Project.of_store(what, args.genome)
        uvicorn.run(create_app(project), host=args.host, port=args.port)
    return 0


if __name__ == "__main__":
    sys.exit(main())
