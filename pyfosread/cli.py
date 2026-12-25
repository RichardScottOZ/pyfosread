"""CLI entry point for pyfosread: inspect/triage and convert PIMA .fos and .dsp files."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .fos_reader import (
    export_csv,
    export_envi_sli,
    export_parquet,
    read_pima,
    read_pima_directory,
)


def _collect(paths: list[str]):
    spectra = []
    for raw in paths:
        p = Path(raw)
        if p.is_dir():
            spectra.extend(read_pima_directory(p))
        elif p.is_file():
            spectra.append(read_pima(p))
        else:
            print(f"[WARN] path not found: {p}", file=sys.stderr)
    return spectra


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="pyfosread",
        description="Clean-room reader & converter for Integrated Spectronics PIMA SWIR (.fos and .dsp) files.",
    )
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_info = sub.add_parser("info", help="Triage and summarize one or more .fos/.dsp files or directories.")
    p_info.add_argument("paths", nargs="+", help=".fos/.dsp files or directories")

    p_conv = sub.add_parser("convert", help="Convert .fos/.dsp file(s) or directory to CSV, Parquet, or ENVI .sli.")
    p_conv.add_argument("paths", nargs="+", help=".fos/.dsp files or directories")
    p_conv.add_argument("-o", "--output", required=True, help="Output file path (.csv, .parquet, or .sli)")
    p_conv.add_argument(
        "--hull-quotient",
        action="store_true",
        help="Export upper-convex-hull continuum-removed values (CSV/Parquet only)",
    )

    args = parser.parse_args(argv)
    spectra = _collect(args.paths)
    if not spectra:
        print("No PIMA .fos/.dsp files found.", file=sys.stderr)
        return 1

    if args.cmd == "info":
        unseen_total = 0
        rem_total = 0
        for sp in spectra:
            rmin, rmax = sp.reflectance_range
            acq = sp.acquisition
            unseen_total += len(sp.unseen_tags)
            rem_total += sp.eof_remainder
            meta_raw = sp.comment or sp.mineral_id or sp.sample_depth
            meta = "".join(ch for ch in meta_raw if ch.isprintable()).strip()
            meta_s = f" | {meta[:55]}" if meta else ""
            ts_s = sp.timestamp.strftime("%Y-%m-%d %H:%M") if sp.timestamp else "---- -- -- --:--"
            print(
                f"{sp.sample_id:<20s} {ts_s} [{sp.format_variant:<17s}] "
                f"n={sp.n_bands} [{sp.start_nm:g}..{sp.wavelengths[-1]:g}nm] "
                f"refl=[{rmin:.4f},{rmax:.4f}] inst={sp.instrument_id:5d} "
                f"scan={acq.scan_number if acq else 0:5d} "
                f"int={acq.integration_level if acq else 0:2d} "
                f"rem={sp.eof_remainder}B{meta_s}"
            )
        print(
            f"\nSummary: {len(spectra)} spectrum/spectra | "
            f"unseen_tags={unseen_total} | total_eof_remainder={rem_total} B"
        )
        return 0

    out = Path(args.output)
    ext = out.suffix.lower()
    if ext == ".csv":
        export_csv(spectra, out, include_hull_quotient=args.hull_quotient)
        print(f"Wrote {len(spectra)} spectra -> {out}")
    elif ext == ".parquet":
        export_parquet(spectra, out, include_hull_quotient=args.hull_quotient)
        print(f"Wrote {len(spectra)} spectra -> {out}")
    elif ext == ".sli":
        sli, hdr = export_envi_sli(spectra, out)
        print(f"Wrote {len(spectra)} spectra -> {sli} (+ {hdr.name})")
    else:
        print(f"Unsupported output extension {ext!r} (use .csv, .parquet, or .sli)", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
