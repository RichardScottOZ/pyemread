"""Command-line interface for ``pyemread`` (inspect and convert EM/IP/MT ASCII survey files)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .em_readers import PemSurvey, SdmSurvey, TemSurvey
from .encom_ses import EncomSession
from .exporters import export_csv, export_geojson, export_parquet, read_emip, to_rows
from .ip_readers import ElrecSurvey, GddSurvey, InvSection, IpPseudosection, MimdasCnvTimeSeries
from .skytem_skb import SkyTemSurvey

SUPPORTED_EXTS = {".tem", ".pem", ".sdm", ".dmp", ".gdd", ".ip", ".inv", ".cnv", ".ses", ".skb"}


def _discover(target: Path) -> list[Path]:
    if target.is_file():
        return [target]
    return sorted(p for p in target.rglob("*") if p.is_file() and p.suffix.lower() in SUPPORTED_EXTS)


def _describe(doc: object) -> str:
    if isinstance(doc, TemSurvey):
        return f"SMARTem/TEM rows={doc.n_readings} gates={len(doc.time_starts_ms)} cols={len(doc.columns)}"
    if isinstance(doc, PemSurvey):
        return f"Crone PEM hole={doc.line_or_hole!r} stns={len(doc.stations)} loop_pts={len(doc.loop_coords)} units={doc.units!r}"
    if isinstance(doc, SdmSurvey):
        return f"Quantec SDM site={doc.site!r} freqs={len(doc.blocks)}"
    if isinstance(doc, ElrecSurvey):
        return f"ELREC DMP inst={doc.instrument!r} readings={len(doc.readings)}"
    if isinstance(doc, GddSurvey):
        return f"GDD IP rows={len(doc.rows)} windows={doc.n_windows} rx_sn={doc.rx_serial!r}"
    if isinstance(doc, IpPseudosection):
        return f"IP Pseudosection line={doc.line!r} array={doc.array_type!r} stns={len(doc.stations)} n_levels={len(doc.n_levels)}"
    if isinstance(doc, InvSection):
        return f"2D INV section pts={len(doc.points)} dx={doc.dx} dz={doc.dz} array={doc.array_type!r}"
    if isinstance(doc, MimdasCnvTimeSeries):
        return (
            f"MIMDAS CNV job={doc.job_id!r} type={doc.event_type!r} event={doc.event_no} "
            f"dau={doc.dau_no} fs={doc.sample_rate_hz}Hz samples={doc.n_samples:,}"
        )
    if isinstance(doc, EncomSession):
        return (
            f"Encom {doc.magic} v{doc.app_version} lines={len(doc.lines)} loops={len(doc.loops)} "
            f"grids={len(doc.grids)} bodies={len(doc.bodies)} rem={doc.eof_remainder_bytes}B"
        )
    if isinstance(doc, SkyTemSurvey):
        chs = sorted({r.soft_ch_id for r in doc.records})
        return (
            f"SkyTEM SKB v{doc.version} recs={len(doc.records)} moments={sorted(doc.moments)} "
            f"soft_chs={chs} eof_zero={doc.eof_sentinel_present} rem={doc.eof_remainder_bytes}B"
        )
    return type(doc).__name__


def _cmd_info(args: argparse.Namespace) -> int:
    files = _discover(Path(args.path))
    if not files:
        print(f"No supported EM/IP/MT files found under {args.path}", file=sys.stderr)
        return 1
    for p in files:
        try:
            doc = read_emip(p)
            print(f"[OK] {p.name:<36s} {_describe(doc)} (flat_rows={len(to_rows(doc))})")
        except Exception as exc:
            print(f"[FAIL] {p.name}: {exc}", file=sys.stderr)
    return 0


def _cmd_convert(args: argparse.Namespace) -> int:
    doc = read_emip(args.input)
    out = Path(args.output)
    ext = out.suffix.lower()
    if ext == ".csv":
        export_csv(doc, out)
    elif ext == ".parquet":
        export_parquet(doc, out)
    elif ext == ".geojson":
        if not isinstance(doc, (TemSurvey, PemSurvey, EncomSession)):
            print("GeoJSON export is only supported for .tem, .pem, and .ses files", file=sys.stderr)
            return 1
        export_geojson(doc, out)
    else:
        print(f"Unsupported output extension {ext!r} (expected .csv, .parquet, or .geojson)", file=sys.stderr)
        return 1
    print(f"Wrote {out}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="pyemread", description="Clean-room reader for ground/borehole EM, IP, and MT ASCII survey files")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_info = sub.add_parser("info", help="Inspect one or more EM/IP/MT survey files")
    p_info.add_argument("path", help="File or directory path")
    p_info.set_defaults(func=_cmd_info)

    p_conv = sub.add_parser("convert", help="Convert an EM/IP/MT file to CSV, Parquet, or GeoJSON")
    p_conv.add_argument("input", help="Input survey file")
    p_conv.add_argument("-o", "--output", required=True, help="Output file (.csv, .parquet, .geojson)")
    p_conv.set_defaults(func=_cmd_convert)

    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
