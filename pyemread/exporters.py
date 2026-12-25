"""Unified dispatcher and open-format exporters (CSV, Parquet, GeoJSON) for ``pyemread``."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from .em_readers import PemSurvey, SdmSurvey, TemSurvey, read_pem, read_sdm, read_tem
from .encom_ses import EncomSession, read_encom_ses
from .ip_readers import (
    ElrecSurvey,
    GddSurvey,
    InvSection,
    IpPseudosection,
    MimdasCnvTimeSeries,
    read_elrec_dmp,
    read_gdd,
    read_inv_section,
    read_ip,
    read_mimdas_cnv,
)
from .skytem_skb import SkyTemSurvey, read_skytem_skb

EmIpDocument = (
    TemSurvey
    | PemSurvey
    | SdmSurvey
    | ElrecSurvey
    | GddSurvey
    | IpPseudosection
    | InvSection
    | MimdasCnvTimeSeries
    | EncomSession
    | SkyTemSurvey
)


def read_emip(path: str | Path) -> EmIpDocument:
    """Auto-detect and parse an EM, IP, or MT survey file by extension / header."""
    p = Path(path)
    ext = p.suffix.lower()
    if ext == ".tem":
        return read_tem(p)
    if ext == ".pem":
        return read_pem(p)
    if ext == ".sdm":
        return read_sdm(p)
    if ext == ".dmp":
        return read_elrec_dmp(p)
    if ext == ".gdd":
        return read_gdd(p)
    if ext == ".ip":
        return read_ip(p)
    if ext == ".inv":
        return read_inv_section(p)
    if ext == ".cnv":
        return read_mimdas_cnv(p)
    if ext == ".ses":
        return read_encom_ses(p)
    if ext == ".skb":
        return read_skytem_skb(p)
    raise ValueError(f"Unsupported EM/IP/MT file extension {ext!r} for {p.name}")


def to_rows(doc: EmIpDocument) -> list[dict[str, Any]]:
    """Convert any decoded EM/IP/MT survey object into a flat list of tabular row dicts."""
    if isinstance(doc, (TemSurvey, GddSurvey)):
        return [dict(r) for r in doc.rows]
    if isinstance(doc, PemSurvey):
        rows: list[dict[str, Any]] = []
        for s in doc.stations:
            r: dict[str, Any] = {"station": s.station, "component": s.component}
            for i, v in enumerate(s.channels):
                r[f"ch_{i:02d}"] = v
            rows.append(r)
        return rows
    if isinstance(doc, SdmSurvey):
        rows = []
        for b in doc.blocks:
            r = {
                "site": doc.site,
                "frequency_hz": b.frequency_hz,
                "bandwidth_hz": b.bandwidth_hz,
                "stacks": b.stacks,
                "harmonics": b.harmonics,
            }
            for i, v in enumerate(b.values):
                r[f"m_{i:02d}"] = v
            rows.append(r)
        return rows
    if isinstance(doc, ElrecSurvey):
        rows = []
        for rd in doc.readings:
            r = {
                "record_id": rd.record_id,
                "timestamp": rd.timestamp,
                "dipole": rd.dipole,
                "array_type": rd.array_type,
                "line": rd.line,
                "xc": rd.xc,
                "xp": rd.xp,
                "spacing_d": rd.spacing_d,
                "v_mv": rd.v_mv,
                "sp_mv": rd.sp_mv,
                "current_ma": rd.current_ma,
                "rs_kohm": rd.rs_kohm,
                "rho_ohm_m": rd.rho_ohm_m,
                "chargeability_mv_v": rd.chargeability_mv_v,
                "error_pct": rd.error_pct,
            }
            for i, v in enumerate(rd.windows_m, start=1):
                r[f"M{i}"] = v
            rows.append(r)
        return rows
    if isinstance(doc, IpPseudosection):
        rows = []
        for stn, filt, vals in zip(doc.stations, doc.filtered, doc.values, strict=True):
            for n_lvl, v in zip(doc.n_levels, vals, strict=True):
                if v is not None:
                    rows.append({"line": doc.line, "station": stn, "n": n_lvl, "value": v, "filtered": filt})
        return rows
    if isinstance(doc, InvSection):
        return [{"x": x, "z": z, "value": v} for x, z, v in doc.points]
    if isinstance(doc, MimdasCnvTimeSeries):
        dt = (1.0 / doc.sample_rate_hz) if doc.sample_rate_hz else None
        scale = doc.dau_cal[0] if len(doc.dau_cal) >= 1 else 1.0
        offset = doc.dau_cal[1] if len(doc.dau_cal) >= 2 else 0.0
        return [
            {
                "sample_idx": i,
                "time_s": (i * dt if dt is not None else None),
                "raw_count": c,
                "volts": float(c) * scale + offset,
            }
            for i, c in enumerate(doc.raw_counts)
        ]
    if isinstance(doc, EncomSession):
        rows = []
        for ln in doc.lines:
            n_s = ln.n_samples
            for i in range(n_s):
                row: dict[str, Any] = {"line": ln.name, "sample_idx": i}
                for cname, ch in ln.channels.items():
                    row[cname] = ch.values[i] if i < len(ch.values) else None
                rows.append(row)
        return rows
    if isinstance(doc, SkyTemSurvey):
        rows = []
        for rec in doc.records:
            row = {
                "record_index": rec.record_index,
                "start_time": rec.start_time.isoformat(timespec="milliseconds"),
                "end_time": rec.end_time.isoformat(timespec="milliseconds"),
                "soft_ch_id": rec.soft_ch_id,
                "hard_ch_id": rec.hard_ch_id,
                "moment_id": rec.moment_id,
                "n_transients": rec.n_transients,
                "n_gates": rec.n_gates,
            }
            for gi, val in enumerate(rec.scaled_values, start=1):
                row[f"g{gi:02d}"] = val
            rows.append(row)
        return rows
    raise TypeError(f"Unsupported document type: {type(doc).__name__}")


def export_csv(doc: EmIpDocument, out_path: str | Path) -> Path:
    """Export any decoded EM/IP/MT survey to a flat CSV table (zero dependencies)."""
    rows = to_rows(doc)
    path = Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return path
    fieldnames = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if v is None else v) for k, v in r.items()})
    return path


def export_parquet(doc: EmIpDocument, out_path: str | Path) -> Path:
    """Export any decoded EM/IP/MT survey to Apache Parquet (requires optional ``pyarrow``)."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    rows = to_rows(doc)
    path = Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    table = pa.Table.from_pylist(rows)
    pq.write_table(table, path)
    return path


def export_geojson(doc: TemSurvey | PemSurvey | EncomSession, out_path: str | Path) -> Path:
    """Export geolocated ``.tem`` GPS stations, ``.pem`` loops/collars, or Encom ``.ses`` loops & survey lines to GeoJSON."""
    features: list[dict[str, Any]] = []
    if isinstance(doc, PemSurvey):
        if len(doc.loop_coords) >= 3:
            ring = [[x, y, z] for x, y, z, _ in doc.loop_coords]
            if ring[0] != ring[-1]:
                ring.append(ring[0])
            features.append(
                {
                    "type": "Feature",
                    "properties": {
                        "kind": "tx_loop",
                        "project": doc.project,
                        "loop": doc.loop_name,
                        "peak_current_a": doc.peak_current_a,
                    },
                    "geometry": {"type": "Polygon", "coordinates": [ring]},
                }
            )
        if doc.profile_coords:
            x0, y0, z0, _, _ = doc.profile_coords[0]
            features.append(
                {
                    "type": "Feature",
                    "properties": {"kind": "collar_or_start", "line_or_hole": doc.line_or_hole, "n_stations": len(doc.stations)},
                    "geometry": {"type": "Point", "coordinates": [x0, y0, z0]},
                }
            )
    elif isinstance(doc, TemSurvey):
        for r in doc.rows:
            x = r.get("RX_GPS_EASTING") or r.get("EAST")
            y = r.get("RX_GPS_NORTHING") or r.get("NORTH")
            z = r.get("RX_GPS_ELEV") or r.get("RL")
            if isinstance(x, (int, float)) and isinstance(y, (int, float)):
                coords = [float(x), float(y), float(z)] if isinstance(z, (int, float)) else [float(x), float(y)]
                features.append(
                    {
                        "type": "Feature",
                        "properties": {"station": r.get("STN"), "line": r.get("LINE"), "reading": r.get("RDNG")},
                        "geometry": {"type": "Point", "coordinates": coords},
                    }
                )
    elif isinstance(doc, EncomSession):
        for loop in doc.loops:
            if len(loop.vertices) >= 3:
                ring = [[vx, vy, vz] for vx, vy, vz in loop.vertices]
                if ring[0] != ring[-1]:
                    ring.append(ring[0])
                features.append(
                    {
                        "type": "Feature",
                        "properties": {
                            "kind": "tx_loop",
                            "name": loop.name,
                            "units": loop.units,
                            "tx_area": loop.tx_area,
                            "rx_area": loop.rx_area,
                        },
                        "geometry": {"type": "Polygon", "coordinates": [ring]},
                    }
                )
        for ln in doc.lines:
            x_ch = next((ln.channels[k] for k in ln.channels if k.upper() in ("X", "EAST", "EASTING")), None)
            y_ch = next((ln.channels[k] for k in ln.channels if k.upper() in ("Y", "NORTH", "NORTHING")), None)
            if x_ch and y_ch:
                coords = [
                    [float(x), float(y)]
                    for x, y in zip(x_ch.values, y_ch.values, strict=False)
                    if x is not None and y is not None
                ]
                if len(coords) >= 2:
                    features.append(
                        {
                            "type": "Feature",
                            "properties": {"kind": "survey_line", "line": ln.name, "n_samples": len(coords)},
                            "geometry": {"type": "LineString", "coordinates": coords},
                        }
                    )
    else:
        raise TypeError("export_geojson supports geolocated TemSurvey, PemSurvey, and EncomSession documents")

    fc = {"type": "FeatureCollection", "name": doc.source_name, "features": features}
    path = Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(fc, indent=2), encoding="utf-8")
    return path
