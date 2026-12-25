"""Clean-room parsers for ground Induced Polarization (IP), Resistivity & MIMDAS formats:

- IRIS Instruments ELREC ``.dmp`` receiver dumps (``read_elrec_dmp``)
- Instrumentation GDD ``.gdd`` IP receiver dumps (``read_gdd``)
- Geosoft / Abitibi IP pseudosection ``.ip`` files (``read_ip``)
- 2D IP/resistivity inversion section ``.inv`` grids (``read_inv_section``)
- GRS MIMDAS 3D IP / MT ``.cnv`` time-series files (MATLAB v4 binary, ``read_mimdas_cnv``)
"""

from __future__ import annotations

import array
import math
import re
import struct
from dataclasses import dataclass
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class ElrecReading:
    """Single station/dipole reading from an IRIS ELREC ``.dmp`` receiver dump."""

    record_id: int
    timestamp: str
    dipole: int | None
    array_type: str
    v_mv: float | None
    sp_mv: float | None
    current_ma: float | None
    rs_kohm: float | None
    rho_ohm_m: float | None
    chargeability_mv_v: float | None
    error_pct: float | None
    xc: float | None
    xp: float | None
    spacing_d: float | None
    line: float | None
    windows_m: tuple[float, ...]
    window_widths_ms: tuple[float, ...]


@dataclass(frozen=True)
class ElrecSurvey:
    """Decoded IRIS Instruments ELREC ``.dmp`` survey file."""

    source_name: str
    instrument: str
    readings: tuple[ElrecReading, ...]


@dataclass(frozen=True)
class GddSurvey:
    """Decoded Instrumentation GDD ``.gdd`` IP receiver dump."""

    source_name: str
    version_ppc: str
    version_rx: str
    rx_serial: str
    project: str
    n_windows: int
    delay_ms: float | None
    window_widths_ms: tuple[float, ...]
    columns: tuple[str, ...]
    rows: tuple[dict[str, float | str | None], ...]


@dataclass(frozen=True)
class IpPseudosection:
    """Decoded Geosoft / Abitibi IP pseudosection ``.ip`` file."""

    source_name: str
    project: str
    line: str
    array_type: str
    dipole: float | None
    units: str
    res_unit: str
    window_timings_ms: tuple[float, ...]
    metadata: dict[str, str]
    n_levels: tuple[int, ...]
    stations: tuple[float, ...]
    filtered: tuple[float | None, ...]
    values: tuple[tuple[float | None, ...], ...]  # rows x n_levels


@dataclass(frozen=True)
class InvSection:
    """Decoded 2D IP/resistivity section ``.inv`` ASCII grid."""

    source_name: str
    header: str
    dx: float | None
    dz: float | None
    array_type: str
    points: tuple[tuple[float, float, float | None], ...]  # (x, z, value)


@dataclass(frozen=True)
class MimdasCnvTimeSeries:
    """Decoded GRS MIMDAS (``DirtBurglar``) 3D IP / MT ``.cnv`` time-series (MATLAB v4 binary)."""

    source_name: str
    job_id: str
    event_type: str
    event_no: int | None
    dau_no: int | None
    rx_site: str
    sensor_id: str
    sample_rate_hz: float | None
    start_time: tuple[float, ...]
    dau_cal: tuple[float, ...]  # (scale, offset) converting ADC counts to Volts
    raw_counts: array.array
    metadata: dict[str, Any]
    eof_remainder_bytes: int = 0

    @property
    def n_samples(self) -> int:
        return len(self.raw_counts)

    @property
    def calibrated_volts(self) -> list[float]:
        """Return ``raw_counts`` scaled by ``dau_cal`` (``count * scale + offset``)."""
        scale = self.dau_cal[0] if len(self.dau_cal) >= 1 else 1.0
        offset = self.dau_cal[1] if len(self.dau_cal) >= 2 else 0.0
        return [float(c) * scale + offset for c in self.raw_counts]


def _float_or_none(tok: str) -> float | None:
    t = tok.strip()
    if not t or t in ("*", "-", "NaN", "nan", "NULL", "9999999.00", "9999999"):
        return None
    try:
        v = float(t)
    except ValueError:
        return None
    return None if not math.isfinite(v) else v


def read_elrec_dmp(source: str | Path, *, is_text: bool = False, source_name: str | None = None) -> ElrecSurvey:
    """Read an IRIS Instruments ELREC (ELREC 6 / Pro) ``.dmp`` ASCII dump."""
    if is_text:
        text = str(source)
        name = source_name or "<text>"
    else:
        p = Path(source)
        text = p.read_text(encoding="latin1", errors="replace")
        name = source_name or p.name

    instrument = ""
    m_inst = re.search(r"\*\s*(ELREC[^*]+)\*", text)
    if m_inst:
        instrument = " ".join(m_inst.group(1).split())

    rec_splits = list(re.finditer(r"(?m)^#(\d+)\s+(.+)$", text))
    kv_re = re.compile(r"([A-Za-z0-9_]+)\s*=\s*([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)")
    readings: list[ElrecReading] = []

    for i, m in enumerate(rec_splits):
        start = m.end()
        end = rec_splits[i + 1].start() if i + 1 < len(rec_splits) else len(text)
        body = text[start:end]
        rec_id = int(m.group(1))
        ts = " ".join(m.group(2).split())

        dip_m = re.search(r"dipole\s+(\d+)", body, re.IGNORECASE)
        dipole = int(dip_m.group(1)) if dip_m else None
        arr_m = re.search(r"(Dipole\s+Dipole|Pole\s+Dipole|Pole\s+Pole|Wenner|Schlumberger|Gradient)\s+array", body, re.IGNORECASE)
        array_type = arr_m.group(1) if arr_m else ""

        kv = {k: float(v) for k, v in kv_re.findall(body)}
        m_wins = [kv[k] for k in sorted((x for x in kv if re.fullmatch(r"M\d+", x)), key=lambda s: int(s[1:]))]
        t_wins = [kv[k] for k in sorted((x for x in kv if re.fullmatch(r"T_M\d+", x)), key=lambda s: int(s[3:]))]

        readings.append(
            ElrecReading(
                record_id=rec_id,
                timestamp=ts,
                dipole=dipole,
                array_type=array_type,
                v_mv=kv.get("V"),
                sp_mv=kv.get("Sp"),
                current_ma=kv.get("I"),
                rs_kohm=kv.get("Rs"),
                rho_ohm_m=kv.get("Ro"),
                chargeability_mv_v=kv.get("M"),
                error_pct=kv.get("E"),
                xc=kv.get("XC"),
                xp=kv.get("XP"),
                spacing_d=kv.get("D"),
                line=kv.get("Line"),
                windows_m=tuple(m_wins),
                window_widths_ms=tuple(t_wins),
            )
        )

    return ElrecSurvey(source_name=name, instrument=instrument, readings=tuple(readings))


def read_gdd(source: str | Path, *, is_text: bool = False, source_name: str | None = None) -> GddSurvey:
    """Read an Instrumentation GDD ``.gdd`` IP receiver dump file."""
    if is_text:
        text = str(source)
        name = source_name or "<text>"
    else:
        p = Path(source)
        text = p.read_text(encoding="latin1", errors="replace")
        name = source_name or p.name

    ver_ppc = ver_rx = rx_sn = project = ""
    n_win = 0
    delay_ms: float | None = None
    widths: tuple[float, ...] = ()
    columns: tuple[str, ...] = ()
    rows: list[dict[str, float | str | None]] = []

    for raw_ln in text.splitlines():
        ln = raw_ln.strip()
        if not ln:
            continue
        if ln.startswith("Version PPC:"):
            m1 = re.search(r"Version PPC:\s*([^\s]+)", ln)
            m2 = re.search(r"Version Rx:\s*([^\s]+)", ln)
            m3 = re.search(r"Rx SN:\s*([^\s]+)", ln)
            ver_ppc = m1.group(1) if m1 else ""
            ver_rx = m2.group(1) if m2 else ""
            rx_sn = m3.group(1) if m3 else ""
            continue
        if ln.startswith("Project:"):
            project = ln.split(":", 1)[1].strip()
            continue
        if ln.startswith("Windows:"):
            mw = re.search(r"Windows:\s*(\d+)", ln)
            md = re.search(r"Delay\s*\(ms\):\s*([0-9.]+)", ln)
            mt = re.search(r"Timing\s*\(ms\):\s*(.+)$", ln)
            n_win = int(mw.group(1)) if mw else 0
            delay_ms = float(md.group(1)) if md else None
            if mt:
                widths = tuple(float(x) for x in re.findall(r"[0-9.]+", mt.group(1)))
            continue
        if not columns and (ln.startswith("Mem ") or ln.startswith("Mem\t")):
            columns = tuple(ln.split())
            continue
        if columns:
            toks = ln.split()
            if len(toks) < 5 or not toks[0].isdigit():
                continue
            rec: dict[str, float | str | None] = {}
            for idx, col in enumerate(columns):
                if idx < len(toks):
                    if col in ("Date", "Hour", "Array", "Dir"):
                        rec[col] = toks[idx]
                    else:
                        fv = _float_or_none(toks[idx])
                        rec[col] = fv if fv is not None else toks[idx]
                else:
                    rec[col] = None
            rows.append(rec)

    return GddSurvey(
        source_name=name,
        version_ppc=ver_ppc,
        version_rx=ver_rx,
        rx_serial=rx_sn,
        project=project,
        n_windows=n_win or len(widths),
        delay_ms=delay_ms,
        window_widths_ms=widths,
        columns=columns,
        rows=tuple(rows),
    )


def read_ip(source: str | Path, *, is_text: bool = False, source_name: str | None = None) -> IpPseudosection:
    """Read a Geosoft / Abitibi IP pseudosection ``.ip`` file."""
    if is_text:
        text = str(source)
        name = source_name or "<text>"
    else:
        p = Path(source)
        text = p.read_text(encoding="latin1", errors="replace")
        name = source_name or p.name

    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    meta: dict[str, str] = {}
    project = ""
    kv_re = re.compile(r"([A-Z0-9_]+)[:=]([^\s]+)")
    hdr_idx = -1

    for i, ln in enumerate(lines):
        if ln.lower().startswith("stn "):
            hdr_idx = i
            break
        pairs = kv_re.findall(ln)
        if pairs:
            for k, v in pairs:
                meta[k] = v
        elif i == 0:
            project = ln

    if not project:
        project = meta.get("PROJECT", "")
    timings: tuple[float, ...] = ()
    if "T" in meta:
        timings = tuple(float(x) for x in meta["T"].split(",") if x.strip())

    cols = lines[hdr_idx].split() if hdr_idx >= 0 else []
    n_levels = tuple(int(c.split("=")[1]) for c in cols if c.lower().startswith("n="))
    has_filt = len(cols) >= 2 and cols[1].lower() == "filt"
    val_start = 2 if has_filt else 1

    stations: list[float] = []
    filtered: list[float | None] = []
    values: list[tuple[float | None, ...]] = []
    if hdr_idx >= 0:
        for ln in lines[hdr_idx + 1 :]:
            toks = ln.split()
            if len(toks) < 2:
                continue
            stn = _float_or_none(toks[0])
            if stn is None:
                continue
            stations.append(stn)
            filtered.append(_float_or_none(toks[1]) if has_filt else None)
            row_vals = [_float_or_none(toks[val_start + j]) if val_start + j < len(toks) else None for j in range(len(n_levels))]
            values.append(tuple(row_vals))

    return IpPseudosection(
        source_name=name,
        project=project,
        line=meta.get("LINE", ""),
        array_type=meta.get("ARRAY", ""),
        dipole=_float_or_none(meta.get("DIPOLE", "")),
        units=meta.get("UNITS", ""),
        res_unit=meta.get("RES_UNIT", ""),
        window_timings_ms=timings,
        metadata=meta,
        n_levels=n_levels,
        stations=tuple(stations),
        filtered=tuple(filtered),
        values=tuple(values),
    )


def read_inv_section(source: str | Path, *, is_text: bool = False, source_name: str | None = None) -> InvSection:
    """Read an Abitibi/Geosoft 2D ``.inv`` inversion section ASCII file."""
    if is_text:
        text = str(source)
        name = source_name or "<text>"
    else:
        p = Path(source)
        text = p.read_text(encoding="latin1", errors="replace")
        name = source_name or p.name

    header = ""
    dx = dz = None
    array_type = ""
    points: list[tuple[float, float, float | None]] = []

    for raw_ln in text.splitlines():
        ln = raw_ln.strip()
        if not ln:
            continue
        if ln.startswith("/"):
            header = ln[1:].strip()
            toks = header.split()
            if len(toks) >= 2:
                dx = _float_or_none(toks[0])
                dz = _float_or_none(toks[1])
            if toks:
                array_type = toks[-1]
            continue
        if ln.lower().startswith("line "):
            continue
        toks = ln.split()
        if len(toks) >= 3:
            x = _float_or_none(toks[0])
            z = _float_or_none(toks[1])
            if x is not None and z is not None:
                points.append((x, z, _float_or_none(toks[2])))

    return InvSection(source_name=name, header=header, dx=dx, dz=dz, array_type=array_type, points=tuple(points))


_MAT4_DTYPE: dict[int, tuple[str, int]] = {
    0: ("d", 8),  # IEEE float64
    1: ("f", 4),  # IEEE float32
    2: ("i", 4),  # int32
    3: ("h", 2),  # int16
    4: ("H", 2),  # uint16
    5: ("B", 1),  # uint8
}


def read_mimdas_cnv(source: str | Path | bytes, *, source_name: str | None = None) -> MimdasCnvTimeSeries:
    """Read a GRS MIMDAS 3D IP / MT ``.cnv`` time-series file (MATLAB Level 4 binary).

    Pure-Python zero-dependency MATLAB v4 reader; note ``scipy.io.loadmat()``
    also reads these files natively.
    """
    if isinstance(source, (bytes, bytearray, memoryview)):
        raw = bytes(source)
        name = source_name or "<bytes>"
    else:
        p = Path(source)
        raw = p.read_bytes()
        name = source_name or p.name

    pos = 0
    n_bytes = len(raw)
    matrices: dict[str, Any] = {}
    raw_counts: array.array = array.array("d")

    while pos + 20 <= n_bytes:
        mopt, mrows, ncols, imagf, namlen = struct.unpack_from("<5I", raw, pos)
        # Validate MOPT header (little-endian 0..59 or big-endian 1000..1059)
        m_code = mopt // 1000
        if m_code not in (0, 1) or namlen == 0 or namlen > 128 or pos + 20 + namlen > n_bytes:
            break
        p_code = (mopt // 10) % 10
        t_code = mopt % 10
        if p_code not in _MAT4_DTYPE or t_code not in (0, 1):
            break
        endian = "<" if m_code == 0 else ">"
        fmt_ch, item_sz = _MAT4_DTYPE[p_code]
        pos += 20
        mname = raw[pos : pos + namlen].split(b"\x00", 1)[0].decode("latin1", errors="replace")
        pos += namlen
        count = mrows * ncols
        byte_len = count * item_sz
        if pos + byte_len * (2 if imagf else 1) > n_bytes:
            raise ValueError(f"Truncated MATLAB v4 matrix {mname!r} in {name}")

        if mname == "data" and t_code == 0 and endian == "<":
            arr = array.array(fmt_ch)
            arr.frombytes(raw[pos : pos + byte_len])
            raw_counts = arr
            matrices[mname] = f"<{fmt_ch}[{mrows}x{ncols}]>"
        else:
            vals = struct.unpack_from(f"{endian}{count}{fmt_ch}", raw, pos)
            if t_code == 1:
                matrices[mname] = "".join(chr(int(round(v))) for v in vals).rstrip("\x00")
            elif count == 1:
                matrices[mname] = vals[0]
            else:
                matrices[mname] = vals
        pos += byte_len * (2 if imagf else 1)

    if not matrices:
        raise ValueError(f"No valid MATLAB v4 matrices found in {name}")

    def _opt_int(val: Any) -> int | None:
        return int(round(val)) if isinstance(val, (int, float)) and math.isfinite(val) else None

    def _opt_float(val: Any) -> float | None:
        return float(val) if isinstance(val, (int, float)) and math.isfinite(val) else None

    def _tuple_floats(val: Any) -> tuple[float, ...]:
        if isinstance(val, tuple):
            return tuple(float(v) for v in val)
        if isinstance(val, (int, float)):
            return (float(val),)
        return ()

    return MimdasCnvTimeSeries(
        source_name=name,
        job_id=str(matrices.get("job_id", "")),
        event_type=str(matrices.get("event_type", "")),
        event_no=_opt_int(matrices.get("event_no")),
        dau_no=_opt_int(matrices.get("dau_no")),
        rx_site=str(matrices.get("rx_site", "")),
        sensor_id=str(matrices.get("sensor_id", "")),
        sample_rate_hz=_opt_float(matrices.get("fs")),
        start_time=_tuple_floats(matrices.get("start")),
        dau_cal=_tuple_floats(matrices.get("dau_cal")),
        raw_counts=raw_counts,
        metadata={k: v for k, v in matrices.items() if k != "data"},
        eof_remainder_bytes=n_bytes - pos,
    )
