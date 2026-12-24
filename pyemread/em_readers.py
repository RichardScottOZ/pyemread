"""Clean-room parsers for ground & borehole EM/TEM/MT ASCII survey formats:

- EMIT SMARTem24 ``.tem`` (``read_tem``)
- Crone Geophysics Pulse EM ``.pem`` (``read_pem``)
- Quantec Titan-24 / MT Spectral Density Matrix ``.sdm`` (``read_sdm``)
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

_DUMMY_SDM = 1.0e30


@dataclass(frozen=True)
class TemSurvey:
    """Decoded EMIT SMARTem24 ``.tem`` survey file."""

    source_name: str
    metadata: dict[str, str]
    notes: tuple[str, ...]
    time_starts_ms: tuple[float, ...]
    time_ends_ms: tuple[float, ...]
    columns: tuple[str, ...]
    rows: tuple[dict[str, float | str | None], ...]

    @property
    def n_readings(self) -> int:
        return len(self.rows)

    @property
    def time_centers_ms(self) -> tuple[float, ...]:
        return tuple(0.5 * (a + b) for a, b in zip(self.time_starts_ms, self.time_ends_ms, strict=False))


@dataclass(frozen=True)
class PemStation:
    """Single Crone Pulse EM station / borehole depth reading."""

    station: float
    component: str
    header_tokens: tuple[str, ...]
    channels: tuple[float, ...]  # PP + off-time decay channels


@dataclass(frozen=True)
class PemSurvey:
    """Decoded Crone Geophysics Pulse EM ``.pem`` file."""

    source_name: str
    format_code: str
    units: str
    operator: str
    peak_current_a: float | None
    client: str
    project: str
    line_or_hole: str
    loop_name: str
    date: str
    survey_mode: str
    tags: dict[str, str]
    loop_coords: tuple[tuple[float, float, float, int], ...]  # (x, y, z, unit_code)
    profile_coords: tuple[tuple[float, float, float, int, float | None], ...]
    time_edges_s: tuple[float, ...]
    stations: tuple[PemStation, ...]


@dataclass(frozen=True)
class SdmFrequencyBlock:
    """Single frequency block inside a Quantec ``.sdm`` spectral density matrix file."""

    frequency_hz: float
    bandwidth_hz: float
    stacks: int
    harmonics: int
    values: tuple[float | None, ...]  # flattened matrix values (1e32 masked to None)


@dataclass(frozen=True)
class SdmSurvey:
    """Decoded Quantec Titan-24 / MT ``.sdm`` file."""

    source_name: str
    site: str
    n_freq: int
    spec_rot_deg: float
    blocks: tuple[SdmFrequencyBlock, ...]


def _parse_float_or_none(tok: str) -> float | None:
    t = tok.strip()
    if not t or t in ("*", "NaN", "nan", "NULL", "-"):
        return None
    try:
        v = float(t)
    except ValueError:
        return None
    return None if not math.isfinite(v) else v


def read_tem(source: str | Path | str, *, is_text: bool = False, source_name: str | None = None) -> TemSurvey:
    """Read an EMIT SMARTem24 (or tab-delimited UREM) ``.tem`` file."""
    if is_text:
        text = str(source)
        name = source_name or "<text>"
    else:
        p = Path(source)
        text = p.read_text(encoding="latin1", errors="replace")
        name = source_name or p.name

    lines = text.splitlines()
    metadata: dict[str, str] = {}
    notes: list[str] = []
    t_starts: tuple[float, ...] = ()
    t_ends: tuple[float, ...] = ()
    columns: tuple[str, ...] = ()
    rows: list[dict[str, float | str | None]] = []
    cur_line = ""

    kv_re = re.compile(r"([A-Z0-9_]+):([^\s]+)")
    for raw_ln in lines:
        ln = raw_ln.strip()
        if not ln:
            continue
        if ln.startswith("/TIMESSTART"):
            rhs = ln.split("=", 1)[1] if "=" in ln else ""
            t_starts = tuple(float(x) for x in rhs.split(",") if x.strip())
            continue
        if ln.startswith("/TIMESEND"):
            rhs = ln.split("=", 1)[1] if "=" in ln else ""
            t_ends = tuple(float(x) for x in rhs.split(",") if x.strip())
            continue
        if ln.startswith("/NOTE"):
            notes.append(ln[5:].strip())
            continue
        if ln.startswith("/"):
            continue
        if ln.startswith("EXPORTED SMARTem") or ln.startswith("DATATYPE:"):
            for k, v in kv_re.findall(ln):
                metadata[k] = v
            continue
        if ln.startswith("LINE:"):
            cur_line = ln.split(":", 1)[1].strip()
            continue
        if not columns and (ln.startswith("STN") or ln.lower().startswith("station\t") or ln.lower().startswith("station ")):
            columns = tuple(ln.split())
            continue
        if columns:
            toks = ln.split()
            if len(toks) < 2:
                continue
            # Ensure first token looks numeric (station)
            if _parse_float_or_none(toks[0]) is None:
                continue
            rec: dict[str, float | str | None] = {}
            if cur_line:
                rec["LINE"] = cur_line
            for idx, col in enumerate(columns):
                if idx < len(toks):
                    fv = _parse_float_or_none(toks[idx])
                    rec[col] = fv if fv is not None else toks[idx]
                else:
                    rec[col] = None
            # Capture any extra trailing gate values beyond named header columns
            if len(toks) > len(columns):
                for j, tok in enumerate(toks[len(columns) :], start=1):
                    rec[f"CH_EXTRA_{j}"] = _parse_float_or_none(tok)
            rows.append(rec)

    return TemSurvey(
        source_name=name,
        metadata=metadata,
        notes=tuple(notes),
        time_starts_ms=t_starts,
        time_ends_ms=t_ends,
        columns=columns,
        rows=tuple(rows),
    )


def read_pem(source: str | Path, *, is_text: bool = False, source_name: str | None = None) -> PemSurvey:
    """Read a Crone Geophysics Pulse EM ``.pem`` ASCII file."""
    if is_text:
        text = str(source)
        name = source_name or "<text>"
    else:
        p = Path(source)
        text = p.read_text(encoding="latin1", errors="replace")
        name = source_name or p.name

    lines = text.splitlines()
    tags: dict[str, str] = {}
    loop_coords: list[tuple[float, float, float, int]] = []
    profile_coords: list[tuple[float, float, float, int, float | None]] = []

    idx = 0
    tag_re = re.compile(r"^<([A-Z0-9_]+)>\s*(.*)$")
    # 1) Parse leading <TAG> and ~ comment section
    while idx < len(lines):
        ln = lines[idx].strip()
        if not ln or ln.startswith("~"):
            idx += 1
            continue
        m = tag_re.match(ln)
        if not m:
            break
        tkey, raw_val = m.group(1), m.group(2)
        val = raw_val.split("~", 1)[0].strip()
        if re.fullmatch(r"L\d+", tkey):
            pts = val.split()
            if len(pts) >= 4:
                loop_coords.append((float(pts[0]), float(pts[1]), float(pts[2]), int(float(pts[3]))))
        elif re.fullmatch(r"P\d+", tkey):
            pts = val.split()
            if len(pts) >= 4:
                stn_v = float(pts[4]) if len(pts) >= 5 else None
                profile_coords.append((float(pts[0]), float(pts[1]), float(pts[2]), int(float(pts[3])), stn_v))
        elif tkey != "GEN":
            tags[tkey] = val
        idx += 1

    # 2) Parse 6-7 line survey metadata header up to blank line / time edges
    hdr_lines: list[str] = []
    while idx < len(lines) and len(hdr_lines) < 7:
        ln = lines[idx].strip()
        idx += 1
        if not ln:
            break
        hdr_lines.append(ln)

    client = hdr_lines[0] if len(hdr_lines) > 0 else ""
    project = hdr_lines[1] if len(hdr_lines) > 1 else ""
    line_or_hole = hdr_lines[2] if len(hdr_lines) > 2 else ""
    loop_name = hdr_lines[3] if len(hdr_lines) > 3 else ""
    date_str = hdr_lines[4] if len(hdr_lines) > 4 else ""
    survey_mode = hdr_lines[5] if len(hdr_lines) > 5 else ""

    # 3) Parse time-window edges up to '$' delimiter
    time_edges: list[float] = []
    while idx < len(lines):
        ln = lines[idx].strip()
        idx += 1
        if ln == "$":
            break
        if not ln or ln.startswith("#"):
            continue
        for tok in ln.split():
            fv = _parse_float_or_none(tok)
            if fv is not None:
                time_edges.append(fv)

    # 4) Parse station blocks separated by blank lines
    stations: list[PemStation] = []
    cur_block: list[str] = []

    def _flush_block(blk: list[str]) -> None:
        if len(blk) < 2:
            return
        hdr_toks = blk[0].split()
        stn_val = _parse_float_or_none(hdr_toks[0])
        if stn_val is None:
            return
        comp = hdr_toks[1] if len(hdr_toks) > 1 else ""
        # Line 1 is often `D7 0 0 0 0 0 0 0` (channel-count / status line); channel values follow
        start_ch = 2 if (len(blk) >= 3 and blk[1].strip().startswith(("D", "d"))) else 1
        chans: list[float] = []
        for data_ln in blk[start_ch:]:
            for tok in data_ln.split():
                fv = _parse_float_or_none(tok)
                if fv is not None:
                    chans.append(fv)
        if chans:
            stations.append(PemStation(station=stn_val, component=comp, header_tokens=tuple(hdr_toks), channels=tuple(chans)))

    while idx < len(lines):
        ln = lines[idx].strip()
        idx += 1
        if not ln:
            _flush_block(cur_block)
            cur_block = []
        else:
            cur_block.append(ln)
    _flush_block(cur_block)

    cur_a = _parse_float_or_none(tags.get("CUR", ""))
    return PemSurvey(
        source_name=name,
        format_code=tags.get("FMT", ""),
        units=tags.get("UNI", ""),
        operator=tags.get("OPR", ""),
        peak_current_a=cur_a,
        client=client,
        project=project,
        line_or_hole=line_or_hole,
        loop_name=loop_name,
        date=date_str,
        survey_mode=survey_mode,
        tags=tags,
        loop_coords=tuple(loop_coords),
        profile_coords=tuple(profile_coords),
        time_edges_s=tuple(time_edges),
        stations=tuple(stations),
    )


def read_sdm(source: str | Path, *, is_text: bool = False, source_name: str | None = None) -> SdmSurvey:
    """Read a Quantec Titan-24 / MT ``.sdm`` spectral density matrix ASCII file."""
    if is_text:
        text = str(source)
        name = source_name or "<text>"
    else:
        p = Path(source)
        text = p.read_text(encoding="latin1", errors="replace")
        name = source_name or p.name

    site = ""
    n_freq = 0
    spec_rot = 0.0
    blocks: list[SdmFrequencyBlock] = []
    cur_hdr: tuple[float, float, int, int] | None = None
    cur_vals: list[float | None] = []

    def _flush() -> None:
        if cur_hdr is not None:
            blocks.append(
                SdmFrequencyBlock(
                    frequency_hz=cur_hdr[0],
                    bandwidth_hz=cur_hdr[1],
                    stacks=cur_hdr[2],
                    harmonics=cur_hdr[3],
                    values=tuple(cur_vals),
                )
            )

    for raw_ln in text.splitlines():
        ln = raw_ln.strip()
        if not ln:
            continue
        if ln.startswith("SITE"):
            site = ln.split(None, 1)[1].strip() if len(ln.split(None, 1)) > 1 else ""
        elif ln.startswith("NFREQ"):
            n_freq = int(ln.split()[1])
        elif ln.startswith("SPEC_ROT"):
            spec_rot = float(ln.split()[1])
        elif ln.startswith("FREQ/BW/STACKS/HARMS"):
            _flush()
            toks = ln.split()
            cur_hdr = (float(toks[1]), float(toks[2]), int(toks[3]), int(toks[4]))
            cur_vals = []
        elif cur_hdr is not None:
            for tok in ln.split():
                fv = _parse_float_or_none(tok)
                if fv is not None and abs(fv) >= _DUMMY_SDM:
                    fv = None
                cur_vals.append(fv)
    _flush()

    return SdmSurvey(
        source_name=name,
        site=site,
        n_freq=n_freq or len(blocks),
        spec_rot_deg=spec_rot,
        blocks=tuple(blocks),
    )
