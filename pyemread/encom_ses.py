"""Clean-room, read-only pure-Python reader for Encom EM Vision (``ETEM``) and
Encom ModelVision (``ETMV``) binary ``.ses`` session files.

Container structure (verified with 0 B EOF remainder across 16 public government
survey files from Quebec MERN EXAMINE and South Australia SARIG):
- ``0x000..0x103`` (260 B): fixed session header (magic ``ETEM`` or ``ETMV``,
  format version ``uint16``, app version, author, title, Unix timestamps).
- ``0x104..EOF``: contiguous TLV chunk stream ``<HHI`` = ``(tag_type, tag_flags,
  payload_len)`` + ``payload_len`` bytes:
  - ``type=2``: Project metadata
  - ``type=3``: Survey metadata
  - ``type=11``: Survey line header
  - ``type=12`` + ``type=13``: Channel header (76 B) + float32/float64 data array
  - ``type=17``: EM transmitter loop (1,060 B: name, units, vertex XYZ, areas)
  - ``type=21`` + ``type=22`` + ``type=23``: Embedded 2D float32 grid
  - ``type=41`` + ``type=45``: 3D geophysical plate / prism body model
  - ``type=71``: Survey notes / comments
"""

from __future__ import annotations

import array
import math
import struct
import sys
from dataclasses import dataclass, field
from pathlib import Path

ENCOM_SES_HEADER_SIZE = 0x104
ENCOM_SES_MAGICS = (b"ETEM", b"ETMV")
ENCOM_DUMMY_THRESHOLD = 1.0e29


def _cstr(buf: bytes) -> str:
    return buf.split(b"\x00", 1)[0].decode("latin1", errors="replace").strip()


def _clean_float(v: float) -> float | None:
    if not math.isfinite(v) or abs(v) >= ENCOM_DUMMY_THRESHOLD:
        return None
    return float(v)


def _unpack_floats(raw: bytes, fmt: str) -> list[float]:
    arr = array.array(fmt)
    arr.frombytes(raw)
    if sys.byteorder == "big":  # pragma: no cover
        arr.byteswap()
    return list(arr)


@dataclass
class EncomLoop:
    """EM Vision transmitter loop definition from chunk ``type=17`` (1,060 B)."""

    name: str
    description: str
    units: str
    vertices: list[tuple[float, float, float]] = field(default_factory=list)
    rx_area: float | None = None
    tx_area: float | None = None
    turnoff_ms: float | None = None
    base_time_ms: float | None = None


@dataclass
class EncomChannel:
    """Single survey line channel decoded from chunk pair ``type=12`` + ``type=13``."""

    name: str
    dtype: str  # "float32" or "float64"
    n_samples: int
    n_valid: int
    min_val: float | None
    max_val: float | None
    mean_val: float | None
    std_val: float | None
    values: list[float | None] = field(default_factory=list)


@dataclass
class EncomLine:
    """Survey line containing one or more decoded channels."""

    name: str
    channels: dict[str, EncomChannel] = field(default_factory=dict)

    @property
    def n_samples(self) -> int:
        return max((c.n_samples for c in self.channels.values()), default=0)


@dataclass
class EncomGrid:
    """Embedded 2D ``float32`` grid reconstructed from chunks ``type=21/22/23``."""

    name: str
    ny: int
    nx: int
    dx: float
    dy: float
    rotation: float
    null_value: float
    xmin: float
    xmax: float
    ymin: float
    ymax: float
    zmin: float
    zmax: float
    zmean: float
    zstd: float
    rows: list[list[float | None]] = field(default_factory=list)


@dataclass
class EncomBody:
    """3D geophysical model body / EM conductor plate from chunks ``type=41`` (+ optional ``type=45``)."""

    body_type: int
    body_subtype: int
    reference_xyz: tuple[float, float, float]
    center_xyz: tuple[float, float, float]
    dip_deg: float | None = None
    strike_deg: float | None = None
    bbox: tuple[float, float, float, float, float, float] | None = None
    dimensions: tuple[float | None, float | None, float | None, float | None] | None = None


@dataclass
class EncomSession:
    """Decoded Encom EM Vision (``ETEM``) or ModelVision (``ETMV``) ``.ses`` session."""

    source_name: str
    magic: str  # "ETEM" or "ETMV"
    format_version: int
    app_version: str
    author: str
    title: str
    created_unix: int
    modified_unix: int
    survey_name: str = ""
    notes: list[str] = field(default_factory=list)
    time_delays_ms: list[float] = field(default_factory=list)
    time_widths_ms: list[float] = field(default_factory=list)
    loops: list[EncomLoop] = field(default_factory=list)
    lines: list[EncomLine] = field(default_factory=list)
    grids: list[EncomGrid] = field(default_factory=list)
    bodies: list[EncomBody] = field(default_factory=list)
    chunk_count: int = 0
    eof_remainder_bytes: int = 0


def _parse_loop(body: bytes) -> EncomLoop:
    desc = _cstr(body[:0x80])
    name = _cstr(body[0x80:0x94])
    n_verts = struct.unpack_from("<I", body, 0x94)[0] if len(body) >= 0x98 else 0
    max_verts = min(n_verts, max(0, (min(len(body), 0x278) - 0x98) // 24))
    verts: list[tuple[float, float, float]] = []
    for k in range(max_verts):
        vx, vy, vz = struct.unpack_from("<3d", body, 0x98 + k * 24)
        if math.isfinite(vx) and math.isfinite(vy) and math.isfinite(vz):
            verts.append((vx, vy, vz))
    rx_area = tx_area = turnoff = base_t = None
    if len(body) >= 0x2A0:
        fvals = struct.unpack_from("<5d", body, 0x278)
        rx_area = _clean_float(fvals[0])
        tx_area = _clean_float(fvals[1])
        turnoff = _clean_float(fvals[2])
        base_t = _clean_float(fvals[4])
    units = _cstr(body[0x2B0:0x2D0]) if len(body) >= 0x2D0 else ""
    return EncomLoop(
        name=name,
        description=desc,
        units=units,
        vertices=verts,
        rx_area=rx_area,
        tx_area=tx_area,
        turnoff_ms=turnoff,
        base_time_ms=base_t,
    )


def _parse_body(body: bytes) -> EncomBody | None:
    if len(body) < 100:
        return None
    btype, bsub = struct.unpack_from("<2H", body, 0)
    rx, ry, rz = struct.unpack_from("<3d", body, 4)
    cx, cy, cz = struct.unpack_from("<3d", body, 28)
    dip_r = struct.unpack_from("<d", body, 84)[0]
    str_r = struct.unpack_from("<d", body, 92)[0]
    dip_deg = math.degrees(dip_r) if math.isfinite(dip_r) and abs(dip_r) <= 4.0 * math.pi else None
    strike_deg = math.degrees(str_r) if math.isfinite(str_r) and abs(str_r) <= 4.0 * math.pi else None
    bbox: tuple[float, float, float, float, float, float] | None = None
    if len(body) >= 156:
        b6 = struct.unpack_from("<6d", body, 108)
        if all(math.isfinite(x) and abs(x) < ENCOM_DUMMY_THRESHOLD for x in b6) and b6[0] <= b6[1] and b6[2] <= b6[3]:
            bbox = (b6[0], b6[1], b6[2], b6[3], b6[4], b6[5])
    return EncomBody(
        body_type=btype,
        body_subtype=bsub,
        reference_xyz=(rx, ry, rz),
        center_xyz=(cx, cy, cz),
        dip_deg=dip_deg,
        strike_deg=strike_deg,
        bbox=bbox,
    )


def read_encom_ses(source: str | Path | bytes | bytearray | memoryview) -> EncomSession:
    """Read an Encom EM Vision (``ETEM``) or ModelVision (``ETMV``) ``.ses`` file."""
    if isinstance(source, (bytes, bytearray, memoryview)):
        raw = bytes(source)
        src_name = "<bytes>"
    else:
        p = Path(source)
        raw = p.read_bytes()
        src_name = p.name

    if len(raw) < ENCOM_SES_HEADER_SIZE or raw[:4] not in ENCOM_SES_MAGICS:
        raise ValueError(f"Not an Encom ETEM/ETMV .ses file: got magic {raw[:4]!r}")

    magic = raw[:4].decode("ascii")
    fmt_ver = struct.unpack_from("<H", raw, 4)[0]
    app_ver = _cstr(raw[6:11])
    author = _cstr(raw[11:19])
    title = _cstr(raw[19:80])
    created_u, modified_u = struct.unpack_from("<2I", raw, 0x50)

    session = EncomSession(
        source_name=src_name,
        magic=magic,
        format_version=fmt_ver,
        app_version=app_ver,
        author=author,
        title=title,
        created_unix=created_u,
        modified_unix=modified_u,
    )

    pos = ENCOM_SES_HEADER_SIZE
    n_bytes = len(raw)
    cur_line: EncomLine | None = None
    pending_ch: EncomChannel | None = None
    pending_header_ch_name: str | None = None
    pending_header_ch_n: int = 0
    cur_grid: EncomGrid | None = None
    last_body: EncomBody | None = None
    unnamed_idx = 0

    while pos + 8 <= n_bytes:
        tt, _tf, clen = struct.unpack_from("<HHI", raw, pos)
        end = pos + 8 + clen
        if end > n_bytes:
            break
        body = raw[pos + 8 : end]
        pos = end
        session.chunk_count += 1

        if tt == 3:
            session.survey_name = _cstr(body[:64])
        elif tt == 71:
            txt = _cstr(body)
            if txt:
                session.notes.append(txt)
        elif tt == 17:
            session.loops.append(_parse_loop(body))
            cur_line = None
            pending_ch = None
        elif tt == 11:
            lname = _cstr(body[:32]) or f"LINE_{len(session.lines) + 1}"
            cur_line = EncomLine(name=lname)
            session.lines.append(cur_line)
            pending_ch = None
            pending_header_ch_name = None
        elif tt == 12 and len(body) >= 72:
            cname = _cstr(body[:32])
            n_samp, n_valid = struct.unpack_from("<2I", body, 32)
            cmin, cmax = struct.unpack_from("<2f", body, 40)
            cstd, cmean = struct.unpack_from("<2f", body, 64)
            if cur_line is None:
                pending_header_ch_name = cname.upper()
                pending_header_ch_n = n_samp
                pending_ch = None
            else:
                if not cname:
                    unnamed_idx += 1
                    cname = f"STATION_OR_CH_{unnamed_idx}"
                ch = EncomChannel(
                    name=cname,
                    dtype="float32",
                    n_samples=n_samp,
                    n_valid=n_valid,
                    min_val=_clean_float(cmin),
                    max_val=_clean_float(cmax),
                    mean_val=_clean_float(cmean),
                    std_val=_clean_float(cstd),
                )
                cur_line.channels[cname] = ch
                pending_ch = ch
                pending_header_ch_name = None
        elif tt == 13:
            if pending_header_ch_name and pending_header_ch_n > 0:
                if len(body) == pending_header_ch_n * 4:
                    vals = _unpack_floats(body, "f")
                elif len(body) == pending_header_ch_n * 8:
                    vals = _unpack_floats(body, "d")
                else:
                    vals = []
                if pending_header_ch_name == "DELAY" and vals:
                    session.time_delays_ms = vals
                elif pending_header_ch_name == "WIDTH" and vals:
                    session.time_widths_ms = vals
                pending_header_ch_name = None
            elif pending_ch is not None and not pending_ch.values and pending_ch.n_samples > 0:
                n_s = pending_ch.n_samples
                if len(body) == n_s * 4:
                    pending_ch.dtype = "float32"
                    pending_ch.values = [_clean_float(v) for v in _unpack_floats(body, "f")]
                elif len(body) == n_s * 8:
                    pending_ch.dtype = "float64"
                    pending_ch.values = [_clean_float(v) for v in _unpack_floats(body, "d")]
                pending_ch = None
        elif tt == 21 and len(body) >= 144:
            gname = _cstr(body[:32])
            ny, nx = struct.unpack_from("<2I", body, 32)
            dx, dy, rot, null_v, _z0, xmin, xmax, ymin, ymax, zmin, zmax, zmean, zstd = struct.unpack_from("<13d", body, 40)
            cur_grid = EncomGrid(
                name=gname,
                ny=ny,
                nx=nx,
                dx=dx,
                dy=dy,
                rotation=rot,
                null_value=null_v,
                xmin=xmin,
                xmax=xmax,
                ymin=ymin,
                ymax=ymax,
                zmin=zmin,
                zmax=zmax,
                zmean=zmean,
                zstd=zstd,
            )
            session.grids.append(cur_grid)
        elif tt == 23 and cur_grid is not None and len(cur_grid.rows) < cur_grid.ny:
            if len(body) == cur_grid.nx * 4:
                raw_row = _unpack_floats(body, "f")
                nv = cur_grid.null_value
                row_clean = [
                    None
                    if (not math.isfinite(v) or abs(v) >= ENCOM_DUMMY_THRESHOLD or (abs(nv) > 1e3 and math.isclose(v, nv, rel_tol=1e-5)))
                    else float(v)
                    for v in raw_row
                ]
                cur_grid.rows.append(row_clean)
        elif tt == 41:
            last_body = _parse_body(body)
            if last_body is not None:
                session.bodies.append(last_body)
        elif tt == 45 and last_body is not None and len(body) >= 32:
            d4 = struct.unpack_from("<4d", body, 0)
            last_body.dimensions = (_clean_float(d4[0]), _clean_float(d4[1]), _clean_float(d4[2]), _clean_float(d4[3]))
            last_body = None

    session.eof_remainder_bytes = n_bytes - pos
    return session
