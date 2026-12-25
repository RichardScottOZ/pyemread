"""Clean-room, read-only pure-Python reader for SkyTEM airborne TEM raw binary ``.skb`` files.

Supports SkyTEM ``VERSION 1`` and ``VERSION 2`` raw binary files (verified across
NT GEMIS 2008 and SA SARIG 2016 statutory airborne EM surveys):
- Header: ``<I version``, ``<I ver_str_len`` + ASCII ``"VERSION 1 "`` / ``"VERSION 2\\r\\n"``
- Three ``<I`` length-prefixed ASCII configuration blocks:
  1. ``MOMENT INI`` (hardware/software channels, moments, sign pattern, per-gate
     ``SAMPLEINDEX``, ``SAMPLEFACTOR``, and ``SAMPLECENTERTIME``)
  2. ``SCRIPT`` (flight number, acquisition script, ``PaPcId``, ``Moment_file``)
  3. ``MISC`` (integration/scale tables & operator notes)
- Binary sounding record stream:
  - Record tag ``0x01`` + ``<2d`` OLE ``TDateTime`` ``(t_start, t_end)`` +
    ``<3I (soft_ch_id, n_transients, n_gates)`` + ``(n_transients * n_gates)``
    little-endian ``int16`` ADC counts.
  - Optional ``0x00`` 1-byte EOF sentinel (`0 B` remainder on clean files).
"""

from __future__ import annotations

import array
import datetime
import re
import struct
import sys
from dataclasses import dataclass, field
from pathlib import Path

_OLE_EPOCH = datetime.datetime(1899, 12, 30)
_SATURATED_ABS = 32767


@dataclass(frozen=True)
class SkyTemGate:
    """Single SkyTEM receiver time gate definition from ``MOMENT INI``."""

    gate_index: int
    sample_index: int
    center_time_s: float
    factor: float


@dataclass
class SkyTemMoment:
    """SkyTEM transmitter moment configuration from ``[MOMENTID_<k>]``."""

    moment_id: int
    tx_coil_id: int | None = None
    tx_loop_area: float | None = None
    gain_id: int | None = None
    n_data_series: int | None = None
    n_pattern_rep: int | None = None
    sign_pattern: tuple[int, ...] = (1, -1)
    period_time_s: float | None = None
    on_time_s: float | None = None
    front_gate_time_s: float | None = None
    gates: list[SkyTemGate] = field(default_factory=list)


@dataclass
class SkyTemRecord:
    """Single SkyTEM binary sounding block (tag ``0x01``)."""

    record_index: int
    start_time: datetime.datetime
    end_time: datetime.datetime
    ole_start: float
    ole_end: float
    soft_ch_id: int
    hard_ch_id: int | None
    moment_id: int | None
    n_transients: int
    n_gates: int
    stacked_counts: list[float | None] = field(default_factory=list)
    scaled_values: list[float | None] = field(default_factory=list)
    raw_counts: list[list[int]] | None = field(default=None, repr=False)


@dataclass
class SkyTemSurvey:
    """Decoded SkyTEM ``.skb`` airborne TEM raw binary survey file."""

    source_name: str
    version: int
    version_string: str
    moment_ini_text: str = field(repr=False)
    script_text: str = field(repr=False)
    misc_text: str = field(repr=False)
    software_channels: dict[int, tuple[int | None, int | None]] = field(default_factory=dict)
    moments: dict[int, SkyTemMoment] = field(default_factory=dict)
    records: list[SkyTemRecord] = field(default_factory=list)
    eof_sentinel_present: bool = False
    eof_remainder_bytes: int = 0


def _try_float(val: str | None) -> float | None:
    if val is None:
        return None
    try:
        return float(val.strip())
    except ValueError:
        return None


def _try_int(val: str | None) -> int | None:
    if val is None:
        return None
    try:
        return int(float(val.strip()))
    except ValueError:
        return None


def _parse_moment_ini(text: str) -> tuple[dict[int, tuple[int | None, int | None]], dict[int, SkyTemMoment]]:
    """Parse ``[SOFTWAREID_*]``, ``[MOMENTID_*]``, and ``[MOMENTID_*_SAMPLE_*]`` sections."""
    sections: dict[str, dict[str, str]] = {}
    cur_sec: str | None = None
    for raw_ln in text.splitlines():
        ln = raw_ln.strip()
        if not ln or ln.startswith("*") or ln.startswith(";") or ln.startswith("//"):
            continue
        if ln.startswith("[") and "]" in ln:
            cur_sec = ln[1 : ln.index("]")].strip().upper()
            sections.setdefault(cur_sec, {})
            continue
        if cur_sec is not None and "=" in ln:
            k, v = ln.split("=", 1)
            sections[cur_sec][k.strip().upper()] = v.strip()

    soft_chs: dict[int, tuple[int | None, int | None]] = {}
    moments: dict[int, SkyTemMoment] = {}
    gate_buckets: dict[int, list[SkyTemGate]] = {}

    for sec, kv in sections.items():
        m_soft = re.fullmatch(r"SOFTWAREID_(\d+)", sec)
        if m_soft:
            sid = int(m_soft.group(1))
            soft_chs[sid] = (_try_int(kv.get("HARDCHID")), _try_int(kv.get("MOMENTID")))
            continue

        m_mom = re.fullmatch(r"MOMENTID_(\d+)", sec)
        if m_mom:
            mid = int(m_mom.group(1))
            sp_raw = kv.get("SIGNPATTERN", "+1 -1").split()
            sp: list[int] = []
            for tok in sp_raw:
                iv = _try_int(tok)
                if iv is not None and iv != 0:
                    sp.append(1 if iv > 0 else -1)
            moments[mid] = SkyTemMoment(
                moment_id=mid,
                tx_coil_id=_try_int(kv.get("TXCOILID")),
                tx_loop_area=_try_float(kv.get("TXLOOPAREA")),
                gain_id=_try_int(kv.get("GAINID")),
                n_data_series=_try_int(kv.get("NDATASERIES")),
                n_pattern_rep=_try_int(kv.get("NPATTERNREP")),
                sign_pattern=tuple(sp) if sp else (1, -1),
                period_time_s=_try_float(kv.get("PERIODTIME")),
                on_time_s=_try_float(kv.get("ONTIME")),
                front_gate_time_s=_try_float(kv.get("FRONTGATETIME")),
            )
            continue

        m_samp = re.fullmatch(r"MOMENTID_(\d+)_SAMPLE_(\d+)", sec)
        if m_samp:
            mid = int(m_samp.group(1))
            gidx = int(m_samp.group(2))
            sidx = _try_int(kv.get("SAMPLEINDEX")) or gidx
            sfac = _try_float(kv.get("SAMPLEFACTOR")) or 1.0
            ctime = _try_float(kv.get("SAMPLECENTERTIME")) or 0.0
            gate_buckets.setdefault(mid, []).append(
                SkyTemGate(gate_index=gidx, sample_index=sidx, center_time_s=ctime, factor=sfac)
            )

    for mid, gates in gate_buckets.items():
        gates.sort(key=lambda g: g.gate_index)
        if mid not in moments:
            moments[mid] = SkyTemMoment(moment_id=mid)
        moments[mid].gates = gates

    return soft_chs, moments


def _stack_record(
    raw_bytes: bytes,
    n_trans: int,
    n_gates: int,
    sign_pattern: tuple[int, ...],
    factors: list[float],
    *,
    include_raw: bool,
) -> tuple[list[float | None], list[float | None], list[list[int]] | None]:
    arr = array.array("h")
    arr.frombytes(raw_bytes)
    if sys.byteorder == "big":  # pragma: no cover
        arr.byteswap()

    sp_len = len(sign_pattern) if sign_pattern else 1
    sums = [0.0] * n_gates
    cnts = [0] * n_gates
    raw_rows: list[list[int]] | None = [] if include_raw else None

    for r in range(n_trans):
        base = r * n_gates
        row_slice = arr[base : base + n_gates]
        if raw_rows is not None:
            raw_rows.append(list(row_slice))
        sgn = sign_pattern[r % sp_len] if sign_pattern else 1
        for g in range(n_gates):
            v = row_slice[g]
            if abs(v) < _SATURATED_ABS:
                sums[g] += v * sgn
                cnts[g] += 1

    stacked: list[float | None] = [(sums[g] / cnts[g]) if cnts[g] > 0 else None for g in range(n_gates)]
    scaled: list[float | None] = [
        (stacked[g] * factors[g]) if (stacked[g] is not None and g < len(factors)) else stacked[g]
        for g in range(n_gates)
    ]
    return stacked, scaled, raw_rows


def read_skytem_skb(
    source: str | Path | bytes | bytearray | memoryview,
    *,
    include_raw: bool = False,
    limit: int | None = None,
) -> SkyTemSurvey:
    """Read a SkyTEM ``VERSION 1`` or ``VERSION 2`` binary ``.skb`` file.

    Parameters
    ----------
    source : path or bytes
        Path to a ``.skb`` file or its raw byte contents.
    include_raw : bool, default False
        If True, retain the full ``n_transients × n_gates`` raw ``int16`` matrix
        on each ``SkyTemRecord``. Stacked and calibrated gate curves are always computed.
    limit : int or None, default None
        Optional maximum number of sounding records to decode.
    """
    if isinstance(source, (bytes, bytearray, memoryview)):
        raw = bytes(source)
        src_name = "<bytes>"
    else:
        p = Path(source)
        raw = p.read_bytes()
        src_name = p.name

    if len(raw) < 20:
        raise ValueError(f"Truncated SkyTEM .skb file ({len(raw)} B)")

    ver, slen = struct.unpack_from("<2I", raw, 0)
    if ver not in (1, 2, 3) or slen == 0 or slen > 64 or 8 + slen > len(raw):
        raise ValueError(f"Not a SkyTEM .skb file (ver={ver}, slen={slen})")
    vstr = raw[8 : 8 + slen].decode("latin1", errors="replace")
    if not vstr.upper().startswith("VERSION"):
        raise ValueError(f"Not a SkyTEM .skb file: expected 'VERSION ...', got {vstr!r}")

    pos = 8 + slen
    text_blocks: list[str] = []
    for _ in range(3):
        if pos + 4 > len(raw):
            raise ValueError("Truncated SkyTEM .skb ASCII header section")
        blen = struct.unpack_from("<I", raw, pos)[0]
        if pos + 4 + blen > len(raw):
            raise ValueError(f"Truncated SkyTEM .skb ASCII header block ({blen} B)")
        text_blocks.append(raw[pos + 4 : pos + 4 + blen].decode("latin1", errors="replace"))
        pos += 4 + blen

    moment_ini_text, script_text, misc_text = text_blocks
    soft_chs, moments = _parse_moment_ini(moment_ini_text)

    survey = SkyTemSurvey(
        source_name=src_name,
        version=ver,
        version_string=vstr.strip(),
        moment_ini_text=moment_ini_text,
        script_text=script_text,
        misc_text=misc_text,
        software_channels=soft_chs,
        moments=moments,
    )

    n_bytes = len(raw)
    rec_idx = 0
    while pos < n_bytes:
        if limit is not None and rec_idx >= limit:
            break
        tag = raw[pos]
        if tag == 0:
            if pos + 1 == n_bytes:
                survey.eof_sentinel_present = True
                pos += 1
            break
        if tag != 1 or pos + 29 > n_bytes:
            break
        ole0, ole1 = struct.unpack_from("<2d", raw, pos + 1)
        soft_ch, n_trans, n_gates = struct.unpack_from("<3I", raw, pos + 17)
        # Validate plausible OLE date (1980..2100) and record dimensions
        if not (29221.0 <= ole0 <= 73050.0 and 29221.0 <= ole1 <= 73050.0):
            break
        if n_trans == 0 or n_gates == 0 or n_trans > 10000 or n_gates > 512:
            break
        pay_bytes = n_trans * n_gates * 2
        if pos + 29 + pay_bytes > n_bytes:
            break

        hard_id, mom_id = soft_chs.get(soft_ch, (None, None))
        mom = moments.get(mom_id) if mom_id is not None else None
        sign_pat = mom.sign_pattern if mom is not None else (1, -1)
        factors = [g.factor for g in mom.gates] if mom is not None else []

        stacked, scaled, raw_rows = _stack_record(
            raw[pos + 29 : pos + 29 + pay_bytes],
            n_trans,
            n_gates,
            sign_pat,
            factors,
            include_raw=include_raw,
        )
        survey.records.append(
            SkyTemRecord(
                record_index=rec_idx,
                start_time=_OLE_EPOCH + datetime.timedelta(days=ole0),
                end_time=_OLE_EPOCH + datetime.timedelta(days=ole1),
                ole_start=ole0,
                ole_end=ole1,
                soft_ch_id=soft_ch,
                hard_ch_id=hard_id,
                moment_id=mom_id,
                n_transients=n_trans,
                n_gates=n_gates,
                stacked_counts=stacked,
                scaled_values=scaled,
                raw_counts=raw_rows,
            )
        )
        pos += 29 + pay_bytes
        rec_idx += 1

    survey.eof_remainder_bytes = n_bytes - pos
    return survey
