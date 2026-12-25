"""Self-contained unit tests for all EM, IP, and MT ASCII readers in pyemread."""

from __future__ import annotations

import json
import struct
from pathlib import Path

import pytest

from pyemread import (
    export_csv,
    export_geojson,
    export_parquet,
    read_elrec_dmp,
    read_emip,
    read_gdd,
    read_inv_section,
    read_ip,
    read_mimdas_cnv,
    read_pem,
    read_sdm,
    read_tem,
)
from pyemread.cli import main as cli_main

SAMPLE_TEM = """\
EXPORTED SMARTem24 TEM data file SETTINGSFILENAME:L11300E Application Version:10.9.155
DATATYPE:TEM  RECEIVER:SMARTem24  CONFIG:Fixed_Loop  LOOP:TL03  TX:Geonics
STN  RDNG  EAST  NORTH  RL  RX_GPS_EASTING  RX_GPS_NORTHING  RX_GPS_ELEV  CH1  CH2
/TIMESSTART(ms)=0.087,0.109
/TIMESEND(ms)=0.112,0.140
/NOTE test station
LINE:11300.00
4700.00  86  11300.00  4700.00  0.00  691402.47  5944952.86  683.8  12.5  4.2
"""

SAMPLE_PEM = """\
<FMT> 210                       ~ data format
<UNI> nanoTesla/sec             ~ data units
<OPR> TESTUSER                  ~ operator
<CUR> 15.0                      ~ peak current
<L00> 470211.5 7231787.0 514.8 0
<L01> 470188.7 7231775.0 509.6 0
<L02> 470175.3 7231771.5 495.1 0
<P00> 470254.9 7231760.0 504.4 0
<P01> 335 60.32 10.00 2 10.00
Client Corp
Test Project
BH-01
Loop1
July 07, 2013
Borehole Metric Cable 16.66 1500 20 11
#102 9.12 Dec18,2012

-2.0e-04 -1.0e-04 4.8e-05 6.4e-05
$
10 ZR0 0 A 1932.0
D7 0 0 0 0 0 0 0
7.851e+04 6550 2340

20 ZR0 0 A 1932.0
D7 0 0 0 0 0 0 0
7.719e+04 6356 2229
"""

SAMPLE_SDM = """\
SITE ex-1900
NFREQ 2
SPEC_ROT 0
 FREQ/BW/STACKS/HARMS 1.1439E+04 1.0000E+00 277 277
  1.7322E-06 -1.0051E-06 1.00000003E+32 6.9020E-03
 FREQ/BW/STACKS/HARMS 8.0638E+03 1.0000E+00 269 269
  1.8779E-06 -3.9130E-07 1.00000003E+32 7.6129E-03
"""

SAMPLE_DMP = """\
 *  ELREC 6   V9.41 *
#405       May  9  2013          10:59
 dipole 1  trigger 1  domain Time  T wave
 Programmable wind.  Dipole Dipole array
 V= 27.855 Sp= 14 I= 300.00 Rs= 3.94
 Ro= 382.9 Ohm.m  M= 3.58 E= 0.1
 M1= 9.56 M2= 8.82
 T_M1= 20 T_M2= 40
 XC= 350.0 XP= 500.0
 D= 100.0 Line= 10300.0
"""

SAMPLE_GDD = """\
Version PPC: 5.5.0.0 Version Rx: 0.2.5.15 Rx SN: 1387
Project: JOUVEX
Windows: 2 Setting: Arith. Delay (ms): 240 Timing (ms): 80, 80
  Mem Date Hour Array LineTx LineRx Dir n Tx1 Tx2 Rx1 Rx2 Contact Rho
   11 24/10/2025 10:18:55 P-DP 700.00 700.00 N-S 1.0 9999999.00 0.00 -37.50 -75.00 0.6 59.86
"""

SAMPLE_IP = """\
PROJECT:10N052 WINDOWS:2 MODE:A VALUE:R TIME:2000
LINE:800N ARRAY:DPDP DIPOLE:25 UNITS:M T=240,80,80 RES_UNIT:OHM_M
       stn      filt       n=1       n=2
    -37.50         *      2.76         *
    -50.00      2.58         *      2.80
"""

SAMPLE_INV = """\
/ 6.25 6.25  BKG=0.00  DPDP
Line -6.250
     -37.500      -6.250                   *
     -43.750      -6.250               2.489
"""


def test_all_dialects_and_exports(tmp_path: Path) -> None:
    tem = read_tem(SAMPLE_TEM, is_text=True, source_name="s.tem")
    assert tem.metadata["RECEIVER"] == "SMARTem24"
    assert tem.time_centers_ms == pytest.approx((0.0995, 0.1245))
    assert tem.n_readings == 1 and tem.rows[0]["CH1"] == pytest.approx(12.5)

    pem = read_pem(SAMPLE_PEM, is_text=True, source_name="s.pem")
    assert pem.units == "nanoTesla/sec" and pem.peak_current_a == pytest.approx(15.0)
    assert len(pem.loop_coords) == 3 and len(pem.stations) == 2
    assert pem.stations[0].channels == pytest.approx((78510.0, 6550.0, 2340.0))

    sdm = read_sdm(SAMPLE_SDM, is_text=True, source_name="s.sdm")
    assert sdm.site == "ex-1900" and len(sdm.blocks) == 2
    assert sdm.blocks[0].values[2] is None  # 1e32 dummy masked

    dmp = read_elrec_dmp(SAMPLE_DMP, is_text=True, source_name="s.dmp")
    assert dmp.instrument == "ELREC 6 V9.41" and len(dmp.readings) == 1
    assert dmp.readings[0].rho_ohm_m == pytest.approx(382.9)
    assert dmp.readings[0].windows_m == pytest.approx((9.56, 8.82))

    gdd = read_gdd(SAMPLE_GDD, is_text=True, source_name="s.gdd")
    assert gdd.rx_serial == "1387" and gdd.n_windows == 2 and len(gdd.rows) == 1
    assert gdd.rows[0]["Rho"] == pytest.approx(59.86)

    ip = read_ip(SAMPLE_IP, is_text=True, source_name="s.ip")
    assert ip.line == "800N" and ip.n_levels == (1, 2) and ip.values[0] == (2.76, None)

    inv = read_inv_section(SAMPLE_INV, is_text=True, source_name="s.inv")
    assert inv.dx == pytest.approx(6.25) and inv.points[1] == (-43.75, -6.25, 2.489)

    # Exports & CLI
    pem_path = tmp_path / "test.pem"
    pem_path.write_text(SAMPLE_PEM, encoding="utf-8")
    assert isinstance(read_emip(pem_path), type(pem))
    csv_out = export_csv(pem, tmp_path / "pem.csv")
    assert csv_out.exists()
    pq_out = export_parquet(pem, tmp_path / "pem.parquet")
    assert pq_out.exists()
    gj_out = export_geojson(pem, tmp_path / "pem.geojson")
    fc = json.loads(gj_out.read_text(encoding="utf-8"))
    assert len(fc["features"]) == 2
    assert cli_main(["info", str(pem_path)]) == 0
    assert cli_main(["convert", str(pem_path), "-o", str(tmp_path / "cli.csv")]) == 0


def _mat4_entry(name: str, vals: list[float] | list[int] | str, *, mopt: int = 0) -> bytes:
    nb = name.encode("latin1") + b"\x00"
    if isinstance(vals, str):
        payload = struct.pack(f"<{len(vals)}d", *(float(ord(c)) for c in vals))
        return struct.pack("<5I", 1, 1, len(vals), 0, len(nb)) + nb + payload
    if mopt == 20:
        payload = struct.pack(f"<{len(vals)}i", *(int(v) for v in vals))
        return struct.pack("<5I", 20, len(vals), 1, 0, len(nb)) + nb + payload
    payload = struct.pack(f"<{len(vals)}d", *(float(v) for v in vals))
    return struct.pack("<5I", 0, len(vals), 1, 0, len(nb)) + nb + payload


def test_mimdas_cnv_reader(tmp_path: Path) -> None:
    blob = (
        _mat4_entry("job_id", "L2_32075N")
        + _mat4_entry("event_type", "GNT")
        + _mat4_entry("event_no", [56.0])
        + _mat4_entry("dau_no", [9.0])
        + _mat4_entry("fs", [3200.0])
        + _mat4_entry("dau_cal", [0.001, 0.5])
        + _mat4_entry("data", [100, -200, 300], mopt=20)
    )
    cnv_path = tmp_path / "00560009.cnv"
    cnv_path.write_bytes(blob)

    ts = read_mimdas_cnv(cnv_path)
    assert ts.job_id == "L2_32075N"
    assert ts.event_type == "GNT"
    assert ts.event_no == 56 and ts.dau_no == 9
    assert ts.sample_rate_hz == pytest.approx(3200.0)
    assert ts.n_samples == 3
    assert ts.calibrated_volts == pytest.approx([0.6, 0.3, 0.8])
    assert ts.eof_remainder_bytes == 0
    assert isinstance(read_emip(cnv_path), type(ts))
    assert cli_main(["info", str(cnv_path)]) == 0
    out_csv = tmp_path / "cnv.csv"
    assert cli_main(["convert", str(cnv_path), "-o", str(out_csv)]) == 0
    assert len(out_csv.read_text(encoding="utf-8").splitlines()) == 4
