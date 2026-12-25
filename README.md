# pyemread — Clean-Room EM / IP / MT & Encom Session Survey Reader

> [!IMPORTANT]
> **Clean-Room & Non-Affiliation Notice**
>
> `pyemread` is an independent, **clean-room**, **read-only** open-source pure-Python library for reading legacy ground and borehole electromagnetic (EM/TEM), induced polarization (IP), magnetotelluric (MT), and Encom EM Vision / ModelVision session files archived in public government geological and mineral-exploration repositories.
>
> - **Not affiliated with or endorsed by EMIT, Crone Geophysics, Quantec Geoscience, IRIS Instruments, Instrumentation GDD, Abitibi Geophysics, Geophysical Resources & Services (MIMDAS), Encom Technology / Pitney Bowes / Tensor Research, or any instrument vendor.** All product names are trademarks of their respective owners.
> - **Zero proprietary software or code used.** All parsers were derived strictly from publicly archived statutory government survey files (Newfoundland & Labrador GeoFiles, Quebec MERN EXAMINE, South Australia SARIG, GEUS Greenland/Denmark Dataverse) with zero vendor binaries or SDKs.
> - **Strictly read-only.** Exports parsed survey tables, transmitter loops, and flight/survey lines to open formats (`.csv`, `.parquet`, `.geojson`).

---

## Supported Formats (Verified on Real Public Statutory Survey Files)

| Format / Extension | Instrument / Software Family | Extracted Content |
| :--- | :--- | :--- |
| **`.tem`** | EMIT SMARTem24 / UREM | Header metadata, gate start/end times (`ms`), station/line local & GPS XYZ coordinates, multi-component TEM decay channels |
| **`.pem`** | Crone Geophysics Pulse EM | `<FMT>`/`<UNI>`/`<CUR>` tags, 3D transmitter loop `<L00..Lnn>`, borehole/profile trajectory `<P00..Pnn>`, time edges, PP + off-time decay curves |
| **`.sdm`** | Quantec Titan-24 / MT | Site metadata, per-frequency bandwidth/stacks/harmonics, spectral density matrix (`1e32` dummies masked to `None`) |
| **`.dmp`** | IRIS Instruments ELREC (ELREC 6 / Pro) | Per-reading timestamps, dipole/array geometry (`XC`, `XP`, `D`, `Line`), `V`, `Sp`, `I`, `Rs`, `Ro`, `M`, decay windows `M1..Mn` & `T_M1..T_Mn` |
| **`.gdd`** | Instrumentation GDD IP Receiver | Receiver firmware/SN, project, delay & window timings, full multi-dipole tabular readings (`Tx1/2`, `Rx1/2`, `Rho`, `M`, `M1..M20`) |
| **`.ip`** | Geosoft / Abitibi IP Pseudosections | Line/array/dipole/window headers + `(station, n_level, value, filtered)` table (`*` masked to `None`) |
| **`.inv`** | 2D IP / Resistivity Section Grids | Grid spacing (`dx`, `dz`), array type, `(x, z, value)` points (`*` masked to `None`) |
| **`.cnv`** | GRS MIMDAS (`DirtBurglar`) 3D IP / MT Time-Series | Pure-Python MATLAB v4 binary reader (`job_id`, `event_type`, `event_no`, `dau_no`, `rx_site`, `fs` Hz, `start`, `dau_cal`, raw int32 counts + calibrated Volts; note `scipy.io.loadmat` also reads `.cnv` and MATLAB v5 `.gph` natively) |
| **`.ses`** | Encom EM Vision (`ETEM`) & ModelVision (`ETMV`) Binary Sessions | Pure-Python TLV container decoder (`0 B` tail on 16/16 public QC/SA files): survey lines & float32/float64 channels (verified `4.88e-5` exact vs paired `.tem` across 5,520 decay readings), EM time gates (`DELAY`/`WIDTH`), transmitter loop 3D polygons (`type=17`), embedded 2D `float32` grids (`type=21/22/23`, verified to 4 decimals vs header stats), and 3D EM plates / ModelVision bodies (`type=41/45`) |
| **`.skb`** | SkyTEM Airborne TEM Raw Binary (`VERSION 1` & `VERSION 2`) | Pure-Python decoder for embedded `MOMENT INI` (per-moment `SIGNPATTERN`, `SAMPLEINDEX`, `SAMPLEFACTOR`, `SAMPLECENTERTIME`), `SCRIPT`, `MISC`, and `tag=0x01` OLE-timestamped `int16` transient matrices with automatic alternating-sign stacking, saturation masking (`±32767/32768`), and gate calibration (`0 B` tail on 4/4 NT GEMIS v1 files; verified on 3,081+ records across SA SARIG v2 flights) |

---

## Installation

Pure Python (`>=3.10`) with **zero mandatory dependencies** for core reading, CSV, and GeoJSON export:

```bash
git clone https://github.com/RichardScottOZ/pyemread.git
cd pyemread
pip install -e .
```

For Apache Parquet export and tests:

```bash
pip install -e ".[export,dev]"
```

---

## Quick Start (Python & CLI)

```python
from pyemread import export_csv, export_geojson, export_parquet, read_emip

# Auto-detect by extension (.tem, .pem, .sdm, .dmp, .gdd, .ip, .inv)
survey = read_emip("15ZAV.PEM")
export_csv(survey, "15ZAV.csv")
export_parquet(survey, "15ZAV.parquet")   # requires pyarrow
export_geojson(survey, "15ZAV.geojson")   # transmitter loop + collar
```

```bash
pyemread info survey_folder/
pyemread convert L11300E.tem -o L11300E.parquet
pyemread convert 15ZAV.PEM -o 15ZAV_loop.geojson
```

---

## Related Open-Source Geophysics & Mining Readers

### Existing Open-Source Libraries for Adjacent EM / IP / MT Formats
- **RES2DINV / ERT (`.dat`, `.inv`):** [`gimli-org/gimli` (`pyGIMLi`)](https://github.com/gimli-org/gimli), [`RJbalikian/InvPyplot`](https://github.com/RJbalikian/InvPyplot)
- **Zonge CSAMT / MT (`.avg`):** [`earthai-tech/pycsamt`](https://github.com/earthai-tech/pycsamt), [`kujaku11/mtpy-v2`](https://github.com/kujaku11/mtpy-v2)
- **EM Forward Modeling & Inversion:** [`simpeg/simpeg`](https://github.com/simpeg/simpeg), [`emsig/empymod`](https://github.com/emsig/empymod)

### Sibling Clean-Room Mining, Borehole & Geophysics Readers
- [`pyintread`](https://github.com/RichardScottOZ/pyintread) — Clean-room Intrepid Geophysics database (`..DIR`, `.PD`, `.PD.vec`, `.isi`, `INDEX.PD`) reader
- [`pysrfread`](https://github.com/RichardScottOZ/pysrfread) — Clean-room Golden Software Surfer `.srf` reader
- [`pygdb`](https://github.com/jcapriot/pygdb) — Clean-room Geosoft `.gdb` / `.grd` (and `.geosoft_voxel` / `.geosoft_vectorvoxel` / `.geosoft_surface` / `.map` / `.geosoft_3dv`) reader
- [`pywclread`](https://github.com/RichardScottOZ/pywclread) — Clean-room ALT WellCAD binary `.wcl` borehole log reader
- [`pyfosread`](https://github.com/RichardScottOZ/pyfosread) — Clean-room Integrated Spectronics PIMA SWIR `.fos` & `.dsp` spectral reader
- [`pylfread`](https://github.com/RichardScottOZ/pylfread) — Clean-room Seequent Leapfrog `.lfview` / `.lfm` / `.msh` reader
- [`pymmread`](https://github.com/RichardScottOZ/pymmread) — Clean-room Micromine `.tridb` / `.tdb` / `.dhdb` / `.grd` / `.dat` reader
- [`pysrread`](https://github.com/RichardScottOZ/pysrread) — Clean-room GEOVIA Surpac `.str` / `.dtm` / `.mdl` reader
- [`pyvnread`](https://github.com/RichardScottOZ/pyvnread) — Clean-room Maptek Vulcan `.00t` / `.bmf` / `.isis` / `.arch_d` / `.dg1` / `vulZ` reader
- [`pygocad`](https://github.com/RichardScottOZ/pygocad) — GOCAD / SKUA `.ts` / `.sg` / `.vo` / `.pl` / `.vs` reader
