# pyfosread — Clean-Room PIMA SWIR `.fos` & `.dsp` Spectral Reader

> [!IMPORTANT]
> **Clean-Room & Non-Affiliation Notice**
>
> `pyfosread` is an independent, **clean-room**, **read-only** open-source Python library for reading legacy **Integrated Spectronics PIMA II / PIMA SP** short-wave infrared (SWIR) `.fos` (`ISPLFOS`, PRONOM `fmt/1810`) and legacy `.dsp` (`PIMASPEC` & FOS-converted) spectral files archived in public government mineral-exploration repositories.
>
> - **Not affiliated with or endorsed by Integrated Spectronics or any successor vendor.** "PIMA" and "PIMAView" are trademarks of their respective owners.
> - **Zero proprietary software or code used.** All format documentation and parsing logic were derived strictly by inspecting publicly archived statutory government exploration filings (Saskatchewan SMAD, Northern Territory GEMIS, Western Australia WAMEX, Geoscience Australia) and cross-checking against paired public TSG `.bip` exports — with no PIMA software, SDK, binaries, or decompilation.
> - **Strictly read-only.** This repository reads public spectral data and exports it to open scientific formats (`.csv`, `.parquet`, `xarray`, ENVI `.sli`/`.hdr`); it does not write, create, or modify proprietary `.fos` files.
> - **No warranties / archival & interoperability use only.** Provided under the MIT License as-is for data preservation, geoscientific research, and open-data interoperability.

---

## Visual Showcase (Decoded Directly From Public Government Archives — Zero PIMA Software)

- **Left:** Exact `.FOS` ↔ TSG `.bip` witness verification on Saskatchewan `MAW2629` (2019) & `MAW2678` (2017) — **`max_u16_err == 0`** across all **20 paired files (`12,020` spectral channels)**.
- **Center:** Upper-convex-hull continuum-removed (`hull_quotient`) SWIR spectra across **Canada & Australia (1999–2019)** showing diagnostic OH (1400 nm), H₂O (1900 nm), Al-OH clay/white-mica (2200 nm), and Fe/Mg-OH (2250–2340 nm) absorption features.
- **Right:** Stacked hull-quotient spectral waterfall across all **41 verified real `.FOS` files** (`0` unseen tags, `0 B` EOF remainder on 41/41 files).

![PIMA .fos bit-exact verification and SWIR spectral showcase](examples/figures/pima_fos_showcase.png)

---

## Format Coverage & Verification Summary

| Format / Block | Description | Status | Verified Public Corpus |
| :--- | :--- | :--- | :--- |
| **`ISPLFOS` Header** | Magic `ISPLFOS\0`, Delphi/OLE `TDateTime` timestamp, Pascal `sample_id` | **Confirmed** | **41 / 41** files (1999–2019, CA & AU) |
| **Tag `0x01` Spectrum** | 601-band SWIR reflectance (`1300–2500 nm` @ `2 nm`, `scale=20000`), unmasked via exact `xor_seed ^ b"lPSi"` | **Confirmed (Bit-Exact)** | **20 / 20** paired TSG `.bip` witnesses (`max_u16_err = 0`, 12,020/12,020 bands) |
| **Tag `0x07` Metadata** | 6-slot Latin-1 string table: operator comment / lithology (slot 1), PIMAView mineral ID (slot 3), sample depth/location (slot 5) | **Confirmed** | 41 / 41 files (`0 B` remainder) |
| **Tag `0x05` Acquisition** | 104-byte instrument record: firmware version, monotonic `scan_number`, `instrument_id`, `integration_level`, 7 calibration doubles | **Confirmed / Likely** | 41 / 41 files (5 distinct PIMA units) |
| **Tags `0x06` / `0x08`** | 32-byte and 10-byte reserved blocks | **Handled (0 B tail)** | 41 / 41 files |
| **Legacy `.dsp` (`PIMASPEC` & FOS-converted)** | `1,458 B` fixed layout (`256 B` header: `02 "PIMASPEC\0"` + BCD timestamp + `(1300, 2, 601)` or ASCII FOS-converted header + `601 × uint16` unmasked reflectance / `10,000.0`) | **Confirmed (Exact to 0.5 LSB)** | **69 / 69** files across 5 NT/SK surveys (`0 B` tail); **10 / 10** paired `.DSP`↔`.FOS` witnesses (`6,010 / 6,010` bands, `max_refl_err = 0.00005`) |

Full byte-level specification lives in [`FORMATS.md`](FORMATS.md).

---

## Installation

Pure Python (`>=3.10`) with **zero mandatory dependencies** for core reading, hull quotient, CSV, and ENVI `.sli` export:

```bash
git clone https://github.com/RichardScottOZ/pyfosread.git
cd pyfosread
pip install -e .
```

For Apache Parquet and `xarray` exports and running tests:

```bash
pip install -e ".[export,dev]"
```

---

## Python API Quick Start

```python
from pyfosread import (
    export_csv,
    export_envi_sli,
    export_parquet,
    export_xarray,
    read_dsp,
    read_fos,
    read_pima,
    read_pima_directory,
)

# 1. Read a single PIMA .fos or legacy .dsp file (zero dependencies)
sp = read_pima("sample.FOS")     # auto-dispatches .fos or .dsp
sp_dsp = read_dsp("legacy.DSP")  # explicit legacy .dsp reader
print(sp.sample_id, sp.timestamp, sp.n_bands, sp.reflectance_range)
print("Comment:", sp.comment, "| Mineral ID:", sp.mineral_id, "| Depth:", sp.sample_depth)
if sp.acquisition:
    print("Unit:", sp.acquisition.instrument_id, "Scan:", sp.acquisition.scan_number, "Integ:", sp.acquisition.integration_level)

# Continuum-removed hull quotient (1300-2500 nm)
hq = sp.hull_quotient()

# 2. Batch-read a directory of .fos & .dsp files & export to open formats
spectra = read_pima_directory("pima_folder/")
export_csv(spectra, "pima_reflectance.csv")
export_csv(spectra, "pima_hull_quotient.csv", include_hull_quotient=True)
export_envi_sli(spectra, "pima_library.sli")       # writes .sli + .hdr
export_parquet(spectra, "pima_reflectance.parquet") # requires pyarrow
ds = export_xarray(spectra)                         # requires numpy + xarray
```

---

## CLI Usage

```bash
# Inspect / triage a file or directory of .fos files
pyfosread info pima_folder/

# Convert to CSV, Parquet, or ENVI Spectral Library (.sli + .hdr)
pyfosread convert pima_folder/ -o pima_spectra.csv
pyfosread convert pima_folder/ -o pima_hq.parquet --hull-quotient
pyfosread convert pima_folder/ -o pima_library.sli
```

---

## Related Open-Source Geoscience Readers

### Spectral Formats (Already Covered by Dedicated Open-Source Libraries)
- **The Spectral Geologist / HyLogger (`.tsg`, `.bip`, `.hir`, `.cras`):** [`GSWA/pytsg`](https://github.com/Geological-Survey-of-Western-Australia/pytsg), [`CSIRO-GeoscienceAnalytics/tsg-xr`](https://github.com/CSIRO-GeoscienceAnalytics/tsg-xr)
- **ASD / TerraSpec (`.asd`, `.sco`), PSR (`.sed`), SVC (`.sig`):** [`KaiTastic/pyASDReader`](https://github.com/KaiTastic/pyASDReader), [`EnSpec/SpecDAL`](https://github.com/EnSpec/SpecDAL)

### Sibling Clean-Room Mining & Geophysics Readers
- [`pylfread`](https://github.com/RichardScottOZ/pylfread) — Clean-room Seequent Leapfrog `.lfview` / `.lfm` / `.msh` reader
- [`pymmread`](https://github.com/RichardScottOZ/pymmread) — Clean-room Micromine `.tridb` / `.tdb` / `.dhdb` / `.grd` / `.dat` reader
- [`pysrread`](https://github.com/RichardScottOZ/pysrread) — Clean-room GEOVIA Surpac `.str` / `.dtm` / `.mdl` reader
- [`pyvnread`](https://github.com/RichardScottOZ/pyvnread) — Clean-room Maptek Vulcan `.00t` / `.bmf` / `.isis` / `.arch_d` / `.dg1` / `vulZ` reader
- [`pygocad`](https://github.com/RichardScottOZ/pygocad) — GOCAD / SKUA `.ts` / `.sg` / `.vo` / `.pl` / `.vs` reader
- [`pygdb`](https://github.com/jcapriot/pygdb) — Clean-room Geosoft `.gdb` / `.grd` (and `.geosoft_voxel` / `.geosoft_vectorvoxel`) reader
- [`mining-ds-toolkit`](https://github.com/RichardScottOZ/mining-ds-toolkit) — Datamine `.dm` binary converter
