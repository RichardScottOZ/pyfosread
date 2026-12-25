# PIMA SWIR `.fos` Binary Format Specification (`ISPLFOS`, PRONOM `fmt/1810`)

Clean-room binary specification derived strictly from **41 public `.fos` files** archived across 5 statutory mineral-exploration jurisdictions (Saskatchewan SMAD `74H12-0029`, `MAW2629`, `MAW2678`; Northern Territory GEMIS `CR1999-0236`; Western Australia WAMEX `A86319`; Geoscience Australia River Murray `68789`) spanning **1999–2019**, and verified bit-exact (`max_u16_err == 0`) against **20 paired public TSG `.bip` ground-truth spectra** (`12,020` channels).

Confidence markers:
- **[CONFIRMED]** — verified directly across multiple real files and/or bit-exact against an independent ground-truth witness.
- **[LIKELY]** — consistent physical/structural pattern observed across real files, not yet verified against a second independent witness.
- **[UNKNOWN]** — observed constant/varying bytes whose exact semantic role is not yet confirmed.

---

## 1. File Header (Variable Length: `22 + len(sample_id)` bytes)

All multi-byte integers and IEEE-754 floats are **little-endian (`<`)**.

| Offset | Size | Type | Field | Confidence |
|---:|---:|---|---|---|
| `0x00` | 8 | `bytes` | Magic signature: `49 53 50 4C 46 4F 53 00` (`"ISPLFOS\0"`, PRONOM `fmt/1810`) | **[CONFIRMED]** |
| `0x08` | 5 | `5 × uint8` | Header version/flags (`01 05 00 00 00` on 41/41 files) | **[CONFIRMED]** |
| `0x0D` | 8 | `float64` | Acquisition timestamp as Delphi/OLE `TDateTime` (days since `1899-12-30 00:00:00`) | **[CONFIRMED]** |
| `0x15` | 1 | `uint8` | `name_len` — byte length of Pascal short-string `sample_id` | **[CONFIRMED]** |
| `0x16` | `name_len` | `latin1` | `sample_id` (not NUL-terminated) | **[CONFIRMED]** |

---

## 2. TLV Block Stream (`22 + name_len .. EOF`)

Immediately following `sample_id`, the remainder of the file is a sequence of tagged TLV blocks ending at **exact EOF (`0 B` remainder on 41/41 files)**:

| Offset | Size | Type | Meaning | Confidence |
|---:|---:|---|---|---|
| `+0` | 1 | `uint8` | `tag` — block type ID (`0x01`, `0x05`, `0x06`, `0x07`, `0x08`) | **[CONFIRMED]** |
| `+1` | 4 | `uint32` | `length` — payload byte count following this 5-byte header | **[CONFIRMED]** |
| `+5` | `length` | `bytes` | Block payload | **[CONFIRMED]** |

Observed tag sequence on 41/41 files: `[0x01, 0x07, 0x06, 0x08, 0x05]`.

---

## 3. Tag `0x01` — Primary SWIR Reflectance Spectrum (`1,233 B`)

| Offset | Size | Type | Meaning | Confidence |
|---:|---:|---|---|---|
| `+0` | 4 | `bytes` | `xor_seed` — per-file 4-byte XOR obfuscation seed | **[CONFIRMED]** |
| `+4` | 4 | `uint32` | `instrument_id` — PIMA unit/calibration ID (echoed at tag `0x05` `+8`) | **[CONFIRMED]** |
| `+8` | 3 | `3 × uint8` | Spectrum flags (`01 03 00` on 41/41 files) | **[UNKNOWN]** |
| `+11` | 4 | `uint32` | `n_channels` (`601` on 41/41 files) | **[CONFIRMED]** |
| `+15` | 4 | `float32` | `start_nm` (`1300.0` nm) | **[CONFIRMED]** |
| `+19` | 4 | `float32` | `step_nm` (`2.0` nm → `1300.0 .. 2500.0 nm`) | **[CONFIRMED]** |
| `+23` | 4 | `float32` | `scale` (`20000.0`, divisor converting `uint16` count to reflectance) | **[CONFIRMED]** |
| `+27` | 4 | `float32` | `offset` (`0.0`, additive reflectance offset) | **[CONFIRMED]** |
| `+31` | `2 × n_channels` | `n_channels × uint16` | XOR-masked reflectance counts (`1,202 B` for `601` channels) | **[CONFIRMED]** |

### Exact Unmasking Formula — **[CONFIRMED]** (`0` error across 12,020 witness channels)

```python
key = bytes(a ^ b for a, b in zip(xor_seed, b"lPSi"))  # "iSPl" reversed (Integrated Spectronics Pty Ltd)
k0, k1 = struct.unpack("<2H", key)
raw_u16[i] = masked_u16[i] ^ (k0 if (i % 2 == 0) else k1)
reflectance[i] = raw_u16[i] / scale + offset
wavelength_nm[i] = start_nm + i * step_nm
```

Verified against 20 paired `.FOS` ↔ TSG `.bip` spectra across two independent surveys (`MAW2629` 2019 and `MAW2678` 2017): **`max_u16_err == 0`** on every single channel (`12,020 / 12,020` exact).

---

## 4. Tag `0x07` — Six-Slot Metadata Strings (Variable Length)

| Offset | Size | Type | Meaning | Confidence |
|---:|---:|---|---|---|
| `+0` | 12 | `6 × uint16` | Byte lengths `(len0, len1, len2, len3, len4, len5)` of 6 Latin-1 strings | **[CONFIRMED]** |
| `+12` | `sum(len)` | `latin1` | Concatenated strings `s0 .. s5` | **[CONFIRMED]** |

Confirmed slot semantics across 41 real files:
- **`s1`:** Operator comment / lithology / sample name (e.g. `"weathered dolerite"`, `"Basement sample, integration=4"`, `"GF"` — matches TSG's `"Sample Name"` column in `LOR-2019-01-P.CSV`) **[CONFIRMED]**.
- **`s3`:** Automated PIMAView mineral identification text (e.g. `"Mineral is  38% Halloysite + 24% Illite + 37% Anhydrite , Good Results,   Probablity of a correct ID is 91%"`) **[CONFIRMED]**.
- **`s5`:** Sample depth / location / suffix tag (e.g. `"390171.5"`, `"014"`, `"31a"`) **[CONFIRMED]**.
- **`s0`, `s2`, `s4`:** Empty across all 41 observed files; preserved in `FosSpectrum.metadata_strings` **[UNKNOWN]**.

---

## 5. Tag `0x05` — Instrument & Acquisition Record (`104 B`)

| Offset | Size | Type | Meaning | Confidence |
|---:|---:|---|---|---|
| `+0` | 2 | `2 × uint8` | Record/firmware version (`(2, 7)` in 1999 NT; `(2, 9)` in 2003–2019) | **[CONFIRMED]** |
| `+2` | 2 | `int16` | Status/flag word (usually `1`; `-6` when `instrument_id == 0` in 2003) | **[UNKNOWN]** |
| `+4` | 4 | `uint32` | `scan_number` — monotonically incrementing per-instrument measurement counter | **[CONFIRMED]** |
| `+8` | 4 | `uint32` | `instrument_id` — PIMA unit/calibration ID (matches tag `0x01` `+4`) | **[CONFIRMED]** |
| `+12` | 22 | `bytes` | Instrument/optical/detector ADC diagnostic fields | **[UNKNOWN]** |
| `+34` | 1 | `uint8` | `integration_level` (`1`, `2`, `4`, `8` — verified against operator note `"integration=4"`) | **[CONFIRMED]** |
| `+35` | 13 | `bytes` | Acquisition flags and fixed timing parameters (`+40`: `1800`, `+42`: `20`) | **[UNKNOWN]** |
| `+48` | 56 | `7 × float64` | Calibration & diagnostic doubles (`d[6]` at `+96` tracks reference white/gold peak intensity `~13,800–19,800`) | **[LIKELY]** |

---

## 6. Tags `0x06` (`32 B`) and `0x08` (`10 B`)

All-zero across all 41 real files observed to date (**[UNKNOWN]** — likely reserved for optional coordinates/reference metadata); `pyfosread` parses and accounts for their exact lengths cleanly (`0 B` EOF remainder).

---

## 7. Legacy PIMA `.dsp` Binary Format (`1,458 B`)

Derived from **69 real public `.dsp` files** across 5 statutory exploration surveys (NT GEMIS `CR2001-0192`, `CR2003-0172`, `CR2004-0372`, `CR2005-0405`; Saskatchewan SMAD `74H11-0120`) spanning **1998–2006**, and verified against **10 paired `.DSP` ↔ `.FOS` ground-truth files** (`6,010 / 6,010` bands, `max_refl_err = 0.00005` = exact 0.5-LSB quantization of `1/10,000`).

Both legacy `.dsp` variants are fixed **`1,458 B`** = **`256 B` header (`0x00..0xFF`)** + **`601 × uint16` unmasked little-endian reflectance (`0x100..0x5B1`)** scaled by **`10,000.0`** (`reflectance[i] = raw_u16[i] / 10000.0`, `1300..2500 nm` @ `2 nm`, `0 B` EOF remainder on 69/69 files):

### 7.1 Variant A — Native PIMA II `PIMASPEC` Header (`256 B`, `0x00..0xFF`)

| Offset | Size | Type | Field | Confidence |
|---:|---:|---|---|---|
| `0x00` | 1 | `uint8` | Format version byte (`0x02` on 17/17 files) | **[CONFIRMED]** |
| `0x01` | 9 | `bytes` | Magic signature: `50 49 4D 41 53 50 45 43 00` (`"PIMASPEC\0"`) | **[CONFIRMED]** |
| `0x2A` | 14 | `latin1` | NUL-terminated `sample_id` (e.g. `"602585"`, `"02MN116a"`) | **[CONFIRMED]** |
| `0x38` | 3 | `bytes` | Flags (`07 08 00` on 17/17 files) | **[UNKNOWN]** |
| `0x3B` | 42 | `latin1` | NUL-terminated `comment` / depth (e.g. `"585.2"`, `"95m"`, `"325-pp sst"`) | **[CONFIRMED]** |
| `0x65` | 7 | `7 × BCD` | Packed BCD acquisition timestamp: `(sec, min, hour, 0x00, day, month, yy)` with Y2K pivot (`yy >= 80 → 1900 + yy`, else `2000 + yy`) | **[CONFIRMED]** |
| `0x8C` | 8 | `2 × float32` | Instrument calibration floats (`~0.34–0.37`, `~0.000634–0.000637`) | **[LIKELY]** |
| `0x94` | 6 | `3 × uint16` | Wavelength grid: `(start_nm=1300, step_nm=2, n_channels=601)` | **[CONFIRMED]** |
| `0x9A` | 32 | `8 × 4 B` | Detector segment integration / gain table | **[LIKELY]** |
| `0xBA` | 2 | `2 × uint8` | Firmware/record version (`(2, 7)` on 17/17 files) | **[CONFIRMED]** |
| `0xC0` | 2 | `uint16` | Instrument/calibration identifier word | **[LIKELY]** |
| `0x100` | `2 × n_channels` | `601 × uint16` | Unmasked little-endian reflectance counts (`reflectance = count / 10000.0`) | **[CONFIRMED]** |

### 7.2 Variant B — FOS-Converted ASCII-Header `.dsp` (`256 B`, `0x00..0xFF`)

Produced by legacy PIMA `.fos`-to-`.dsp` conversion tools (52/69 real files across NT GEMIS `CR2001-0192`, `CR2003-0172`, `CR2004-0372`):
- `0x00..0xFF`: NUL-padded ASCII description starting with `"FOS file <sample_id> converted to .dsp format.  Scale factor in FOS file was used so that the numbers herein are reflectance times 10,000.0 ..."` **[CONFIRMED]**
- `0x100..0x5B1`: `601 × uint16` unmasked little-endian reflectance counts (`1300..2500 nm` @ `2 nm`, `scale = 10000.0`) **[CONFIRMED]**
