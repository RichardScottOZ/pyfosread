"""
Clean-room, read-only parser for Integrated Spectronics PIMA SWIR `.fos` files
(PRONOM `fmt/1810`, magic `ISPLFOS\\x00`).

Derived strictly from public statutory mineral-exploration archives across
Canada (Saskatchewan SMAD) and Australia (Northern Territory GEMIS, Western
Australia WAMEX, Geoscience Australia / River Murray) spanning 1999--2019, and
verified bit-exact (`max_u16_err == 0`) against 20 paired public TSG `.bip`
reflectance ground-truth spectra.

Pure Python standard library only for core reading; `numpy`, `pyarrow`, and
`xarray` are optional and imported lazily only when their export helpers are
called.
"""

from __future__ import annotations

import array
import csv
import datetime
import os
import struct
import warnings
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

FOS_MAGIC = b"ISPLFOS\x00"
# 4-byte constant XORed with the per-file seed at tag 0x01 offset +0..+3 to
# produce the repeating 4-byte XOR mask applied to the uint16 reflectance array.
# ASCII: "lPSi" = "iSPl" (Integrated Spectronics Pty Ltd) reversed.
# [CONFIRMED] bit-exact (0 u16 error across 12,020 channels in 20 paired files).
FOS_XOR_CONSTANT = b"lPSi"

_OLE_EPOCH = datetime.datetime(1899, 12, 30)

# Known TLV block tags observed across 41 real files (1999--2019).
TAG_SPECTRUM = 0x01
TAG_ACQUISITION = 0x05
TAG_RESERVED_06 = 0x06
TAG_METADATA_STRINGS = 0x07
TAG_RESERVED_08 = 0x08
_KNOWN_TAGS = frozenset({
    TAG_SPECTRUM,
    TAG_ACQUISITION,
    TAG_RESERVED_06,
    TAG_METADATA_STRINGS,
    TAG_RESERVED_08,
})


class FosParseWarning(RuntimeWarning):
    """Issued on recoverable `.fos` anomalies (truncated tail or unseen TLV tags)."""


def _warn(msg: str) -> None:
    warnings.warn(msg, FosParseWarning, stacklevel=3)


@dataclass(frozen=True)
class FosAcquisition:
    """
    Parsed PIMA instrument & acquisition metadata from TLV tag `0x05` (`104 B`).

    Attributes
    ----------
    record_version : tuple of (int, int)
        Two-byte record/firmware version at `+0..+1` (observed `(2, 7)` on
        1999 NT PIMA II and `(2, 9)` on 2003--2019 PIMA II/SP). **[CONFIRMED]**
    scan_number : int
        Monotonically incrementing per-instrument scan counter (`uint32` at
        `+4..+7`). **[CONFIRMED]**
    instrument_id : int
        PIMA unit/calibration identifier (`uint32` at `+8..+11`, echoed at
        tag `0x01` offset `+4..+7`). **[CONFIRMED]**
    integration_level : int
        PIMA integration time/speed setting (`uint8` at `+34`; e.g. `1`, `2`,
        `4`, `8` — confirmed against explicit `"integration=4"` operator notes).
        **[CONFIRMED]**
    reference_peak : float or None
        Last float64 (`+96..+103`) in the 7-double calibration block
        (`~13,000--20,000`, tracks reference/white peak intensity). **[LIKELY]**
    calibration_doubles : tuple of float
        All 7 IEEE-754 float64 values at `+48..+103` verbatim. **[CONFIRMED]**
    raw : bytes
        Full 104-byte raw tag `0x05` payload.
    """

    record_version: tuple[int, int]
    scan_number: int
    instrument_id: int
    integration_level: int
    reference_peak: float | None
    calibration_doubles: tuple[float, ...]
    raw: bytes = field(repr=False)


@dataclass
class FosSpectrum:
    """
    Decoded PIMA SWIR `.fos` reflectance spectrum and metadata.

    Attributes
    ----------
    sample_id : str
        Pascal short-string sample identifier from file header offset `+21`.
    timestamp : datetime.datetime
        Acquisition timestamp decoded from the Delphi/OLE `TDateTime`
        (`float64` days since `1899-12-30`) at header offset `+13`.
    ole_datetime : float
        Raw `TDateTime` float64 value.
    header_version : tuple of int
        Five header version/flag bytes at offset `+8..+12` (observed
        `(1, 5, 0, 0, 0)` across all 41 real files).
    wavelengths : list of float
        Band center wavelengths in nanometers (`start_nm + i * step_nm`,
        typically `1300.0 .. 2500.0 nm` at `2.0 nm` spacing, `601` bands).
    reflectance : list of float
        Calibrated reflectance values (`raw_u16 / scale + offset`, typically
        in `[0.0, 1.0]`).
    raw_counts : list of int
        Exact unmasked `uint16` reflectance counts (`0..65535`) prior to
        scaling.
    start_nm : float
        First wavelength in nanometers (`1300.0`).
    step_nm : float
        Wavelength spacing in nanometers (`2.0`).
    scale : float
        Reflectance divisor (`20000.0`).
    offset : float
        Reflectance additive offset (`0.0`).
    instrument_id : int
        PIMA unit/calibration identifier from tag `0x01` `+4..+7`.
    xor_seed : bytes
        Raw 4-byte XOR seed from tag `0x01` `+0..+3`.
    comment : str
        Operator comment / lithology / sample tag from tag `0x07` slot 1.
    mineral_id : str
        Automated PIMAView mineral identification text from tag `0x07` slot 3.
    sample_depth : str
        Depth / sample location tag from tag `0x07` slot 5.
    metadata_strings : tuple of str
        All 6 decoded string slots `(s0..s5)` from tag `0x07`.
    acquisition : FosAcquisition or None
        Parsed tag `0x05` instrument/acquisition metadata, if present.
    tag_order : tuple of int
        Sequence of TLV block tag IDs encountered in the file.
    unseen_tags : dict of {int : bytes}
        Any TLV tags outside `{0x01, 0x05, 0x06, 0x07, 0x08}` preserved verbatim.
    eof_remainder : int
        Unparsed trailing bytes after the last complete TLV block (`0` on all
        41 verified real files).
    path : str or None
        Source path when read from disk; `None` when read from bytes.
    """

    sample_id: str
    timestamp: datetime.datetime
    ole_datetime: float
    header_version: tuple[int, ...]
    wavelengths: list[float] = field(repr=False)
    reflectance: list[float] = field(repr=False)
    raw_counts: list[int] = field(repr=False)
    start_nm: float
    step_nm: float
    scale: float
    offset: float
    instrument_id: int
    xor_seed: bytes = field(repr=False)
    comment: str = ""
    mineral_id: str = ""
    sample_depth: str = ""
    metadata_strings: tuple[str, ...] = ("", "", "", "", "", "")
    acquisition: FosAcquisition | None = None
    tag_order: tuple[int, ...] = ()
    unseen_tags: dict[int, bytes] = field(default_factory=dict, repr=False)
    eof_remainder: int = 0
    path: str | None = None

    @property
    def n_bands(self) -> int:
        """Number of spectral channels (typically `601`)."""
        return len(self.reflectance)

    @property
    def reflectance_range(self) -> tuple[float, float]:
        """Minimum and maximum reflectance `(min, max)`."""
        if not self.reflectance:
            return (0.0, 0.0)
        return (min(self.reflectance), max(self.reflectance))

    def hull_quotient(self) -> list[float]:
        """Return the upper-convex-hull continuum-removed spectrum (`0..1`)."""
        return hull_quotient(self.wavelengths, self.reflectance)


def hull_quotient(wavelengths: Sequence[float], reflectance: Sequence[float]) -> list[float]:
    """
    Compute the upper-convex-hull continuum removal (hull quotient) of a spectrum.

    Pure-Python Andrew's monotone chain upper hull with linear interpolation
    between hull vertices, matching standard SWIR mineral spectroscopy
    processing (returns `reflectance / continuum` in `(0, 1]`).
    """
    n = len(wavelengths)
    if n != len(reflectance):
        raise ValueError("wavelengths and reflectance must have the same length")
    if n < 3:
        return [1.0] * n

    # Build upper hull indices (x strictly increasing).
    hull: list[int] = []
    for i in range(n):
        xi, yi = wavelengths[i], reflectance[i]
        while len(hull) >= 2:
            x1, y1 = wavelengths[hull[-2]], reflectance[hull[-2]]
            x2, y2 = wavelengths[hull[-1]], reflectance[hull[-1]]
            # Keep strictly convex upward turns (cross product < 0).
            if (x2 - x1) * (yi - y1) - (y2 - y1) * (xi - x1) >= 0.0:
                hull.pop()
            else:
                break
        hull.append(i)

    quotient = [1.0] * n
    for seg in range(len(hull) - 1):
        i0, i1 = hull[seg], hull[seg + 1]
        x0, y0 = wavelengths[i0], reflectance[i0]
        x1, y1 = wavelengths[i1], reflectance[i1]
        dx = x1 - x0
        for i in range(i0, i1 + 1):
            t = (wavelengths[i] - x0) / dx if dx else 0.0
            cont = y0 + t * (y1 - y0)
            quotient[i] = (reflectance[i] / cont) if cont > 0.0 else 1.0
    return quotient


def _parse_tag05(body: bytes) -> FosAcquisition | None:
    if len(body) < 104:
        _warn(f"tag 0x05 acquisition block truncated ({len(body)} B < 104 B)")
        return None
    rec_ver = (body[0], body[1])
    scan_number, instrument_id = struct.unpack_from("<2I", body, 4)
    integration_level = body[34]
    cal_doubles = struct.unpack_from("<7d", body, 48)
    return FosAcquisition(
        record_version=rec_ver,
        scan_number=scan_number,
        instrument_id=instrument_id,
        integration_level=integration_level,
        reference_peak=cal_doubles[6],
        calibration_doubles=cal_doubles,
        raw=body,
    )


def _parse_tag07(body: bytes) -> tuple[str, ...]:
    if len(body) < 12:
        _warn(f"tag 0x07 metadata strings block truncated ({len(body)} B < 12 B)")
        return ("", "", "", "", "", "")
    lengths = struct.unpack_from("<6H", body, 0)
    pos = 12
    out: list[str] = []
    for slen in lengths:
        if pos + slen > len(body):
            _warn("tag 0x07 string table extends past block end")
            out.append(body[pos:].decode("latin1", errors="replace"))
            pos = len(body)
        else:
            out.append(body[pos : pos + slen].decode("latin1", errors="replace"))
            pos += slen
    return tuple(out)


def read_fos(source: str | os.PathLike[str] | bytes | bytearray | memoryview) -> FosSpectrum:
    """
    Read one PIMA SWIR `.fos` spectral file from a file path or raw bytes.

    Parameters
    ----------
    source : str, path-like, or bytes-like
        Path to a `.fos` file or its raw byte contents.

    Returns
    -------
    FosSpectrum
        Decoded wavelengths, calibrated reflectance, raw `uint16` counts,
        timestamp, comments, mineral ID, and instrument acquisition record.

    Raises
    ------
    ValueError
        If the input does not start with the `ISPLFOS\\x00` magic header or
        lacks a valid tag `0x01` reflectance spectrum block.
    """
    if isinstance(source, (bytes, bytearray, memoryview)):
        data = bytes(source)
        path_str: str | None = None
    else:
        path_str = os.fspath(source)
        with open(path_str, "rb") as f:
            data = f.read()

    if len(data) < 22 or data[:8] != FOS_MAGIC:
        raise ValueError(
            f"not a PIMA .fos file: expected magic {FOS_MAGIC!r}, got {data[:8]!r}"
        )

    header_version = struct.unpack_from("<5B", data, 8)
    ole_dt = struct.unpack_from("<d", data, 13)[0]
    timestamp = _OLE_EPOCH + datetime.timedelta(days=ole_dt)

    name_len = data[21]
    pos = 22 + name_len
    if pos > len(data):
        raise ValueError("truncated .fos header: sample_id extends past EOF")
    sample_id = data[22:pos].decode("latin1", errors="replace")

    blocks: dict[int, bytes] = {}
    tag_order: list[int] = []
    unseen_tags: dict[int, bytes] = {}

    n = len(data)
    while pos + 5 <= n:
        tag = data[pos]
        blen = struct.unpack_from("<I", data, pos + 1)[0]
        end = pos + 5 + blen
        if end > n:
            _warn(
                f"TLV block tag={tag:#04x} truncated (declared {blen} B at "
                f"{pos:#x}, only {n - pos - 5} B remain)"
            )
            break
        body = data[pos + 5 : end]
        blocks[tag] = body
        tag_order.append(tag)
        if tag not in _KNOWN_TAGS:
            unseen_tags[tag] = body
            _warn(f"unseen .fos TLV block tag={tag:#04x} ({blen} B) at {pos:#x}")
        pos = end

    eof_remainder = n - pos
    if eof_remainder:
        _warn(f"{eof_remainder} trailing unparsed byte(s) at EOF")

    if TAG_SPECTRUM not in blocks:
        raise ValueError("missing primary spectrum TLV block (tag 0x01)")

    b1 = blocks[TAG_SPECTRUM]
    if len(b1) < 31:
        raise ValueError(f"spectrum block (tag 0x01) truncated ({len(b1)} B < 31 B)")

    xor_seed = b1[0:4]
    instrument_id = struct.unpack_from("<I", b1, 4)[0]
    # b1[8:11] = (1, 3, 0) across all 41 observed files (spectrum type/format flags).
    n_channels = struct.unpack_from("<I", b1, 11)[0]
    start_nm, step_nm, scale, offset = struct.unpack_from("<4f", b1, 15)

    need_bytes = 31 + n_channels * 2
    if len(b1) < need_bytes:
        raise ValueError(
            f"spectrum data truncated: expected {need_bytes} B for {n_channels} "
            f"channels, got {len(b1)} B"
        )

    # Unmask the uint16 reflectance counts with repeating 4-byte key (seed ^ b"lPSi").
    key = bytes(a ^ b for a, b in zip(xor_seed, FOS_XOR_CONSTANT, strict=True))
    k0, k1 = struct.unpack("<2H", key)

    raw_arr = array.array("H")
    raw_arr.frombytes(b1[31:need_bytes])
    if raw_arr.itemsize != 2:  # pragma: no cover
        raise RuntimeError("unexpected array('H') itemsize")
    if struct.pack("<H", 1) != struct.pack("=H", 1):  # pragma: no cover -- big-endian host
        raw_arr.byteswap()

    raw_counts = [
        (val ^ (k0 if (i & 1) == 0 else k1)) for i, val in enumerate(raw_arr)
    ]
    inv_scale = (1.0 / scale) if scale != 0.0 else 1.0
    reflectance = [c * inv_scale + offset for c in raw_counts]
    wavelengths = [start_nm + i * step_nm for i in range(n_channels)]

    meta_strings = _parse_tag07(blocks[TAG_METADATA_STRINGS]) if TAG_METADATA_STRINGS in blocks else ("", "", "", "", "", "")
    acquisition = _parse_tag05(blocks[TAG_ACQUISITION]) if TAG_ACQUISITION in blocks else None

    return FosSpectrum(
        sample_id=sample_id,
        timestamp=timestamp,
        ole_datetime=ole_dt,
        header_version=header_version,
        wavelengths=wavelengths,
        reflectance=reflectance,
        raw_counts=raw_counts,
        start_nm=float(start_nm),
        step_nm=float(step_nm),
        scale=float(scale),
        offset=float(offset),
        instrument_id=instrument_id,
        xor_seed=xor_seed,
        comment=meta_strings[1],
        mineral_id=meta_strings[3],
        sample_depth=meta_strings[5],
        metadata_strings=meta_strings,
        acquisition=acquisition,
        tag_order=tuple(tag_order),
        unseen_tags=unseen_tags,
        eof_remainder=eof_remainder,
        path=path_str,
    )


def read_fos_directory(
    directory: str | os.PathLike[str], *, recursive: bool = True
) -> list[FosSpectrum]:
    """Read all `.fos` / `.FOS` files in a directory, sorted by path."""
    root = Path(directory)
    it = root.rglob("*") if recursive else root.glob("*")
    fos_paths = sorted(p for p in it if p.is_file() and p.suffix.lower() == ".fos")
    return [read_fos(p) for p in fos_paths]


def export_csv(
    spectra: Sequence[FosSpectrum],
    path: str | os.PathLike[str],
    *,
    include_hull_quotient: bool = False,
) -> Path:
    """
    Export one or more decoded `.fos` spectra to a wide CSV table.

    Columns: `sample_id`, `timestamp`, `instrument_id`, `scan_number`,
    `integration_level`, `sample_depth`, `comment`, `mineral_id`, followed by
    one column per wavelength (`wl_1300nm`, `wl_1302nm`, ...).
    """
    if not spectra:
        raise ValueError("spectra must be non-empty")
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    ref_wl = spectra[0].wavelengths
    wl_cols = [f"wl_{w:g}nm" for w in ref_wl]
    header = [
        "sample_id",
        "timestamp",
        "instrument_id",
        "scan_number",
        "integration_level",
        "sample_depth",
        "comment",
        "mineral_id",
        *wl_cols,
    ]
    with out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        for sp in spectra:
            vals = sp.hull_quotient() if include_hull_quotient else sp.reflectance
            acq = sp.acquisition
            writer.writerow([
                sp.sample_id,
                sp.timestamp.isoformat(timespec="seconds"),
                sp.instrument_id,
                acq.scan_number if acq else "",
                acq.integration_level if acq else "",
                sp.sample_depth,
                sp.comment,
                sp.mineral_id,
                *(f"{v:.6f}" for v in vals),
            ])
    return out


def export_parquet(
    spectra: Sequence[FosSpectrum],
    path: str | os.PathLike[str],
    *,
    include_hull_quotient: bool = False,
) -> Path:
    """Export one or more `.fos` spectra to Apache Parquet (requires `pyarrow`)."""
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError as e:
        raise ImportError(
            "export_parquet() requires optional 'pyarrow' (`pip install pyfosread[export]`)"
        ) from e

    if not spectra:
        raise ValueError("spectra must be non-empty")
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    ref_wl = spectra[0].wavelengths

    cols: dict[str, list[object]] = {
        "sample_id": [s.sample_id for s in spectra],
        "timestamp": [s.timestamp.isoformat(timespec="seconds") for s in spectra],
        "instrument_id": [s.instrument_id for s in spectra],
        "scan_number": [s.acquisition.scan_number if s.acquisition else None for s in spectra],
        "integration_level": [s.acquisition.integration_level if s.acquisition else None for s in spectra],
        "sample_depth": [s.sample_depth for s in spectra],
        "comment": [s.comment for s in spectra],
        "mineral_id": [s.mineral_id for s in spectra],
    }
    mat = [s.hull_quotient() if include_hull_quotient else s.reflectance for s in spectra]
    for j, w in enumerate(ref_wl):
        cols[f"wl_{w:g}nm"] = [row[j] for row in mat]

    table = pa.table(cols)
    pq.write_table(table, out)
    return out


def export_xarray(spectra: Sequence[FosSpectrum]):
    """Build an `xarray.Dataset` with `(sample, wavelength)` dimensions (requires `numpy`, `xarray`)."""
    try:
        import numpy as np
        import xarray as xr
    except ImportError as e:
        raise ImportError(
            "export_xarray() requires optional 'numpy' and 'xarray' (`pip install pyfosread[export]`)"
        ) from e

    if not spectra:
        raise ValueError("spectra must be non-empty")
    wl = np.asarray(spectra[0].wavelengths, dtype=np.float64)
    refl = np.asarray([s.reflectance for s in spectra], dtype=np.float32)
    hq = np.asarray([s.hull_quotient() for s in spectra], dtype=np.float32)

    return xr.Dataset(
        {
            "reflectance": (("sample", "wavelength"), refl),
            "hull_quotient": (("sample", "wavelength"), hq),
        },
        coords={
            "sample": ("sample", [s.sample_id for s in spectra]),
            "wavelength": ("wavelength", wl, {"units": "nm"}),
            "timestamp": ("sample", [s.timestamp.isoformat(timespec="seconds") for s in spectra]),
            "instrument_id": ("sample", [s.instrument_id for s in spectra]),
            "comment": ("sample", [s.comment for s in spectra]),
            "mineral_id": ("sample", [s.mineral_id for s in spectra]),
            "sample_depth": ("sample", [s.sample_depth for s in spectra]),
        },
        attrs={"format": "PIMA ISPLFOS", "reader": "pyfosread"},
    )


def export_envi_sli(
    spectra: Iterable[FosSpectrum], path: str | os.PathLike[str]
) -> tuple[Path, Path]:
    """
    Export `.fos` spectra to an ENVI Spectral Library (`.sli` float32 + `.hdr`),
    readable natively by QGIS, ENVI, Spectral Python (`spectral`), and GDAL.
    """
    spec_list = list(spectra)
    if not spec_list:
        raise ValueError("spectra must be non-empty")
    sli_path = Path(path)
    if sli_path.suffix.lower() != ".sli":
        sli_path = sli_path.with_suffix(".sli")
    hdr_path = sli_path.with_suffix(".hdr")
    sli_path.parent.mkdir(parents=True, exist_ok=True)

    n_bands = spec_list[0].n_bands
    n_lines = len(spec_list)
    with sli_path.open("wb") as f:
        for sp in spec_list:
            f.write(struct.pack(f"<{n_bands}f", *sp.reflectance))

    wl_str = ", ".join(f"{w:.2f}" for w in spec_list[0].wavelengths)
    names_str = ", ".join(sp.sample_id.replace(",", "_") for sp in spec_list)
    hdr_text = (
        "ENVI\n"
        "description = {Exported from PIMA .fos via pyfosread}\n"
        f"samples = {n_bands}\n"
        f"lines = {n_lines}\n"
        "bands = 1\n"
        "header offset = 0\n"
        "file type = ENVI Spectral Library\n"
        "data type = 4\n"
        "interleave = bsq\n"
        "byte order = 0\n"
        "wavelength units = Nanometers\n"
        f"wavelength = {{{wl_str}}}\n"
        f"spectra names = {{{names_str}}}\n"
    )
    hdr_path.write_text(hdr_text, encoding="utf-8")
    return sli_path, hdr_path
