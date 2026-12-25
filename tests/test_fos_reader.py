"""Unit tests for pyfosread using synthetic .fos fixtures (no external data required)."""

from __future__ import annotations

import csv
import datetime
import math
import struct

import pytest

from pyfosread import (
    DSP_MAGIC,
    FOS_MAGIC,
    FOS_XOR_CONSTANT,
    FosAcquisition,
    FosParseWarning,
    FosSpectrum,
    export_csv,
    export_envi_sli,
    export_parquet,
    export_xarray,
    hull_quotient,
    read_dsp,
    read_fos,
    read_fos_directory,
    read_pima,
    read_pima_directory,
)
from pyfosread.cli import main as cli_main


def _tlv(tag: int, body: bytes) -> bytes:
    return struct.pack("<BI", tag, len(body)) + body


def build_synthetic_fos(
    sample_id: str = "TEST_001",
    *,
    timestamp: datetime.datetime = datetime.datetime(2019, 4, 10, 14, 25, 0),
    counts: list[int] | None = None,
    xor_seed: bytes = b"\xcf\xe3\x3c\x14",
    instrument_id: int = 65,
    scan_number: int = 1234,
    integration_level: int = 4,
    comment: str = "kaolinite altered sandstone",
    mineral_id: str = "Mineral is 80% Kaolinite + 20% Illite",
    sample_depth: str = "142.5",
    extra_blocks: list[tuple[int, bytes]] | None = None,
    trailing_garbage: bytes = b"",
) -> bytes:
    """Construct a byte-accurate synthetic PIMA .fos file."""
    if counts is None:
        # Smooth synthetic SWIR reflectance curve with a 2200 nm clay absorption band.
        counts = []
        for i in range(601):
            wl = 1300.0 + 2.0 * i
            base = 0.55 - 0.15 * math.exp(-((wl - 2200.0) / 30.0) ** 2)
            counts.append(round(base * 20000.0))

    key = bytes(a ^ b for a, b in zip(xor_seed, FOS_XOR_CONSTANT, strict=True))
    k0, k1 = struct.unpack("<2H", key)
    masked = bytearray()
    for i, c in enumerate(counts):
        masked.extend(struct.pack("<H", c ^ (k0 if (i & 1) == 0 else k1)))

    b1 = (
        xor_seed
        + struct.pack("<I", instrument_id)
        + bytes((1, 3, 0))
        + struct.pack("<I", len(counts))
        + struct.pack("<4f", 1300.0, 2.0, 20000.0, 0.0)
        + bytes(masked)
    )

    slots = ["", comment, "", mineral_id, "", sample_depth]
    enc_slots = [s.encode("latin1") for s in slots]
    b7 = struct.pack("<6H", *(len(s) for s in enc_slots)) + b"".join(enc_slots)
    b6 = b"\x00" * 32
    b8 = b"\x00" * 10

    b5 = bytearray(104)
    b5[0:2] = bytes((2, 9))
    struct.pack_into("<2I", b5, 4, scan_number, instrument_id)
    b5[34] = integration_level
    struct.pack_into("<7d", b5, 48, 1.5, 27000000.0, 2.0, 2.5, 150.0, 2.1, 18500.0)

    ole_dt = (timestamp - datetime.datetime(1899, 12, 30)).total_seconds() / 86400.0
    sid_bytes = sample_id.encode("latin1")
    header = (
        FOS_MAGIC
        + bytes((1, 5, 0, 0, 0))
        + struct.pack("<dB", ole_dt, len(sid_bytes))
        + sid_bytes
    )

    out = bytearray(header)
    out.extend(_tlv(0x01, b1))
    out.extend(_tlv(0x07, b7))
    out.extend(_tlv(0x06, b6))
    out.extend(_tlv(0x08, b8))
    out.extend(_tlv(0x05, bytes(b5)))
    if extra_blocks:
        for t, bd in extra_blocks:
            out.extend(_tlv(t, bd))
    out.extend(trailing_garbage)
    return bytes(out)


def test_roundtrip_synthetic_fos_exact():
    counts = [4000 + (i * 17) % 8000 for i in range(601)]
    raw = build_synthetic_fos("HOLE01_142M", counts=counts)
    sp = read_fos(raw)

    assert isinstance(sp, FosSpectrum)
    assert sp.sample_id == "HOLE01_142M"
    assert sp.timestamp == datetime.datetime(2019, 4, 10, 14, 25, 0)
    assert sp.n_bands == 601
    assert sp.wavelengths[0] == 1300.0
    assert sp.wavelengths[-1] == 2500.0
    assert sp.raw_counts == counts
    assert sp.reflectance[0] == pytest.approx(counts[0] / 20000.0)
    assert sp.instrument_id == 65
    assert sp.comment == "kaolinite altered sandstone"
    assert "Kaolinite" in sp.mineral_id
    assert sp.sample_depth == "142.5"
    assert sp.tag_order == (1, 7, 6, 8, 5)
    assert sp.unseen_tags == {}
    assert sp.eof_remainder == 0
    assert isinstance(sp.acquisition, FosAcquisition)
    assert sp.acquisition.record_version == (2, 9)
    assert sp.acquisition.scan_number == 1234
    assert sp.acquisition.integration_level == 4
    assert sp.acquisition.reference_peak == pytest.approx(18500.0)


def test_hull_quotient_detects_2200nm_absorption():
    sp = read_fos(build_synthetic_fos())
    hq = sp.hull_quotient()
    assert len(hq) == 601
    assert hq[0] == pytest.approx(1.0)
    assert hq[-1] == pytest.approx(1.0)
    assert all(0.0 < v <= 1.0 + 1e-9 for v in hq)
    # Deepest absorption must sit right at 2200 nm (index 450).
    min_idx = min(range(len(hq)), key=hq.__getitem__)
    assert sp.wavelengths[min_idx] == 2200.0
    assert hq[min_idx] == pytest.approx(0.40 / 0.55, abs=0.01)


def test_unseen_tag_and_trailing_bytes_warn():
    raw = build_synthetic_fos(extra_blocks=[(0x09, b"EXTRA")], trailing_garbage=b"\xde\xad")
    with pytest.warns(FosParseWarning):
        sp = read_fos(raw)
    assert sp.unseen_tags == {0x09: b"EXTRA"}
    assert sp.eof_remainder == 2


def test_invalid_magic_raises():
    with pytest.raises(ValueError, match="not a PIMA .fos file"):
        read_fos(b"NOT_A_FOS_FILE_AT_ALL_0000")


def test_directory_and_exports(tmp_path):
    p1 = tmp_path / "S001.FOS"
    p2 = tmp_path / "sub" / "S002.fos"
    p2.parent.mkdir()
    p1.write_bytes(build_synthetic_fos("S001", scan_number=10))
    p2.write_bytes(build_synthetic_fos("S002", scan_number=11))

    spectra = read_fos_directory(tmp_path)
    assert [s.sample_id for s in spectra] == ["S001", "S002"]

    # CSV export
    csv_out = export_csv(spectra, tmp_path / "out.csv")
    with csv_out.open("r", encoding="utf-8") as f:
        rows = list(csv.reader(f))
    assert len(rows) == 3
    assert rows[0][0] == "sample_id"
    assert rows[0][8] == "wl_1300nm"
    assert rows[0][-1] == "wl_2500nm"

    # ENVI Spectral Library export
    sli_path, hdr_path = export_envi_sli(spectra, tmp_path / "lib.sli")
    assert sli_path.stat().st_size == 2 * 601 * 4
    hdr_txt = hdr_path.read_text(encoding="utf-8")
    assert "samples = 601" in hdr_txt
    assert "lines = 2" in hdr_txt

    # Optional Parquet & xarray exports
    pyarrow = pytest.importorskip("pyarrow")
    import pyarrow.parquet as pq

    _ = pyarrow
    pq_out = export_parquet(spectra, tmp_path / "out.parquet")
    tbl = pq.read_table(pq_out)
    assert tbl.num_rows == 2
    assert "wl_2200nm" in tbl.column_names

    xr = pytest.importorskip("xarray")
    ds = export_xarray(spectra)
    assert isinstance(ds, xr.Dataset)
    assert ds["reflectance"].shape == (2, 601)
    assert ds["hull_quotient"].shape == (2, 601)


def test_hull_quotient_edge_cases():
    assert hull_quotient([1300.0, 1302.0], [0.5, 0.6]) == [1.0, 1.0]
    with pytest.raises(ValueError):
        hull_quotient([1300.0], [0.5, 0.6])


def _int_to_bcd(v: int) -> int:
    return ((v // 10) << 4) | (v % 10)


def build_synthetic_dsp_pimaspec(
    sample_id: str = "602585",
    *,
    comment: str = "585.2m",
    timestamp: datetime.datetime = datetime.datetime(1998, 7, 23, 16, 4, 58),
    counts: list[int] | None = None,
) -> bytes:
    if counts is None:
        counts = [3500 + (i * 3) % 1500 for i in range(601)]
    hdr = bytearray(256)
    hdr[0] = 0x02
    hdr[1:10] = DSP_MAGIC
    sid_b = sample_id.encode("latin1")[:13]
    hdr[0x2A : 0x2A + len(sid_b)] = sid_b
    hdr[0x38:0x3B] = bytes((0x07, 0x08, 0x00))
    com_b = comment.encode("latin1")[:41]
    hdr[0x3B : 0x3B + len(com_b)] = com_b
    hdr[0x65:0x6C] = bytes((
        _int_to_bcd(timestamp.second),
        _int_to_bcd(timestamp.minute),
        _int_to_bcd(timestamp.hour),
        0x00,
        _int_to_bcd(timestamp.day),
        _int_to_bcd(timestamp.month),
        _int_to_bcd(timestamp.year % 100),
    ))
    struct.pack_into("<2f", hdr, 0x8C, 0.3655, 0.000637)
    struct.pack_into("<3H", hdr, 0x94, 1300, 2, len(counts))
    hdr[0x9A] = 6
    hdr[0xBA:0xBC] = bytes((2, 7))
    struct.pack_into("<H", hdr, 0xC0, 0x2E21)
    return bytes(hdr) + struct.pack(f"<{len(counts)}H", *counts)


def build_synthetic_dsp_fos_converted(
    sample_id: str = "BR02c1a0001",
    *,
    counts: list[int] | None = None,
) -> bytes:
    if counts is None:
        counts = [4000 + (i * 2) % 1000 for i in range(601)]
    hdr = bytearray(256)
    msg = (
        f"FOS file {sample_id} converted to .dsp format.  "
        "Scale factor in FOS file was used so that the numbers herein are reflectance times 10,000.0"
    ).encode("latin1")
    hdr[: len(msg)] = msg
    return bytes(hdr) + struct.pack(f"<{len(counts)}H", *counts)


@pytest.mark.parametrize(
    "ts",
    [
        datetime.datetime(1998, 7, 23, 16, 4, 58),
        datetime.datetime(2006, 10, 15, 15, 35, 47),
    ],
)
def test_roundtrip_synthetic_dsp_pimaspec(ts):
    counts = [3100 + (i * 5) % 2400 for i in range(601)]
    raw = build_synthetic_dsp_pimaspec("02MN116a", comment="585.2", timestamp=ts, counts=counts)
    assert len(raw) == 1458

    sp = read_dsp(raw)
    sp_auto = read_pima(raw)
    assert sp.sample_id == sp_auto.sample_id == "02MN116a"
    assert sp.format_variant == "dsp_pimaspec"
    assert sp.timestamp == ts
    assert sp.comment == "585.2"
    assert sp.n_bands == 601
    assert sp.scale == 10000.0
    assert sp.raw_counts == counts
    assert sp.reflectance[0] == pytest.approx(counts[0] / 10000.0)
    assert sp.eof_remainder == 0
    assert sp.acquisition is not None
    assert sp.acquisition.record_version == (2, 7)


def test_roundtrip_synthetic_dsp_fos_converted(tmp_path):
    counts = [4200 + (i % 400) for i in range(601)]
    raw = build_synthetic_dsp_fos_converted("BR02c1a0001", counts=counts)
    p = tmp_path / "BR02c1a0001.dsp"
    p.write_bytes(raw)

    sp = read_pima(p)
    assert sp.sample_id == "BR02c1a0001"
    assert sp.format_variant == "dsp_fos_converted"
    assert sp.timestamp is None
    assert sp.raw_counts == counts
    assert sp.reflectance[0] == pytest.approx(0.42)
    assert sp.eof_remainder == 0


def test_non_pima_dsp_rejected():
    with pytest.raises(ValueError, match="not a PIMA .dsp file"):
        read_dsp(b"# Microsoft Developer Studio Project File - Name=\"demo\"\r\n" + b" " * 1400)


def test_mixed_fos_and_dsp_directory_and_cli(tmp_path):
    (tmp_path / "A.FOS").write_bytes(build_synthetic_fos("A_FOS"))
    (tmp_path / "B.DSP").write_bytes(build_synthetic_dsp_pimaspec("B_DSP"))
    (tmp_path / "C.dsp").write_bytes(build_synthetic_dsp_fos_converted("C_DSP"))

    spectra = read_pima_directory(tmp_path)
    assert [s.sample_id for s in spectra] == ["A_FOS", "B_DSP", "C_DSP"]

    csv_out = export_csv(spectra, tmp_path / "mixed.csv")
    assert len(csv_out.read_text(encoding="utf-8").splitlines()) == 4

    assert cli_main(["info", str(tmp_path)]) == 0
    assert cli_main(["convert", str(tmp_path), "-o", str(tmp_path / "cli.csv")]) == 0
    assert cli_main(["convert", str(tmp_path), "-o", str(tmp_path / "cli.sli")]) == 0
