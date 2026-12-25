"""
pyfosread: Clean-room, read-only pure-Python reader for PIMA SWIR `.fos`
(`ISPLFOS`, PRONOM `fmt/1810`) and legacy `.dsp` (`PIMASPEC` & FOS-converted)
spectral files (Integrated Spectronics PIMA II / PIMA SP).

Derived strictly from publicly archived government mineral-exploration reports
and paired public spectral exports, with zero proprietary PIMA software or code.
"""

from .fos_reader import (
    DSP_DEFAULT_SCALE,
    DSP_HEADER_SIZE,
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

__all__ = [
    "DSP_DEFAULT_SCALE",
    "DSP_HEADER_SIZE",
    "DSP_MAGIC",
    "FOS_MAGIC",
    "FOS_XOR_CONSTANT",
    "FosAcquisition",
    "FosParseWarning",
    "FosSpectrum",
    "export_csv",
    "export_envi_sli",
    "export_parquet",
    "export_xarray",
    "hull_quotient",
    "read_dsp",
    "read_fos",
    "read_fos_directory",
    "read_pima",
    "read_pima_directory",
]

__version__ = "0.2.0"
