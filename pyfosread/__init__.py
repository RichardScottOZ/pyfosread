"""
pyfosread: Clean-room, read-only pure-Python reader for PIMA SWIR `.fos`
spectral files (Integrated Spectronics PIMA II / PIMA SP, PRONOM `fmt/1810`).

Derived strictly from publicly archived government mineral-exploration reports
and paired public spectral exports, with zero proprietary PIMA software or code.
"""

from .fos_reader import (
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
    read_fos,
    read_fos_directory,
)

__all__ = [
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
    "read_fos",
    "read_fos_directory",
]

__version__ = "0.1.0"
