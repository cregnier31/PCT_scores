"""Small NetCDF adapter and CLASS4/legacy-namelist readers.

netCDF4 is used in production (including HDF5 NetCDF4 input); scipy's
NetCDF3 reader/writer is a fallback for classic files and synthetic tests.
"""

from contextlib import contextmanager
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path
import configparser
import glob
import re

import numpy as np
from scipy.io import netcdf_file, netcdf_variable

try:
    from netCDF4 import Dataset
except ImportError:
    Dataset = None

EPOCH = datetime(1950, 1, 1, tzinfo=timezone.utc)
TIME_UNITS = "seconds since 1950-01-01 00:00:00"
FILL = np.float32(1e35)


@contextmanager
def open_input(path):
    if Dataset is not None:
        ds = Dataset(path, "r")
    else:
        try:
            ds = netcdf_file(path, "r", mmap=False)
        except (TypeError, ValueError) as exc:
            raise OSError(f"{path}: install netCDF4 to read NetCDF4/HDF5 files") from exc
    try:
        yield ds
    finally:
        ds.close()


def attr(variable, name, default=None):
    value = getattr(variable, name, default)
    return value.decode("utf-8") if isinstance(value, bytes) else value


def read(variable, key=slice(None)):
    raw = variable[key]
    # The netCDF4 library already applies scale/offset and masks its fill values.
    if not isinstance(variable, netcdf_variable):
        return np.ma.asarray(raw, dtype=np.float64).filled(np.nan)
    a = np.asarray(raw, dtype=np.float64).copy()
    for name in ("_FillValue", "missing_value"):
        value = attr(variable, name)
        if value is not None:
            for missing in np.atleast_1d(value):
                a[a == missing] = np.nan
    a = a * float(attr(variable, "scale_factor", 1)) + float(attr(variable, "add_offset", 0))
    return a


def var(ds, name):
    if name not in ds.variables:
        raise ValueError(f"Required NetCDF variable {name!r} is missing")
    return ds.variables[name]


def field(ds, name, dimensions):
    """Select first index along dimensions not requested, then transpose."""
    v = var(ds, name)
    dims = tuple(v.dimensions)
    if not all(d in dims for d in dimensions):
        raise ValueError(f"{name}: expected dimensions {dimensions}, found {dims}")
    keep = [d for d in dims if d in dimensions]
    key = tuple(slice(None) if d in dimensions else 0 for d in dims)
    a = read(v, key)
    return a.transpose([keep.index(d) for d in dimensions])


@dataclass
class GridData:
    longitude: np.ndarray
    latitude: np.ndarray
    mask: np.ndarray
    x: np.ndarray | None = None
    y: np.ndarray | None = None


def load_grid(path):
    with open_input(path) as ds:
        lon = var(ds, "longitude")
        dims = tuple(lon.dimensions)
        # A mask file may have a leading record dimension; the Fortran reader
        # expects two spatial dimensions. Detect x/y names if present.
        if "x" in dims and "y" in dims:
            d = ("y", "x")
        elif len(dims) >= 2:
            d = dims[-2:]
        else:
            raise ValueError("Mask longitude must have two spatial dimensions")
        longitude = field(ds, "longitude", d)
        latitude = field(ds, "latitude", d)
        mask = field(ds, "mask", d)
        xy = {}
        for name, axis in (("x", 1), ("y", 0)):
            if name in ds.variables:
                v = ds.variables[name]
                if all(dim in v.dimensions for dim in d):
                    xy[name] = field(ds, name, d)
                elif d[axis] in v.dimensions:
                    values = field(ds, name, (d[axis],))
                    xy[name] = np.broadcast_to(values[None, :] if axis == 1
                                                else values[:, None], longitude.shape)
        return GridData(longitude, latitude, mask, xy.get("x"), xy.get("y"))


def time_seconds(value, units, model, calendar="standard"):
    """Normalize supported CF times to the STU50 epoch used by Fortran."""
    if calendar not in ("standard", "gregorian", "proleptic_gregorian", ""):
        raise ValueError(f"Unsupported observation time calendar: {calendar}")
    if units is None or not str(units).strip():
        return float(value) * (86400 if model.upper() == "HYCOM" else 1)
    if str(units).lower().strip() in ("seconds", "second", "s", "sec", "secs"):
        return float(value)
    if str(units).lower().strip() in ("days", "day", "d"):
        return float(value) * 86400
    m = re.fullmatch(r"\s*(seconds?|secs?|s|minutes?|mins?|hours?|hrs?|days?|d)\s+since\s+(.+?)\s*",
                     str(units), flags=re.IGNORECASE)
    if m is None:
        raise ValueError(f"Unsupported obs_time units {units!r}")
    unit, origin = m.groups()
    origin = re.sub(r"\s+(UTC|GMT)$", "+00:00", origin, flags=re.IGNORECASE)
    origin = origin.replace("Z", "+00:00")
    base = datetime.fromisoformat(origin)
    if base.tzinfo is None:
        base = base.replace(tzinfo=timezone.utc)
    unit = unit.lower()
    scale = 86400 if unit.startswith("d") else 3600 if unit.startswith("h") else 60 if unit.startswith("m") else 1
    return (base - EPOCH).total_seconds() + float(value) * scale


def date_label(seconds):
    # The source adds twelve hours when naming its output files.
    return (EPOCH + timedelta(seconds=float(seconds) + 43200)).strftime("%Y-%m-%d")


ALIASES = {"fcst": ("fcst", "forecast"), "pers": ("pers", "persistence")}


@dataclass
class DailyData:
    longitude: np.ndarray
    latitude: np.ndarray
    observation: np.ndarray
    best: np.ndarray
    qc02: np.ndarray
    qc07: np.ndarray
    time: float
    leads: dict[str, np.ndarray]


def load_daily(path, model, kinds, *, require_time=True):
    with open_input(path) as ds:
        dims = tuple(var(ds, "longitude").dimensions)
        if len(dims) != 1:
            raise ValueError("CLASS4 longitude must be a one-dimensional profile array")
        profile = dims[0]
        p = (profile,)
        longitude, latitude, observation, best, qc02, qc07 = (
            field(ds, name, p) for name in
            ("longitude", "latitude", "observation", "best_estimate", "QC02", "QC07")
        )
        t = np.nan
        if "obs_time" in ds.variables:
            tv = var(ds, "obs_time")
            times = read(tv).ravel()
            if times.size and np.isfinite(times[0]):
                t = time_seconds(times[0], attr(tv, "units"), model,
                                 attr(tv, "calendar", "standard"))
        if require_time and not np.isfinite(t):
            raise ValueError("Missing or invalid first obs_time")
        leads = {}
        for kind in kinds:
            name = next((name for name in ALIASES[kind] if name in ds.variables), None)
            if name is None:
                raise ValueError(f"Missing forecast/persistence variable; tried {ALIASES[kind]}")
            v = ds.variables[name]
            vd = tuple(v.dimensions)
            named = [d for d in vd if d != profile and
                     ("lead" in d.lower() or "echeance" in d.lower() or
                      d.lower() in ("forecast", "forecast_period", "step", "z"))]
            # Fortran indexes (1, lead, 1, profile); NetCDF reverses that order.
            if len(named) == 1:
                ld = named[0]
            elif len(vd) == 4 and vd[-2] != profile:
                ld = vd[-2]
            elif len(vd) == 2 and profile in vd:
                ld = next(d for d in vd if d != profile)
            else:
                raise ValueError(f"Cannot identify lead-time dimension in {name}: {vd}")
            leads[kind] = field(ds, name, (ld, profile))
        return DailyData(longitude, latitude, observation, best, qc02, qc07, t, leads)


@dataclass
class RunConfig:
    files: list[Path]
    model: str
    mask_dir: Path
    output_dir: Path
    threshold: float
    selection_threshold: float
    nlead: int | None
    date: str = ""


def read_config(path, year, month):
    parser = configparser.ConfigParser()
    if not parser.read(path):
        raise FileNotFoundError(path)
    c = parser["PATH"]
    model = c["model"]
    stamp = f"{year:04d}{month:02d}"
    files = [Path(p) for p in sorted(glob.glob(str(Path(c["DIRDATA"]) /
                                                  f"class4_{stamp}*{model}*aice.nc")))]
    if not files:
        raise FileNotFoundError(f"No CLASS4 files for {model} in {c['DIRDATA']} for {stamp}")
    return RunConfig(files, model, Path(c["cl_dirmask"]), Path(c["cl_path"]),
                     c.getfloat("rl_seuil"), c.getfloat("rl_seuil2"),
                     c.getint("il_echeances", fallback=None), f"{year:04d}_{month:02d}")


def read_namelist(path):
    """Read the specific simple Liste_aice format plus trailing file paths.

    Supports quoted paths, Fortran D exponents and end-of-line comments;
    this is not intended as a general Fortran namelist parser.
    """
    path = Path(path)
    lines = path.read_text().splitlines()
    try:
        begin = next(i for i, line in enumerate(lines) if line.strip().lower() == "&liste_aice")
        end = next(i for i in range(begin+1, len(lines)) if lines[i].strip() == "/")
    except StopIteration as exc:
        raise ValueError(f"{path}: missing Liste_aice namelist or '/' terminator") from exc
    values = {}
    for line in lines[begin+1:end]:
        if not line.strip() or line.lstrip().startswith("!"):
            continue
        key, sep, value = line.partition("=")
        if not sep:
            raise ValueError(f"Invalid namelist line: {line}")
        quoted = re.match(r"\s*(['\"])(.*?)\1\s*,?\s*(?:!.*)?$", value)
        values[key.strip().lower()] = quoted.group(2) if quoted else value.split("!", 1)[0].strip().rstrip(",").strip()
    files = [Path(line.strip()).expanduser() for line in lines[end+1:]
             if line.strip() and not line.lstrip().startswith("!")]
    nfiles = int(values["il_nbfile"])
    if nfiles < 1 or len(files) != nfiles:
        raise ValueError(f"{path}: declared {nfiles} input files, found {len(files)}")
    def number(key):
        return float(values[key].replace("D", "E").replace("d", "e"))
    # Old namelists have cl_date and use cl_path for output. Their mask
    # location is not in the file; pass --mask explicitly.
    return RunConfig(files, values["cl_conf"], Path(values["cl_path"]),
                     Path(values.get("cl_stats_dir", values["cl_path"])),
                     number("rl_seuil"), number("rl_seuil2"),
                     int(values["il_echeance"]) if "il_echeance" in values else None,
                     values.get("cl_date", ""))


class Output:
    """NetCDF writer with a common interface for netCDF4 and scipy."""

    def __init__(self, path, dims, attributes):
        self.nc4 = Dataset is not None
        self.ds = Dataset(path, "w", format="NETCDF4") if self.nc4 else netcdf_file(path, "w", version=2)
        for name, length in dims.items():
            self.ds.createDimension(name, length)
        for name, value in attributes.items():
            setattr(self.ds, name, value)

    def close(self):
        self.ds.close()

    def create(self, name, dims, *, dtype="f4", units=None, description=None, fill=True):
        fill_value = np.dtype(dtype).type(FILL) if fill else None
        if self.nc4:
            v = self.ds.createVariable(name, dtype, dims, zlib=bool(dims),
                                       complevel=2, fill_value=fill_value if fill else False)
        else:
            v = self.ds.createVariable(name, dtype, dims)
            if fill:
                v._FillValue = fill_value
        if units:
            v.units = units
        if description:
            v.long_name = description
        return v

    @staticmethod
    def write(v, data, index=slice(None)):
        data = np.asarray(data)
        if np.issubdtype(data.dtype, np.floating):
            data = np.where(np.isfinite(data), data, FILL)
        v[index] = data

    def put(self, name, dims, data, **kwargs):
        v = self.create(name, dims, **kwargs)
        self.write(v, data)
        return v
