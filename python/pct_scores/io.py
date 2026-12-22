"""Small NetCDF adapter and CLASS4/legacy-namelist readers.

Classic NetCDF is read and written directly with SciPy to avoid loading HDF5.
netCDF4 is imported only for HDF5/CDF5 input or requested NetCDF4 output.
"""

from contextlib import contextmanager
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path
import configparser
import glob
import importlib.util
import logging
import re

import numpy as np
from scipy.io import netcdf_file, netcdf_variable

LOG = logging.getLogger(__name__)

EPOCH = datetime(1950, 1, 1, tzinfo=timezone.utc)
TIME_UNITS = "seconds since 1950-01-01 00:00:00"
FILL = np.float32(1e35)


def _netcdf4_dataset():
    """Load HDF5/netCDF-C bindings only if a file actually requires them."""
    try:
        from netCDF4 import Dataset
    except ImportError as exc:
        raise OSError("Install netCDF4 to read HDF5/CDF5 input or write NetCDF4 output") from exc
    return Dataset


def resolve_output_format(output_format=None, *, mode="leadtime"):
    if output_format is None:
        # Legacy daily map files can be enormous; keep streaming NetCDF4
        # for that workflow when installed. Monthly maps and daily regional
        # series fit comfortably in the classic 64-bit-offset format.
        return ("netcdf4" if mode == "legacy-daily" and importlib.util.find_spec("netCDF4")
                else "classic")
    if output_format not in ("classic", "netcdf4"):
        raise ValueError(f"Unknown NetCDF output format: {output_format}")
    return output_format


@contextmanager
def open_input(path):
    with open(path, "rb") as stream:
        magic = stream.read(8)
    if magic[:4] in (b"CDF\x01", b"CDF\x02"):
        backend = "classic (SciPy)"
        ds = netcdf_file(path, "r", mmap=True)
    else:
        backend = "netCDF4"
        ds = _netcdf4_dataset()(path, "r")
    LOG.debug("Opened %s using %s", path, backend)
    try:
        if backend == "netCDF4":
            # The native library can keep a large cache per chunked variable.
            # Bound read caches; contiguous variables don't need a chunk cache.
            for variable in ds.variables.values():
                if isinstance(variable.chunking(), (tuple, list)):
                    variable.set_var_chunk_cache(size=4 * 1024**2)
            variable = None
        yield ds
    finally:
        LOG.debug("Closing input %s using %s", path, backend)
        try:
            ds.close()
        except (OSError, RuntimeError) as exc:
            raise OSError(f"{path}: {backend} input close failed: {exc}") from exc


def attr(variable, name, default=None):
    value = getattr(variable, name, default)
    return value.decode("utf-8") if isinstance(value, bytes) else value


def read(variable, key=slice(None)):
    raw = variable[key]
    # The netCDF4 library already applies scale/offset and masks its fill values.
    if not isinstance(variable, netcdf_variable):
        return np.ma.asarray(raw, dtype=np.float64).filled(np.nan)
    # Match the relevant automatic mask/scale operations for classic files.
    # Mask stored (packed) values before applying scale and offset.
    raw = np.asarray(raw)
    unsigned = raw.dtype.kind == "i" and str(attr(variable, "_Unsigned", "")).lower() == "true"
    storage_dtype = raw.dtype
    if unsigned:
        raw = raw.view(np.dtype(storage_dtype.str.replace("i", "u", 1)))

    def packed(value):
        if unsigned:
            return np.asarray(value, dtype=storage_dtype).view(raw.dtype)
        return np.asarray(value)

    a = raw.astype(np.float64, copy=True)
    missing = np.zeros(a.shape, dtype=bool)
    fill = attr(variable, "_FillValue")
    if fill is None:
        defaults = {("i", 1): -127, ("i", 2): -32767, ("i", 4): -2147483647,
                    ("f", 4): np.float32(9.969209968386869e36), ("f", 8): 9.969209968386869e36}
        fill = defaults.get((storage_dtype.kind, storage_dtype.itemsize))
    for value in (fill, attr(variable, "missing_value")):
        if value is not None:
            for val in np.atleast_1d(packed(value)):
                missing |= (a == val)
    bounds = attr(variable, "valid_range")
    if bounds is not None and np.size(bounds) == 2:
        low, high = packed(bounds)
    else:
        low, high = attr(variable, "valid_min"), attr(variable, "valid_max")
        low = packed(low) if low is not None else None
        high = packed(high) if high is not None else None
    if low is not None:
        missing |= (a < low)
    if high is not None:
        missing |= (a > high)
    a[missing] = np.nan
    scale = float(attr(variable, "scale_factor", 1))
    offset = float(attr(variable, "add_offset", 0))
    if scale != 1:
        a *= scale
    if offset != 0:
        a += offset
    return a


def var(ds, name):
    if name not in ds.variables:
        raise ValueError(f"Required NetCDF variable {name!r} is missing")
    return ds.variables[name]


def field(ds, name, dimensions, *, selections=None):
    """Select first index along dimensions not requested, then transpose."""
    v = var(ds, name)
    dims = tuple(v.dimensions)
    if not all(d in dims for d in dimensions):
        raise ValueError(f"{name}: expected dimensions {dimensions}, found {dims}")
    keep = [d for d in dims if d in dimensions]
    selections = selections or {}
    key = tuple(selections.get(d, slice(None)) if d in dimensions else 0 for d in dims)
    a = read(v, key)
    return a.transpose([keep.index(d) for d in dimensions])


@dataclass
class GridData:
    longitude: np.ndarray
    latitude: np.ndarray
    mask: np.ndarray
    x: np.ndarray | None = None
    y: np.ndarray | None = None
    x_units: str | None = None
    y_units: str | None = None


def load_grid(path):
    with open_input(path) as ds:
        lon = var(ds, "longitude")
        dims = tuple(lon.dimensions)
        del lon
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
                del v
        return GridData(longitude, latitude, mask, xy.get("x"), xy.get("y"),
                        attr(ds.variables["x"], "units") if "x" in xy else None,
                        attr(ds.variables["y"], "units") if "y" in xy else None)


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


def date_label(seconds, *, legacy_offset=True):
    # The source adds twelve hours when naming its output files.
    return (EPOCH + timedelta(seconds=float(seconds) + (43200 if legacy_offset else 0))).strftime("%Y-%m-%d")


ALIASES = {"fcst": ("fcst", "forecast"), "pers": ("pers", "persistence")}


@dataclass
class LeadAxis:
    """The actual forecast offsets, if available, in addition to the lead count."""
    length: int
    values: np.ndarray | None = None
    units: str | None = None

    def subset(self, n):
        if not 0 < n <= self.length:
            raise ValueError(f"Requested {n} of {self.length} available leads")
        return LeadAxis(n, None if self.values is None else self.values[:n], self.units)

    def equivalent(self, other):
        return (self.length == other.length and self.units == other.units and
                ((self.values is None and other.values is None) or
                 (self.values is not None and other.values is not None and
                  np.array_equal(self.values, other.values))))


@dataclass
class Observations:
    longitude: np.ndarray
    latitude: np.ndarray
    observation: np.ndarray
    qc02: np.ndarray
    qc07: np.ndarray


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


class Class4Reader:
    """Read CLASS4 metadata once and data in contiguous, bounded profile blocks.

    Operational schema: numobs, numvars, numdeps, numfcsts. Read the actual
    leadtime coordinate rather than guessing lead durations from the index.
    """

    def __init__(self, ds, model, kinds, *, require_time=True):
        self.ds = ds
        lon = var(ds, "longitude")
        dims = tuple(lon.dimensions)
        if len(dims) != 1:
            raise ValueError("CLASS4 longitude must be a one-dimensional profile array")
        self.profile = dims[0]
        self.nobs = lon.shape[0]
        self.configuration = attr(ds, "configuration")
        self.system = attr(ds, "system")
        self.time = np.nan
        if "obs_time" in ds.variables and self.nobs:
            tv = var(ds, "obs_time")
            # Only the first observation time is used by the original workflow.
            key = tuple(0 for _ in tv.dimensions)
            value = float(read(tv, key))
            if np.isfinite(value):
                self.time = time_seconds(value, attr(tv, "units"), model,
                                         attr(tv, "calendar", "standard"))
        if require_time and not np.isfinite(self.time):
            raise ValueError("Missing or invalid first obs_time")

        # Daily product validity is useful independently of inversion time.
        stamp = attr(ds, "validity_time")
        self.validity_time = np.nan
        if stamp:
            try:
                self.validity_time = time_seconds(0, f"seconds since {stamp}", model)
            except ValueError:
                # The original time coordinate remains usable if optional
                # metadata is nonstandard.
                pass
        self.names, self.lead_dims, self.axes = {}, {}, {}
        for kind in kinds:
            name = next((name for name in ALIASES[kind] if name in ds.variables), None)
            if name is None:
                raise ValueError(f"Missing forecast/persistence variable; tried {ALIASES[kind]}")
            v = ds.variables[name]
            vd = tuple(v.dimensions)
            if self.profile not in vd:
                raise ValueError(f"{name}: no profile dimension {self.profile}")
            coordinate = ds.variables.get("leadtime")
            named = [d for d in vd if d != self.profile and
                     ("lead" in d.lower() or "echeance" in d.lower() or
                      d.lower() in ("numfcsts", "forecast", "forecast_period", "step", "z"))]
            if coordinate is not None and len(coordinate.dimensions) == 1 and coordinate.dimensions[0] in vd and coordinate.dimensions[0] != self.profile:
                ld = coordinate.dimensions[0]
            elif len(named) == 1:
                ld = named[0]
            elif len(vd) == 4 and vd[-2] != self.profile:
                ld = vd[-2]
            elif len(vd) == 2:
                ld = next(d for d in vd if d != self.profile)
            else:
                raise ValueError(f"Cannot identify lead-time dimension in {name}: {vd}")
            self.names[kind], self.lead_dims[kind] = name, ld
            length = v.shape[vd.index(ld)]
            coordinate = next((ds.variables[n] for n in ("leadtime", ld)
                               if n in ds.variables and ds.variables[n].dimensions == (ld,)), None)
            values, units = None, None
            if coordinate is not None:
                values = read(coordinate)
                if values.shape != (length,) or not np.isfinite(values).all():
                    raise ValueError(f"{name}: invalid lead-time coordinate")
                units = attr(coordinate, "units", attr(coordinate, "unit"))
                if units is not None:
                    units = str(units).strip().lower()
                # Standardize known durations to hours without assuming
                # a unit when the source has none.
                factors = {"h": 1, "hour": 1, "hours": 1, "hr": 1, "hrs": 1,
                           "d": 24, "day": 24, "days": 24,
                           "s": 1/3600, "sec": 1/3600, "second": 1/3600,
                           "seconds": 1/3600}
                if units in factors:
                    values = values * factors[units]
                    units = "hours"
            self.axes[kind] = LeadAxis(length, values, units)

    def observations(self, block):
        p = (self.profile,)
        return Observations(*(field(self.ds, name, p,
                                    selections={self.profile: block})
                              for name in ("longitude", "latitude", "observation", "QC02", "QC07")))

    def prediction(self, kind, block, nlead=None):
        p = self.profile
        if kind == "best":
            return field(self.ds, "best_estimate", (p,), selections={p: block})[None, :]
        ld = self.lead_dims[kind]
        return field(self.ds, self.names[kind], (ld, p),
                     selections={p: block, ld: slice(0, nlead)})

    def blocks(self, chunk_size):
        for start in range(0, self.nobs, chunk_size):
            yield slice(start, min(start + chunk_size, self.nobs))

    @property
    def label_time(self):
        # The file describes a specific forecast-valid day. Prefer its
        # validity_time for filenames, falling back to the legacy +12h rule.
        return self.validity_time if np.isfinite(self.validity_time) else self.time + 43200


@contextmanager
def open_class4(path, model, kinds, *, require_time=True):
    with open_input(path) as ds:
        reader = Class4Reader(ds, model, kinds, require_time=require_time)
        try:
            yield reader
        finally:
            reader.ds = None


def load_daily(path, model, kinds, *, require_time=True):
    """Convenience whole-file reader for small datasets and external callers."""
    with open_class4(path, model, kinds, require_time=require_time) as reader:
        b = slice(None)
        o = reader.observations(b)
        return DailyData(o.longitude, o.latitude, o.observation,
                         reader.prediction("best", b)[0], o.qc02, o.qc07, reader.time,
                         {k: reader.prediction(k, b) for k in kinds})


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


def read_config(path, year=None, month=None, *, input_files=None, data_dir=None, allow_empty=False):
    parser = configparser.ConfigParser()
    if not parser.read(path):
        raise FileNotFoundError(path)
    c = parser["PATH"]
    model = c["model"]
    date = f"{year:04d}_{month:02d}" if year is not None and month is not None else ""
    if input_files:
        files = [Path(p) for p in input_files]
    else:
        if not date:
            raise ValueError("Monthly discovery requires a year and month")
        stamp = f"{year:04d}{month:02d}"
        directory = Path(data_dir) if data_dir else Path(c["DIRDATA"])
        if not directory.is_dir():
            raise FileNotFoundError(f"CLASS4 data directory does not exist: {directory}")
        files = [Path(p) for p in sorted(glob.glob(str(directory /
                                                      f"class4_{stamp}*{model}*aice.nc")))]
        if not files and not allow_empty:
            raise FileNotFoundError(f"No CLASS4 files for {model} in {directory} for {stamp}")
    return RunConfig(files, model, Path(c["cl_dirmask"]), Path(c["cl_path"]),
                     c.getfloat("rl_seuil"), c.getfloat("rl_seuil2"),
                     c.getint("il_echeances", fallback=None), date)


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

    def __init__(self, path, dims, attributes, *, file_format="classic"):
        self.file_format = resolve_output_format(file_format)
        self.nc4 = self.file_format == "netcdf4"
        self.path = Path(path)
        self.ds = (_netcdf4_dataset()(path, "w", format="NETCDF4") if self.nc4
                   else netcdf_file(path, "w", version=2))
        try:
            for name, length in dims.items():
                self.ds.createDimension(name, length)
            for name, value in attributes.items():
                setattr(self.ds, name, value)
        except BaseException:
            self.close()
            raise

    def close(self):
        ds, self.ds = self.ds, None
        if ds is not None:
            try:
                ds.close()
            except (OSError, RuntimeError) as exc:
                raise OSError(f"{self.path}: {self.file_format} output close failed: {exc}") from exc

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
