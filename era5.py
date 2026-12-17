"""Download ERA5 and prepare wind or wave forcing for TELEMAC."""

import argparse
from contextlib import ExitStack
from datetime import datetime, timedelta, timezone
import os
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory
from zipfile import ZipFile, is_zipfile

import numpy as np


# CDS name, NetCDF name, Selafin name and unit
FIELDS = {
    "wind": (
        ("10m_u_component_of_wind", "u10", "WIND ALONG X", "M/S"),
        ("10m_v_component_of_wind", "v10", "WIND ALONG Y", "M/S"),
        ("surface_pressure", "sp", "PATM", "PA"),
    ),
    "wave": (
        ("significant_height_of_combined_wind_waves_and_swell", "swh", "WAVE HEIGHT", "M"),
        ("mean_wave_period", "mwp", "WAVE PERIOD", "S"),
        ("mean_wave_direction", "mwd", "WAVE DIRECTION", "DEGREES"),
    ),
}
HOUR = timedelta(hours=1)
DOWNLOAD_NAME = re.compile(r"(wind|wave)_(\d{8}T\d{2})_(\d{8}T\d{2})")


def utc_hour(value):
    try:
        date = datetime.fromisoformat(value.replace("Z", "+00:00"))
        if date.tzinfo:
            date = date.astimezone(timezone.utc).replace(tzinfo=None)
        if date.minute or date.second or date.microsecond:
            raise ValueError
        return date
    except ValueError:
        raise argparse.ArgumentTypeError("Use an ISO datetime on an exact hour") from None


def periods(start, end):
    while start <= end:
        boundary = datetime(start.year, 7, 1) if start.month <= 6 else datetime(start.year + 1, 1, 1)
        stop = min(end, boundary - HOUR)
        yield start, stop
        start = boundary


def request_for(kind, start, stop, area):
    dates = [start + i * HOUR for i in range((stop - start) // HOUR + 1)]
    return {
        "product_type": ["reanalysis"],
        "variable": [field[0] for field in FIELDS[kind]],
        "year": [str(start.year)],
        "month": sorted({date.strftime("%m") for date in dates}),
        "day": sorted({date.strftime("%d") for date in dates}),
        "time": sorted({date.strftime("%H:00") for date in dates}),
        "area": list(area),
        "data_format": "netcdf",
        "download_format": "zip",
    }


def write_nc3(source, output, kind, start=None, stop=None):
    import xarray as xr

    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp, ExitStack() as stack:
        temp = Path(temp)
        files = [source]
        if is_zipfile(source):
            archive = stack.enter_context(ZipFile(source))
            files = []
            for member in archive.infolist():
                if not member.is_dir() and Path(member.filename).suffix.lower() in {".nc", ".nc4"}:
                    target = temp / f"part_{len(files)}.nc"
                    with archive.open(member) as src, target.open("wb") as dst:
                        shutil.copyfileobj(src, dst)
                    files.append(target)
        datasets = [stack.enter_context(xr.open_dataset(file)) for file in files]
        if kind is None:
            available = set().union(*(set(ds.data_vars) for ds in datasets))
            matches = [name for name, fields in FIELDS.items()
                       if all(field[1] in available for field in fields)]
            if len(matches) != 1:
                raise ValueError(f"Cannot infer a single data type from {source}; specify --kind")
            kind = matches[0]
        names = [field[1] for field in FIELDS[kind]]
        selected = []
        for ds in datasets:
            keep = [name for name in names if name in ds.data_vars]
            if keep:
                if "valid_time" in ds.dims:
                    ds = ds.rename({"valid_time": "time"})
                selected.append(ds[keep].reset_coords(drop=True))
        datasets = selected
        if not datasets:
            raise ValueError(f"No {kind} variables found in {source}")
        for ds in datasets[1:]:
            if any(not ds[axis].equals(datasets[0][axis]) for axis in ("latitude", "longitude")):
                raise ValueError(f"Inconsistent spatial grids in {source}")
        ds = xr.combine_by_coords(datasets, combine_attrs="override", join="exact") if len(datasets) > 1 else datasets[0]
        ds = ds[names].sortby("time").sel(time=slice(start, stop))
        if not ds.sizes["time"] or not ds.indexes["time"].is_unique:
            raise ValueError(f"Empty or duplicate time records in {source}")
        if start is not None and stop is not None:
            expected = np.arange(np.datetime64(start), np.datetime64(stop + HOUR), np.timedelta64(1, "h"))
            if not np.array_equal(ds.time.values, expected):
                raise ValueError(f"CDS response does not cover every requested hour in {source}")
        ds = ds.transpose("time", "latitude", "longitude")
        ds = ds.drop_encoding()
        encoding = {name: {"dtype": "float32", "_FillValue": np.float32(1e20)} for name in names}
        encoding["time"] = {"dtype": "float64", "units": "hours since 1900-01-01 00:00:00"}
        temporary_output = temp / "converted.nc"
        ds.to_netcdf(temporary_output, engine="netcdf4", format="NETCDF3_64BIT_OFFSET", encoding=encoding)
        temporary_output.replace(output)


def download(args, parser):
    import cdsapi

    if args.years:
        first, last = args.years[0], args.years[-1]
        if len(args.years) > 2 or not 1940 <= first <= last <= 9998:
            parser.error("--years expects one year or an ascending pair of years")
        start, end = datetime(first, 1, 1), datetime(last, 12, 31, 23)
    else:
        if args.end is None:
            parser.error("--start requires --end")
        start, end = args.start, args.end
    if args.years and args.end is not None:
        parser.error("--end is only used with --start")
    if start > end or start.year < 1940 or end.year > 9998:
        parser.error("Choose an ascending ERA5 date range from 1940 onward")
    north, west, south, east = args.area
    if not (-90 <= south < north <= 90 and -180 <= west < east <= 180):
        parser.error("--area expects North West South East without crossing the antimeridian")

    args.output.mkdir(parents=True, exist_ok=True)
    client = cdsapi.Client()
    kinds = FIELDS if args.kind == "both" else [args.kind]
    for begin, stop in periods(start, end):
        for kind in kinds:
            stem = f"{kind}_{begin:%Y%m%dT%H}_{stop:%Y%m%dT%H}"
            archive = args.output / "raw" / f"{stem}.zip"
            archive.parent.mkdir(parents=True, exist_ok=True)
            with TemporaryDirectory(dir=archive.parent) as temp:
                response = Path(temp) / "download"
                print(f"Requesting {kind}: {begin} to {stop} UTC", flush=True)
                client.retrieve("reanalysis-era5-single-levels", request_for(kind, begin, stop, args.area), str(response))
                if not is_zipfile(response):
                    archive = archive.with_suffix(".nc")
                response.replace(archive)
            print(f"Wrote {archive}")


def prepare_selafin_input(source, output, kind):
    # CDS request lists can include extra hours. Recover the exact interval
    # from the filenames produced by the download command.
    match = DOWNLOAD_NAME.fullmatch(source.stem)
    start = stop = None
    if match:
        downloaded_kind, first, last = match.groups()
        if kind and kind != downloaded_kind:
            raise ValueError(f"{source} contains {downloaded_kind}, but --kind is {kind}")
        kind = downloaded_kind
        start = datetime.strptime(first, "%Y%m%dT%H")
        stop = datetime.strptime(last, "%Y%m%dT%H")
    write_nc3(source, output, kind, start, stop)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    retrieve = commands.add_parser("download", help="Download and retain the original CDS files")
    retrieve.add_argument("--kind", choices=["wind", "wave", "both"], required=True)
    dates = retrieve.add_mutually_exclusive_group(required=True)
    dates.add_argument("--years", nargs="+", type=int, metavar="YEAR")
    dates.add_argument("--start", type=utc_hour)
    retrieve.add_argument("--end", type=utc_hour, help="Inclusive last UTC hour")
    retrieve.add_argument("--area", nargs=4, type=float, required=True, metavar=("N", "W", "S", "E"))
    retrieve.add_argument("--output", type=Path, required=True)

    nc3 = commands.add_parser("nc3", help="Convert an existing CDS ZIP or NetCDF file")
    nc3.add_argument("source", type=Path)
    nc3.add_argument("output", type=Path)
    nc3.add_argument("--kind", choices=FIELDS, required=True)

    slf = commands.add_parser("selafin", help="Convert CDS NetCDF or ZIP to Selafin via NetCDF-3")
    slf.add_argument("source", type=Path, help="CDS ZIP, NetCDF file, or directory of these files")
    slf.add_argument("output", type=Path, help="Output file or directory, matching the input")
    slf.add_argument("--kind", choices=FIELDS, help="Infer from variables by default")
    slf.add_argument("--simulation", type=lambda value: "wave" if value == "tomawac" else value,
                     choices=["tidal", "wave"], default="tidal",
                     help="TELEMAC 9 wind variable names (default: tidal)")
    slf.add_argument("--precision", choices=["single", "double"], default="single",
                     help="Selafin precision (default: single, for Blue Kenue compatibility)")
    slf.add_argument("--telemac-scripts", type=Path, default=Path(os.environ.get("TELEMAC_SCRIPTS", "C:/telemac/scripts/python3")))
    slf.add_argument("--utm-zone", help="For example 30N. With a mesh, this also declares its CRS.")
    slf.add_argument("--mesh", type=Path, help="Target triangular 2D Selafin mesh")
    slf.add_argument("--missing", choices=["error", "nan"], default="error")

    args = parser.parse_args()
    try:
        if args.command == "download":
            download(args, parser)
        elif args.command == "nc3":
            if args.source.resolve() == args.output.resolve():
                raise ValueError("Choose a different output file")
            write_nc3(args.source, args.output, args.kind)
        else:
            from selafin import convert_files
            convert_files(args, FIELDS, prepare_selafin_input)
    except (OSError, ValueError, KeyError, ImportError) as exc:
        parser.exit(1, f"Error: {exc}\n")


if __name__ == "__main__":
    main()
