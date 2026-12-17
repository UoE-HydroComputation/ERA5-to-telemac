"""Write wave or atmospheric forcing using the TELEMAC 9 Selafin writer."""

from contextlib import closing
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

from netCDF4 import Dataset, num2date
import numpy as np
from pyproj import Transformer


def grid_mesh(slf, lon, lat):
    x, y = np.meshgrid(lon, lat)
    nodes = np.arange(x.size).reshape(x.shape)
    lower_left = nodes[:-1, :-1].ravel()
    lower_right = nodes[:-1, 1:].ravel()
    upper_left = nodes[1:, :-1].ravel()
    upper_right = nodes[1:, 1:].ravel()
    triangles = np.concatenate([
        np.column_stack([lower_left, lower_right, upper_left]),
        np.column_stack([lower_right, upper_right, upper_left]),
    ])
    boundary = np.concatenate([nodes[0, :-1], nodes[:-1, -1],
                               nodes[-1, :0:-1], nodes[:0:-1, 0]])
    ipobo = np.zeros(x.size, dtype=int)
    ipobo[boundary] = np.arange(1, len(boundary) + 1)
    slf.meshx, slf.meshy = x.ravel(), y.ravel()
    slf.ikle3, slf.ipob3 = triangles, ipobo
    slf.iparam = [0, 0, 0, 0, 0, 0, 0, len(boundary), 0, 1]


def axis_weights(axis, points):
    # Small excursions can result from the mesh file's coordinate precision.
    tolerance = 1e-5
    if not np.isfinite(points).all() or np.any((points < axis[0] - tolerance) | (points > axis[-1] + tolerance)):
        raise ValueError("Target mesh extends outside the ERA5 grid. Download a larger area.")
    points = np.clip(points, axis[0], axis[-1])
    left = np.searchsorted(axis, points, side="right").clip(1, len(axis) - 1) - 1
    fraction = (points - axis[left]) / (axis[left + 1] - axis[left])
    return left, fraction


def mesh_weights(lon, lat, x, y):
    i, dx = axis_weights(lon, x)
    j, dy = axis_weights(lat, y)
    indices = (np.stack([j, j, j + 1, j + 1]), np.stack([i, i + 1, i, i + 1]))
    weights = np.stack([(1 - dy) * (1 - dx), (1 - dy) * dx, dy * (1 - dx), dy * dx])
    return indices, weights


def interpolate(values, sampling, circular):
    indices, weights = sampling
    samples = np.where(weights > 0, values[indices], 0)
    if circular:
        resultant = np.sum(weights * np.exp(1j * np.deg2rad(samples)), axis=0)
        direction = np.rad2deg(np.angle(resultant)) % 360
        return np.where(np.abs(resultant) > 1e-10, direction, np.nan)
    return np.sum(weights * samples, axis=0)


def make_projection(zone):
    if not zone:
        return None, None
    match = re.fullmatch(r"([1-9]|[1-5][0-9]|60)([NS])", zone.upper())
    if not match:
        raise ValueError("Use a UTM zone such as 30N or 56S")
    number, hemisphere = match.groups()
    epsg = (32600 if hemisphere == "N" else 32700) + int(number)
    return (Transformer.from_crs(4326, epsg, always_xy=True),
            Transformer.from_crs(epsg, 4326, always_xy=True))


def convert(source, output, args, fields, Selafin, projection, inverse):
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.resolve() in {source.resolve(), args.mesh.resolve() if args.mesh else None}:
        raise ValueError("Choose an output file distinct from the source and target mesh")
    with Dataset(source) as data, TemporaryDirectory(dir=output.parent) as temp:
        available = [kind for kind, group in fields.items() if all(field[1] in data.variables for field in group)]
        kind = args.kind or (available[0] if len(available) == 1 else None)
        if kind not in available:
            raise ValueError(f"Cannot identify a complete set of requested variables in {source}; check --kind")
        group = fields[kind]
        time = data["time"]
        dates = num2date(time[:], time.units, getattr(time, "calendar", "standard"))
        if not len(dates):
            raise ValueError(f"No time records in {source}")
        start = dates[0]
        seconds = np.array([(date - start).total_seconds() for date in dates])
        if np.any(np.diff(seconds) <= 0):
            raise ValueError(f"Time records must be strictly increasing in {source}")

        longitude = (np.asarray(data["longitude"][:]) + 180) % 360 - 180
        latitude = np.asarray(data["latitude"][:])
        lon_order, lat_order = np.argsort(longitude), np.argsort(latitude)
        lon, lat = longitude[lon_order], latitude[lat_order]
        for axis in (lon, lat):
            if axis.ndim != 1 or len(axis) < 2 or not np.isfinite(axis).all() or np.any(np.diff(axis) <= 0):
                raise ValueError(f"Expected distinct coordinates on a rectilinear grid in {source}")

        slf = Selafin("")
        sampling = None
        if args.mesh:
            mesh = Selafin(str(args.mesh))
            with closing(mesh.file["hook"]):
                if mesh.nplan != 1 or mesh.ndp3 != 3:
                    raise ValueError("The target must be a 2D triangular Selafin mesh")
                slf.meshx, slf.meshy = mesh.meshx, mesh.meshy
                slf.ikle3, slf.ipob3 = mesh.ikle3, mesh.ipob3
                slf.iparam = list(mesh.iparam)
            x = slf.meshx + slf.iparam[2]
            y = slf.meshy + slf.iparam[3]
            if inverse:
                x, y = inverse.transform(x, y)
            sampling = mesh_weights(lon, lat, (x + 180) % 360 - 180, y)
        else:
            grid_mesh(slf, lon, lat)
            if projection:
                slf.meshx, slf.meshy = projection.transform(slf.meshx, slf.meshy)

        slf.npoin2 = slf.npoin3 = len(slf.meshx)
        slf.nelem3, slf.ndp3 = slf.ikle3.shape
        format_tag, float_format = ("SERAFIND", ("d", 8)) if args.precision == "double" else ("SERAFIN ", ("f", 4))
        slf.title = f"ERA5 {kind.upper():<67}" + format_tag
        slf.iparam[9] = 1
        slf.datetime = list(start.timetuple()[:6])
        slf.tags["times"] = seconds
        names = [field[2] for field in group]
        if kind == "wind" and args.simulation == "tidal":
            names[:2] = ["WINDX", "WINDY"]
        slf.varnames = [name.ljust(16) for name in names]
        slf.varunits = [field[3].ljust(16) for field in group]
        slf.nbv1 = len(group)
        variables = [data[field[1]] for field in group]
        if any(var.dimensions != ("time", "latitude", "longitude") for var in variables):
            raise ValueError(f"Expected variables on (time, latitude, longitude) in {source}")

        temporary_output = Path(temp) / "forcing.slf"
        with temporary_output.open("wb") as file:
            slf.fole = {"hook": file, "endian": ">", "float": float_format}
            slf.append_header_slf()
            for index, date in enumerate(dates):
                frame = []
                for var in variables:
                    values = var[index].astype("float64").filled(np.nan)[np.ix_(lat_order, lon_order)]
                    values = interpolate(values, sampling, var.name == "mwd") if sampling else values.ravel()
                    if args.missing == "error" and not np.isfinite(values).all():
                        raise ValueError(f"{source}: missing {var.name} at {date}; use --missing nan to preserve gaps")
                    frame.append(values)
                slf.append_core_time_slf(index)
                slf.append_core_vars_slf(frame)
        temporary_output.replace(output)
    print(f"Wrote {output}")


def convert_files(args, fields, prepare_input):
    scripts = args.telemac_scripts.resolve()
    if not (scripts / "data_manip" / "formats" / "selafin.py").is_file():
        raise ValueError(f"TELEMAC 9 Python scripts not found in {scripts}")
    sys.path.insert(0, str(scripts))
    from data_manip.formats.selafin import Selafin

    projection, inverse = make_projection(args.utm_zone)
    if args.source.is_dir():
        sources = sorted(path for path in args.source.iterdir()
                         if path.is_file() and path.suffix.lower() in {".nc", ".nc4", ".zip"})
        if not sources:
            raise ValueError(f"No NetCDF or ZIP files in {args.source}")
        jobs = [(source, args.output / source.with_suffix(".slf").name) for source in sources]
    else:
        jobs = [(args.source, args.output)]
    if len({output.resolve() for _, output in jobs}) != len(jobs):
        raise ValueError("Multiple input files would write to the same Selafin path")
    for source, output in jobs:
        if output.resolve() == source.resolve():
            raise ValueError("Choose a Selafin output distinct from its input")
        with TemporaryDirectory() as temp:
            nc3 = Path(temp) / source.with_suffix(".nc").name
            prepare_input(source, nc3, args.kind)
            convert(nc3, output, args, fields, Selafin, projection, inverse)
