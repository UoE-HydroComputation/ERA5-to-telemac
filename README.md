# ERA5 to TELEMAC Selafin

Download ERA5 wind, surface pressure, or wave data and convert it to TELEMAC 9 Selafin, optionally on a target mesh.

## Setup

Run commands from the repository root with Python 3.11 or newer. If you use a virtual environment, activate it before installing dependencies and running the examples.

```powershell
python -m pip install -r requirements.txt
```

- **For downloads**, sign in to CDS, save the configuration below in `$HOME/.cdsapirc`, and accept the ERA5 dataset terms. Keep your token outside the repository. [CDS API setup](https://cds.climate.copernicus.eu/how-to-api) · [ERA5 hourly single levels](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels?tab=download)
- **For Selafin conversion**, install OpenTELEMAC v9 Python utilities. The default path is `C:/telemac/scripts/python3`. Override it with `--telemac-scripts` or `TELEMAC_SCRIPTS`. Downloads and standalone NetCDF-3 conversion work without TELEMAC. Local conversions work without a CDS account.

```text
url: https://cds.climate.copernicus.eu/api
key: <your personal access token>
```

## Download

```powershell
python era5.py download --kind both --years 2014 2018 --area 61.25 -2.5 59.25 -0.25 --output data
```

- Choose `wind`, `wave`, or `both`. Wind includes surface pressure. With `both`, CDS receives separate wind and wave requests so each keeps its own grid.
- Use `--years` with one year or an inclusive year range, or use `--start` and `--end` for inclusive UTC hours. Requests are split at January and July boundaries.
- Supply bounds in **north, west, south, east** order. The original NetCDF-4 responses are saved under the output directory's `raw/` folder, typically as ZIP files. Keep the download filenames so conversion can recover the exact requested interval.

## Convert to Selafin

```powershell
python era5.py selafin data/raw data/selafin --simulation tidal
```

Pass a CDS ZIP or NetCDF file and an output `.slf`, or pass input and output directories. Conversion stages temporary NetCDF-3 for compatibility with the legacy TELEMAC ECMWF reader, which supports NetCDF-3 only. The first NetCDF timestamp becomes the Selafin start time in UTC.

- Coordinates default to longitude and latitude. Use `--utm-zone 30N` or another zone with an explicit hemisphere. With `--mesh`, interpolation is onto a 2D triangular Selafin mesh in the selected CRS. Download an area large enough to cover its nodes. Wind components retain their ERA5 eastward and northward values under either coordinate option.
- `--simulation tomawac` writes `WIND ALONG X`, `WIND ALONG Y`, and `PATM`. `--simulation tidal` (default) writes `WINDX`, `WINDY`, and `PATM`. These are TELEMAC 9 names, padded to 16 characters. Wave data writes `WAVE HEIGHT`, `WAVE PERIOD`, and `WAVE DIRECTION`.
- Single-precision `SERAFIN` is the default for Blue Kenue. Use `--precision double` for `SERAFIND`. Missing values stop conversion by default. Use `--missing nan` to preserve gaps.

To save a NetCDF-3 file separately, run `python era5.py nc3 existing_waves.zip waves.nc --kind wave`.

## Worked examples

Both examples prepare hourly wind and pressure forcing for **20–28 December 2016**, starting and ending at **00:00 UTC** (193 records, endpoints included).

### North Atlantic TOMAWAC mesh in longitude and latitude

```powershell
python era5.py download --kind wind --start 2016-12-20T00:00Z --end 2016-12-28T00:00Z --area 71 -76 8 11 --output data/atlantic
python era5.py selafin data/atlantic/raw data/atlantic/selafin --mesh examples/NorthAtlantic_Sphere.slf --simulation tomawac
```

### Regional tidal-flow mesh in WGS 84 / UTM zone 30N

```powershell
python era5.py download --kind wind --start 2016-12-20T00:00Z --end 2016-12-28T00:00Z --area 61.5 -6.5 57.5 2 --output data/regional
python era5.py selafin data/regional/raw data/regional/selafin --mesh examples/Regional_UTM.slf --utm-zone 30N --simulation tidal
```

Each example writes `wind_20161220T00_20161228T00.slf` in its own `selafin/` directory.
