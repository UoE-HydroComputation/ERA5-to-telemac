# ERA5 to TELEMAC Selafin

Run the commands from this folder with Python 3.11 or newer.

```powershell
python -m pip install -r requirements.txt
```

Run the install and workflow commands with the same Python interpreter. If PowerShell reports `No module named 'cdsapi'`, run `python -c "import sys; print(sys.executable)"` to see which interpreter it selected. If you already installed the dependencies in a virtual environment, activate it in this PowerShell session or replace `python` in the examples with `& "C:\path\to\venv\Scripts\python.exe"`.

The `download` and standalone `nc3` commands use the packages in `requirements.txt` and work without a TELEMAC installation. The `selafin` command uses the Selafin writer from the OpenTELEMAC v9 Python scripts. The default is `C:/telemac/scripts/python3`. Set `TELEMAC_SCRIPTS` or pass `--telemac-scripts` for a different installation.

## CDS account setup for downloads

1. Sign in to the Copernicus Climate Data Store and copy the API configuration shown for your account. [CDS API setup](https://cds.climate.copernicus.eu/how-to-api)
2. Save it in `.cdsapirc` in your home directory. On Windows, open the file with `notepad "$HOME\.cdsapirc"` in PowerShell and save it as `.cdsapirc`. Keep the token private and outside the repository.

   ```text
   url: https://cds.climate.copernicus.eu/api
   key: <your personal access token>
   ```

3. While signed in to the same account, accept the terms for ERA5 hourly data on single levels before requesting a download. [ERA5 dataset](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels?tab=download)

The download command reads these credentials through `cdsapi.Client()`. Local NetCDF and Selafin conversions can run without a CDS account.

## 1. Download original ERA5 NetCDF-4

```powershell
python era5.py download --kind both --years 2014 2018 --area 61.25 -2.5 59.25 -0.25 --output data
python era5.py download --kind wind --start 2014-01-07T06:00Z --end 2014-01-14T18:00Z --area 61.25 -2.5 59.25 -0.25 --output data
```

- Choose `wind`, `wave`, or `both`. With `both`, each date segment makes independent atmospheric and wave requests so each keeps its own grid.
- `--years` accepts a single year or an inclusive first and last year. Custom start and end hours are both inclusive. Unzoned timestamps are interpreted as UTC. A date without a time means midnight.
- Full years are split into Jan–Jun and Jul–Dec. Custom ranges are split at the same calendar boundaries. The CDS month/day/hour lists can retrieve extra hours near the edges. Keep the original filenames so the Selafin workflow can recover the requested UTC interval, trim extra hours, and check for missing timestamps. For a large geographic area, use shorter date ranges if CDS rejects the request size.
- Specify the area as north, west, south, east. Use a separate output directory for each region. The filenames encode the variable group and UTC date range.
- Original CDS responses go under `data/raw`, typically as ZIP archives containing NetCDF-4 files.

For a CDS file you already downloaded, run the NetCDF-3 step on its own:

```powershell
python era5.py nc3 existing_waves.zip data/nc3/existing_waves.nc --kind wave
```

## 2. Convert to Selafin via NetCDF-3

```powershell
python era5.py selafin data/raw data/selafin_tidal --simulation tidal
python era5.py selafin data/raw data/selafin_tomawac --simulation tomawac --utm-zone 30N
python era5.py selafin data/raw data/selafin_on_mesh --utm-zone 30N --mesh model.slf
```

Pass one CDS ZIP or NetCDF file and one `.slf` output to convert a single file. A directory input converts each ZIP or NetCDF file using the same options. Each output retains its source time segment. The workflow stages a temporary 64-bit offset NetCDF-3 file because TELEMAC v9's legacy ECMWF NetCDF reader uses SciPy's NetCDF-3-only reader. The temporary file is removed after conversion, and the original download is retained.

- By default the output coordinates are longitude and latitude in degrees. `--utm-zone 30N` selects WGS 84 / UTM zone 30N in metres. Use an explicit hemisphere suffix.
- `--mesh` takes a 2D triangular Selafin mesh. The mesh must already use the selected output CRS. The result preserves its coordinates and connectivity. The tool samples the ERA5 grid at the mesh nodes using bilinear interpolation in longitude and latitude. It interpolates wave direction circularly to handle the 0°/360° crossing.
- The target must lie inside the actual ERA5 grid. Download an area with enough margin to cover its nodes. Missing values stop conversion by default. Use `--missing nan` to write gaps explicitly, for example when inspecting a source wave grid with land points.
- For TELEMAC 9, `--simulation tomawac` writes `WIND ALONG X`, `WIND ALONG Y`, and `PATM`. `--simulation tidal` (default) writes `WINDX`, `WINDY`, and `PATM`. Names are padded with spaces to exactly 16 characters. TELEMAC 8 naming conventions are outside this workflow.
- Wind components retain their ERA5 eastward and northward values under either coordinate option. Wave files contain `WAVE HEIGHT`, `WAVE PERIOD`, and `WAVE DIRECTION`, with the ERA5 true-north direction convention.
- The Selafin header uses the first actual NetCDF timestamp as the UTC start. Frame times are elapsed seconds from that timestamp. This avoids the hardcoded date conversion in the older ECMWF utility.
- Selafin output defaults to single-precision `SERAFIN` for compatibility with Blue Kenue. Use `--precision double` to write `SERAFIND` when the downstream reader supports it. If an earlier export fails to open in Blue Kenue, rerun the Selafin conversion from the existing download.

For an existing legacy Selafin file whose timestamp header alone needs repair, TELEMAC v9 can set the date and time separately from this workflow:

```powershell
python C:/telemac/scripts/python3/run_telfile.py alter old.slf corrected.slf --datetime "2014-01-07 06:00:00"
```

## Worked example with the Atlantic and regional meshes

Run these PowerShell commands from the repository root, where `era5.py` is located. The two mesh files are in `examples/`. Both cases use hourly ERA5 wind and pressure from **20 December 2016 00:00 UTC through 28 December 2016 00:00 UTC**, inclusive (193 records). The download bounds include a margin around each mesh so all nodes fall inside the ERA5 interpolation grid.

### TOMAWAC wind forcing on NorthAtlantic_Sphere.slf

The mesh spans 75°W to 10°E and 9°N to 70°N. The Selafin output keeps the mesh in longitude and latitude and writes `WIND ALONG X`, `WIND ALONG Y`, and `PATM`.

```powershell
python era5.py download --kind wind --start 2016-12-20T00:00Z --end 2016-12-28T00:00Z --area 71 -76 8 11 --output data/atlantic
python era5.py selafin data/atlantic/raw data/atlantic/selafin --mesh examples/NorthAtlantic_Sphere.slf --simulation tomawac
```

### Flow forcing on Regional_UTM.slf

The example uses WGS 84 / UTM zone 30N, consistent with the regional Shetland setup. In that CRS the mesh spans approximately 6.12°W to 1.37°E and 58.04°N to 61.06°N. The Selafin output keeps the mesh in UTM metres and writes `WINDX`, `WINDY`, and `PATM`.

```powershell
python era5.py download --kind wind --start 2016-12-20T00:00Z --end 2016-12-28T00:00Z --area 61.5 -6.5 57.5 2 --output data/regional
python era5.py selafin data/regional/raw data/regional/selafin --mesh examples/Regional_UTM.slf --utm-zone 30N --simulation tidal
```

Each case writes `wind_20161220T00_20161228T00.slf` in its own `selafin` directory. These examples prepare atmospheric forcing. ERA5 wave height, period, and direction are a separate product available through `--kind wave`.
