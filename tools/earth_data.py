"""Earth's reference data for the calibration harness (ticket M4-08).

Downloads the reference datasets of docs/decisions.md (D-16) into a data
directory (by default data/earth/, git-ignored), converts them into the
.kraster files that `kuniumi calibrate` reads (format: crates/kuniumi-io/
src/raster.rs), and prints the observations' global and zonal means and
ETOPO's land fraction computed from the source files on their own grids, the
independent reference for the import.

    tools/.venv/bin/python tools/earth_data.py download [DIR]
    tools/.venv/bin/python tools/earth_data.py convert [DIR]
    tools/.venv/bin/python tools/earth_data.py summary [DIR]

`download` needs only the standard library; `convert` and `summary` read
the NetCDF-4 (HDF5) files with h5py and numpy (tools/requirements.txt,
D-11).

Datasets (licences and citations in D-16):

- ETOPO 2022, 60 arc-second ice-surface elevation (NOAA NCEI 2022,
  doi:10.25921/fd45-gt74; CC0-1.0), heights in metres on EGM2008, taken as
  the sea level.
- NCEP/NCAR Reanalysis 1, monthly long-term mean of the 2 m air temperature,
  1991-2020 (Kalnay et al. 1996; NOAA PSL, no restrictions), on the T62
  Gaussian grid (192 x 94).
- GPCP v2.3 monthly precipitation, long-term mean 1991-2020 (Adler et al.
  2018; NOAA PSL, no restrictions), 2.5 degrees (144 x 72).

Conversion:

- ETOPO's 21,600 x 10,800 pixels of 1' become 3,600 x 1,800 pixels of 0.1
  degree (blocks of 6 x 6), three rasters: the land fraction (pixels above
  0 m are land), the mean height of the land part and of the sea part (0
  where there is none), each pixel of 1' weighted by its area (the
  difference of the sines of its edges).
- The climatologies: twelve layers, January first, in kelvin and in m/s of
  liquid water (mm/day / 86,400,000); rows north first; columns rotated so
  that the first is the first longitude at or east of -180 degrees.
"""

import hashlib
import http.client
import struct
import sys
import urllib.request
from pathlib import Path

DEFAULT_DIR = Path("data/earth")

# A generic client name: no personal details in requests (ticket M4-08).
USER_AGENT = "kuniumi-tools/0.1"

ETOPO = "ETOPO_2022_v1_60s_N90W180_surface.nc"
TEMPERATURE = "air.2m.mon.ltm.1991-2020.nc"
PRECIPITATION = "precip.mon.ltm.1991-2020.nc"

# (file, URL, bytes, SHA-256, citation). The hashes were taken from the
# files downloaded for ticket M4-08 (2026-12-09).
SOURCES = [
    (
        ETOPO,
        "https://www.ngdc.noaa.gov/thredds/fileServer/global/ETOPO2022/60s/"
        "60s_surface_elev_netcdf/" + ETOPO,
        478290125,
        "74bbc5c23e85188d93f0beba8116babf69e1a8f160e8dc9f053bf8df01b197b6",
        "NOAA National Centers for Environmental Information. 2022: ETOPO 2022 "
        "15 Arc-Second Global Relief Model. NOAA National Centers for "
        "Environmental Information. https://doi.org/10.25921/fd45-gt74 (CC0-1.0)",
    ),
    (
        TEMPERATURE,
        "https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis.derived/"
        "surface_gauss/" + TEMPERATURE,
        964084,
        "c86a3c575010ca2c9414b24022361c43be6966dcdc62c821c1918e9c44ca9be9",
        "Kalnay, E., et al., 1996: The NCEP/NCAR 40-Year Reanalysis Project. "
        "Bull. Amer. Meteor. Soc., 77, 437-471. NCEP Reanalysis data provided "
        "by the NOAA PSL, Boulder, Colorado, USA, from their website at "
        "https://psl.noaa.gov",
    ),
    (
        PRECIPITATION,
        "https://downloads.psl.noaa.gov/Datasets/gpcp/" + PRECIPITATION,
        677810,
        "e72475e6687f1a6f940ce89e6645b80c241a47515b03e56d0009d3aa0cf6281c",
        "Adler, R. F., et al., 2018: The Global Precipitation Climatology "
        "Project (GPCP) Monthly Analysis (New Version 2.3) and a Review of "
        "2017 Global Precipitation. Atmosphere, 9(4), 138, "
        "doi:10.3390/atmos9040138; Adler, R. F., et al., 2003: The Version 2 "
        "Global Precipitation Climatology Project (GPCP) Monthly Precipitation "
        "Analysis (1979-Present). J. Hydrometeor., 4, 1147-1167. "
        "GPCP Precipitation data provided by the "
        "NOAA PSL, Boulder, Colorado, USA, from their website at "
        "https://psl.noaa.gov",
    ),
]

# The output files (crates/kuniumi-cli/src/calibrate.rs, DATA_FILES).
LAND_FRACTION_FILE = "relief_land_fraction.kraster"
LAND_HEIGHT_FILE = "relief_land_height.kraster"
OCEAN_HEIGHT_FILE = "relief_ocean_height.kraster"
TEMPERATURE_FILE = "temperature.kraster"
PRECIPITATION_FILE = "precipitation.kraster"

# ETOPO's reduction: blocks of 6 x 6 pixels of 1', read 270 rows at a time
# (a fifth of the file's chunks of 1,350 rows), with a chunk cache that
# holds a row of chunks (8 x 14.6 MB), so that each chunk is decompressed
# once.
BLOCK = 6
ROWS_PER_READ = 270
CHUNK_CACHE_BYTES = 1 << 28

# Attempts of a download, each resuming where the last one stopped (the
# ETOPO server sometimes answers 503 or closes the connection early).
ATTEMPTS = 5

MM_DAY_PER_M_S = 86_400_000.0
BANDS = 36


def sha256_of(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for name, url, size, sha256, citation in SOURCES:
        path = directory / name
        if path.exists() and sha256_of(path) == sha256:
            print(f"{path}: present, SHA-256 checked")
        else:
            part = path.with_name(name + ".part")
            print(f"{path}: downloading {size / 1e6:.1f} MB from {url}")
            fetch(url, part, size)
            got = sha256_of(part)
            if got != sha256:
                part.unlink()
                sys.exit(f"{path}: SHA-256 {got}, expected {sha256}; removed")
            part.rename(path)
            print(f"{path}: SHA-256 checked")
        print(f"  cite: {citation}")


def fetch(url, part, size):
    """Downloads `url` into `part` until it holds `size` bytes, resuming
    with a range request after an error or an early end."""
    import time

    if part.exists():
        part.unlink()
    for attempt in range(ATTEMPTS):
        have = part.stat().st_size if part.exists() else 0
        if have >= size:
            break
        headers = {"User-Agent": USER_AGENT}
        if have:
            headers["Range"] = f"bytes={have}-"
        try:
            request = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(request, timeout=120) as response, open(part, "ab") as f:
                if have and response.status != 206:
                    sys.exit(f"{url}: the server does not resume downloads")
                while chunk := response.read(1 << 20):
                    f.write(chunk)
        except (OSError, http.client.HTTPException) as error:
            print(f"  attempt {attempt + 1}: {error}")
            time.sleep(5)
    have = part.stat().st_size if part.exists() else 0
    if have != size:
        sys.exit(f"{url}: {have} bytes after {ATTEMPTS} attempts, expected {size}")


def write_kraster(path, name, unit, lat_deg, lon_deg, layers):
    """Writes a .kraster file: rows north first, columns west to east."""
    import numpy as np

    lat = np.deg2rad(np.asarray(lat_deg, dtype=np.float64))
    lon = np.deg2rad(np.asarray(lon_deg, dtype=np.float64))
    layers = [np.ascontiguousarray(layer, dtype=np.float64) for layer in layers]
    assert np.all(np.diff(lat) < 0) and np.all(np.diff(lon) > 0)
    assert lon[-1] - lon[0] < 2 * np.pi
    for layer in layers:
        assert layer.shape == (lat.size, lon.size) and np.all(np.isfinite(layer))
    with open(path, "wb") as f:
        f.write(b"KUNIRST\0")
        f.write(struct.pack("<I", 1))
        for text in (name, unit):
            data = text.encode()
            f.write(struct.pack("<I", len(data)))
            f.write(data)
        f.write(struct.pack("<III", lat.size, lon.size, len(layers)))
        f.write(lat.astype("<f8").tobytes())
        f.write(lon.astype("<f8").tobytes())
        for layer in layers:
            f.write(layer.astype("<f8").tobytes())
    print(f"wrote {path} ({lat.size} x {lon.size} x {len(layers)})")


def row_edges(lat_deg):
    """The northern and southern edges of each row (rad), midway between the
    centres, the outer edges at the poles (as Raster::pixel_area_sr), in the
    order of `lat_deg`."""
    import numpy as np

    lat = np.deg2rad(np.asarray(lat_deg, dtype=np.float64))
    north_first = lat[0] > lat[-1]
    if not north_first:
        lat = lat[::-1]
    edges = np.concatenate(([np.pi / 2], 0.5 * (lat[:-1] + lat[1:]), [-np.pi / 2]))
    north, south = edges[:-1], edges[1:]
    return (north, south) if north_first else (north[::-1], south[::-1])


def row_weights(lat_deg):
    """The area of each row of a raster per unit of longitude: the
    difference of the sines of its edges, midway between the centres, the
    outer edges at the poles (as Raster::pixel_area_sr)."""
    import numpy as np

    lat = np.deg2rad(np.asarray(lat_deg, dtype=np.float64))
    north_first = lat[0] > lat[-1]
    if not north_first:
        lat = lat[::-1]
    edges = np.concatenate(([np.pi / 2], 0.5 * (lat[:-1] + lat[1:]), [-np.pi / 2]))
    weights = np.sin(edges[:-1]) - np.sin(edges[1:])
    return weights if north_first else weights[::-1]


def etopo_grid(h5):
    import numpy as np

    lat = np.asarray(h5["lat"][:], dtype=np.float64)
    lon = np.asarray(h5["lon"][:], dtype=np.float64)
    z = h5["z"]
    assert z.shape == (lat.size, lon.size), z.shape
    fill = z.attrs.get("_FillValue")
    if fill is not None and getattr(fill, "shape", ()):
        fill = fill[0]
    assert lat.size % BLOCK == 0 and lon.size % BLOCK == 0 and ROWS_PER_READ % BLOCK == 0
    assert np.all(np.diff(lon) > 0)
    return lat, lon, z, fill


def etopo_rows(z, fill, start, stop):
    """Rows `start` to `stop` of ETOPO's heights (m), stopping at a fill
    value (the pinned file has none)."""
    import numpy as np

    heights = np.asarray(z[start:stop, :], dtype=np.float64)
    if fill is not None and np.any(heights == float(fill)):
        sys.exit(f"{ETOPO}: fill values in rows {start} to {stop}")
    return heights


def convert_relief(directory):
    import h5py
    import numpy as np

    with h5py.File(directory / ETOPO, "r", rdcc_nbytes=CHUNK_CACHE_BYTES, rdcc_nslots=10007) as h5:
        lat, lon, z, fill = etopo_grid(h5)
        weights = row_weights(lat)
        rows, columns = lat.size // BLOCK, lon.size // BLOCK
        fraction = np.zeros((rows, columns))
        land_height = np.zeros((rows, columns))
        sea_height = np.zeros((rows, columns))
        for start in range(0, lat.size, ROWS_PER_READ):
            stop = min(start + ROWS_PER_READ, lat.size)
            heights = etopo_rows(z, fill, start, stop)
            w = weights[start:stop, None]
            land = heights > 0.0
            # Sums over blocks of BLOCK x BLOCK pixels.
            def blocks(values):
                n = (stop - start) // BLOCK
                return values.reshape(n, BLOCK, columns, BLOCK).sum(axis=(1, 3))

            area = blocks(np.broadcast_to(w, heights.shape))
            land_area = blocks(w * land)
            land_sum = blocks(w * land * heights)
            sea_sum = blocks(w * ~land * heights)
            out = slice(start // BLOCK, stop // BLOCK)
            sea_area = area - land_area
            fraction[out] = land_area / area
            land_height[out] = np.divide(
                land_sum, land_area, out=np.zeros_like(land_sum), where=land_area > 0
            )
            sea_height[out] = np.divide(
                sea_sum, sea_area, out=np.zeros_like(sea_sum), where=sea_area > 0
            )
        block_lat = lat.reshape(rows, BLOCK).mean(axis=1)
        block_lon = lon.reshape(columns, BLOCK).mean(axis=1)
    # A block with land has a land height above 0 m, one with sea a sea
    # height at most 0 m (each a mean of such pixels).
    assert np.all((fraction == 0) | (land_height > 0))
    assert np.all((fraction == 1) | (sea_height <= 0))
    if block_lat[0] < block_lat[-1]:
        block_lat = block_lat[::-1]
        fraction, land_height, sea_height = (a[::-1] for a in (fraction, land_height, sea_height))
    for file, name, unit, values in [
        (LAND_FRACTION_FILE, "land_fraction", "1", fraction),
        (LAND_HEIGHT_FILE, "land_height", "m", land_height),
        (OCEAN_HEIGHT_FILE, "ocean_height", "m", sea_height),
    ]:
        write_kraster(directory / file, name, unit, block_lat, block_lon, [values])


def read_climatology(path, variable):
    """The twelve monthly layers of `variable` (scale factor, offset and
    fill values applied), with its latitudes and longitudes in degrees and
    its units."""
    import h5py
    import numpy as np

    with h5py.File(path, "r") as h5:
        data = h5[variable]
        values = np.asarray(data[:], dtype=np.float64)
        attrs = data.attrs

        def attr(key, default=None):
            if key not in attrs:
                return default
            value = attrs[key]
            if isinstance(value, bytes):
                return value.decode()
            if hasattr(value, "shape") and value.shape:
                return value[0]
            return value

        units = attr("units", "")
        if isinstance(units, bytes):
            units = units.decode()
        missing = [attr(key) for key in ("_FillValue", "missing_value")]
        for m in missing:
            if m is not None:
                if np.any(values == float(m)):
                    sys.exit(f"{path}: {variable} has missing values")
        values = values * float(attr("scale_factor", 1.0)) + float(attr("add_offset", 0.0))
        lat = np.asarray(h5["lat"][:], dtype=np.float64)
        lon = np.asarray(h5["lon"][:], dtype=np.float64)
    if values.shape != (12, lat.size, lon.size):
        sys.exit(f"{path}: {variable} has the shape {values.shape}, not 12 months")
    if not np.all(np.isfinite(values)):
        sys.exit(f"{path}: {variable} has values that are not finite")
    return values, lat, lon, units


def to_canonical(values, lat, lon):
    """Rows north first, longitudes in [-180, 180) from the west."""
    import numpy as np

    if lat[0] < lat[-1]:
        lat = lat[::-1]
        values = values[:, ::-1, :]
    lon = np.where(lon >= 180.0, lon - 360.0, lon)
    order = np.argsort(lon, kind="stable")
    return values[:, :, order], lat, lon[order]


def observations(directory):
    """The temperature (K) and precipitation (m/s), canonical."""
    t, t_lat, t_lon, t_units = read_climatology(directory / TEMPERATURE, "air")
    if t_units in ("degC", "C", "deg C"):
        t = t + 273.15
    elif t_units not in ("degK", "K", "deg K"):
        sys.exit(f"{TEMPERATURE}: unexpected units {t_units!r}")
    p, p_lat, p_lon, p_units = read_climatology(directory / PRECIPITATION, "precip")
    if p_units != "mm/day":
        sys.exit(f"{PRECIPITATION}: unexpected units {p_units!r}")
    return to_canonical(t, t_lat, t_lon), to_canonical(p / MM_DAY_PER_M_S, p_lat, p_lon)


def convert(directory):
    (t, t_lat, t_lon), (p, p_lat, p_lon) = observations(directory)
    write_kraster(directory / TEMPERATURE_FILE, "temperature", "K", t_lat, t_lon, list(t))
    write_kraster(directory / PRECIPITATION_FILE, "precipitation", "m/s", p_lat, p_lon, list(p))
    convert_relief(directory)


def summary(directory):
    """The reference numbers of the report, from the source files."""
    import h5py
    import numpy as np

    with h5py.File(directory / ETOPO, "r", rdcc_nbytes=CHUNK_CACHE_BYTES, rdcc_nslots=10007) as h5:
        lat, lon, z, fill = etopo_grid(h5)
        weights = row_weights(lat)
        land = 0.0
        for start in range(0, lat.size, ROWS_PER_READ):
            heights = etopo_rows(z, fill, start, min(start + ROWS_PER_READ, lat.size))
            land += np.sum(weights[start : start + ROWS_PER_READ] * np.sum(heights > 0, axis=1))
        print(f"etopo_land_fraction = {land / (np.sum(weights) * lon.size):.6f}")

    (t, t_lat, _), (p, p_lat, _) = observations(directory)
    # Global means of the observations themselves: each row weighted by its
    # area between the midway edges (as Raster::pixel_area_sr).
    for name, values, lats, unit, k in [
        ("temperature", t, t_lat, "k", 1.0),
        ("precipitation", p, p_lat, "mm_day", MM_DAY_PER_M_S),
    ]:
        weights = row_weights(lats)
        zonal_rows = values.mean(axis=2)  # months x rows
        annual = zonal_rows.mean(axis=0)
        for period, rows in [("annual", annual), ("january", zonal_rows[0]), ("july", zonal_rows[6])]:
            mean = np.sum(weights * rows) / np.sum(weights)
            print(f"{name}_{period}_all_observed_mean_{unit} = {k * mean:.3f}")
    # Annual zonal means by 5 degree band, from the south, of the
    # observations themselves: each row constant between its edges (midway
    # between the centres, the outer edges at the poles; for GPCP the edges
    # of its 2.5 degree boxes), its area within the band
    # sin(min(north, top)) - sin(max(south, bottom)).
    profiles = [
        (t_lat, t.mean(axis=(0, 2)), 1.0),
        (p_lat, p.mean(axis=(0, 2)), MM_DAY_PER_M_S),
    ]
    for band in range(BANDS):
        lo, hi = np.deg2rad(-90.0 + 5.0 * band), np.deg2rad(-85.0 + 5.0 * band)
        cells = []
        for lats, rows, k in profiles:
            north, south = row_edges(lats)
            overlap = np.sin(np.minimum(north, hi)) - np.sin(np.maximum(south, lo))
            overlap = np.where(overlap > 0.0, overlap, 0.0)
            cells.append(f"{k * np.sum(overlap * rows) / np.sum(overlap):.3f}")
        print(f"zonal = {np.rad2deg(0.5 * (lo + hi)):.1f} {cells[0]} {cells[1]}")


def main():
    if len(sys.argv) not in (2, 3) or sys.argv[1] not in ("download", "convert", "summary"):
        sys.exit(__doc__)
    directory = Path(sys.argv[2]) if len(sys.argv) == 3 else DEFAULT_DIR
    {"download": download, "convert": convert, "summary": summary}[sys.argv[1]](directory)


if __name__ == "__main__":
    main()
