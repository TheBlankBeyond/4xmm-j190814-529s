"""Rebuild the EPIC timing and phase-spectroscopy photon inputs from public archives."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import partial
import gzip
import json
from pathlib import Path

from astropy import constants as const
from astropy import units as u
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
from astropy.io import fits
from astropy.time import Time
import numpy as np

from acquire_inputs import fetch
from reduce_archive import DEC, RA, reduce

MJDREF = 50814.0
SOURCE_VECTOR = SkyCoord(RA * u.deg, DEC * u.deg).cartesian.xyz.value
REFERENCE_OBSERVATION = "0830450101"


def read_orbit(path):
    epochs, states = [], []
    with gzip.open(path, "rt") as source:
        for line in source:
            tag = line[:3].strip()
            if tag == "260":
                epochs.append(float(line.split()[3]))
            elif tag in {"300", "301", "302", "303", "304", "305"}:
                states.append([float(line[3 + 11 * j:14 + 11 * j]) for j in range(6)])
    times = Time("2000-01-01T00:00:00", scale="utc") + np.array(epochs) * u.day
    return times.tt.mjd, np.array(states)


def hermite(query, samples, values, velocities):
    index = np.clip(np.searchsorted(samples, query) - 1, 0, len(samples) - 2)
    step = samples[index + 1] - samples[index]
    s = (query - samples[index]) / step
    h00 = 2 * s ** 3 - 3 * s ** 2 + 1
    h10 = s ** 3 - 2 * s ** 2 + s
    h01 = -2 * s ** 3 + 3 * s ** 2
    h11 = s ** 3 - s ** 2
    return (h00[:, None] * values[index] + (h10 * step)[:, None] * velocities[index]
            + h01[:, None] * values[index + 1] + (h11 * step)[:, None] * velocities[index + 1])


def historical_barycentre(times, orbit):
    """Apply the earlier timing reduction's TT-to-TDB and Earth/spacecraft terms."""
    tt = Time(MJDREF + times / 86400.0, format="mjd", scale="tt")
    orbit_mjd, states = read_orbit(orbit)
    dates = tt.mjd
    if dates.min() < orbit_mjd.min() - 1e-6 or dates.max() > orbit_mjd.max() + 1e-6:
        raise ValueError(f"Orbit does not cover photon times: {orbit.name}")
    spacecraft = hermite(dates, orbit_mjd, states[:, :3], states[:, 3:] * 86400.0)
    grid = Time(np.linspace(dates.min() - 0.01, dates.max() + 0.01, 400), format="mjd", scale="tt")
    earth_position, _ = get_body_barycentric_posvel("earth", grid)
    earth = np.column_stack([np.interp(dates, grid.mjd, c) for c in earth_position.xyz.to_value(u.km)])
    light_speed = const.c.to_value(u.km / u.s)
    einstein = np.interp(dates, grid.mjd, (grid.tdb.mjd - grid.tt.mjd) * 86400.0)
    geocentric = times + earth @ SOURCE_VECTOR / light_speed + einstein
    return geocentric + spacecraft @ SOURCE_VECTOR / light_speed, geocentric


def historical_camera_rows(path, screen):
    """Select the original 20-arcsec source and 50–100-arcsec background regions."""
    camera = path.name[11:13]
    pn = camera == "PN"
    with fits.open(path, memmap=True) as fits_file:
        events = fits_file["EVENTS"].data
        header = fits_file["EVENTS"].header
        ix, iy = (events.columns.names.index(axis) + 1 for axis in ("X", "Y"))
        ra0, dec0 = np.deg2rad(header[f"TCRVL{ix}"]), np.deg2rad(header[f"TCRVL{iy}"])
        ra, dec = np.deg2rad(RA), np.deg2rad(DEC)
        cosc = np.sin(dec0) * np.sin(dec) + np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0)
        xi = np.cos(dec) * np.sin(ra - ra0) / cosc
        eta = (np.cos(dec0) * np.sin(dec) - np.sin(dec0) * np.cos(dec) * np.cos(ra - ra0)) / cosc
        x = header[f"TCRPX{ix}"] + np.rad2deg(xi) / header[f"TCDLT{ix}"]
        y = header[f"TCRPX{iy}"] + np.rad2deg(eta) / header[f"TCDLT{iy}"]
        pixels_to_arcsec = abs(header[f"TCDLT{iy}"]) * 3600
        radius = np.hypot(events["X"] - x, events["Y"] - y) * pixels_to_arcsec
        flags = events["FLAG"]
        pattern = events["PATTERN"]
        time = events["TIME"].astype(float)
        pi = events["PI"].astype(float)
        if pn:
            good = (pattern <= 4) & (flags == 0)
            flare_filter = (pi < 12000) & ((flags & 0xcfa0000) == 0)
        else:
            good = (pattern <= 12) & ((flags & 0x766ba000) == 0)
            flare_filter = (flags & 0x766ba000) == 0
        if screen:
            high_energy = (pi > 10000) & (pattern == 0) & flare_filter
            edges = np.arange(time.min(), time.max() + 100, 100.0)
            rates = np.histogram(time[high_energy], edges)[0] / 100.0
            usable = rates <= (0.4 if pn else 0.35)
            bins = np.clip(((time - edges[0]) // 100).astype(int), 0, len(usable) - 1)
            good &= usable[bins]
        good &= (pi >= 300) & (pi < 10000)
        source = good & (radius < 20.0)
        background = good & (radius >= 50) & (radius < 100)
        rows = []
        for selection, is_background in ((source, False), (background, True)):
            count = int(selection.sum())
            rows.append((time[selection], pi[selection], np.full(count, camera),
                         radius[selection], np.full(count, is_background, dtype=bool)))
    return rows


def historical_extract(paths, orbit, screen):
    rows = [row for path in paths for row in historical_camera_rows(path, screen)]
    data = dict(zip(("t", "pi", "cam", "r", "bg"), map(np.concatenate, zip(*rows))))
    data["t_bary"], data["t_geo"] = historical_barycentre(data["t"], orbit)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    raw = args.work / "raw"
    unpacked = args.work / "unpacked"
    reduced = args.work / "reduced"
    historical = args.work / "historical_inputs" / "xmm"
    for directory in (raw, unpacked, reduced, historical):
        directory.mkdir(parents=True, exist_ok=True)
    records = json.loads(args.manifest.read_text(encoding="utf-8"))
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        for filename in executor.map(partial(fetch, raw=raw, unpacked=unpacked), records):
            print(f"Verified {filename}", flush=True)
    files = [record["file"] for record in records]
    for observation in ("0085200301", "0085200401", "0085200501", REFERENCE_OBSERVATION):
        orbits = [raw / name for name in files if f"_{observation}_" in name and name.endswith("ROS.ASC.gz")]
        events = sorted(unpacked / (name.removesuffix(".FTZ") + ".fits") for name in files
                        if name.startswith(f"P{observation}") and name.endswith("IEVLI0000.FTZ"))
        if len(orbits) != 1 or len(events) != 3:
            raise ValueError(f"Expected one orbit and three cameras for observation {observation}")
        for screen in (True, False) if observation != REFERENCE_OBSERVATION else (True,):
            label = "screened" if screen else "unscreened"
            path = historical / f"photons_{observation}_{label}.npz"
            np.savez_compressed(path, **historical_extract(events, orbits[0], screen))
            print(f"Rebuilt historical input {path.name}", flush=True)
        if observation == REFERENCE_OBSERVATION:
            for event_file in events:
                reduce(event_file, raw, reduced)
                print(f"Rebuilt reference input {event_file.name}.npz", flush=True)


if __name__ == "__main__":
    main()
