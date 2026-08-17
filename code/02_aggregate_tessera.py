"""
Part B / Part C - Step 2: aggregate TESSERA tiles to the EEA 1 km grid.

For each grid cell, mosaics the intersecting TESSERA tiles and returns a mean pixel value per-band (i.e. 128 bands output). Used both for the Part B baseline and the Part C post-treatment step (matched cells only).

Usage:
    python 02_aggregate_tessera.py --grid eea_grids_filtered_nl.gpkg --tiles_dir data/Tessera --year 2021 --out NL_2021.parquet
    python 02_aggregate_tessera.py --grid eea_grids_filtered_nl.gpkg --tiles_dir data/Tessera --year 2025 --cells matched_units_Genetic.csv --out tessera_2025_matched.parquet
"""
import argparse
import os
from contextlib import ExitStack

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio.merge import merge as rio_merge
from pyproj import Transformer
from geotessera import GeoTessera


def aggregate_cell(gt, row, year, tiles_dir, to_4326):
    minx, miny, maxx, maxy = row.geometry.bounds
    bbox_4326 = to_4326.transform(minx, miny) + to_4326.transform(maxx, maxy)

    tiles = gt.registry.load_blocks_for_region(bounds=bbox_4326, year=year)
    if not tiles:
        return None

    paths = [os.path.join(tiles_dir, f"grid_{lon}_{lat}_{year}.tiff") for _, lon, lat in tiles]

    with ExitStack() as stack:
        rasters = [stack.enter_context(rasterio.open(f)) for f in paths]
        to_native = Transformer.from_crs("EPSG:3035", rasters[0].crs, always_xy=True)
        aoi = to_native.transform(minx, miny) + to_native.transform(maxx, maxy)
        mosaic, _ = rio_merge(rasters, bounds=aoi, method="first")

    return {
        "CELLCODE": row.CELLCODE,
        "mean": np.nanmean(mosaic, axis=(1, 2)).astype("float32"),
        "valid_px": int(np.sum(~np.isnan(mosaic[0]))),
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--grid", required=True, help="EEA 1km grid geopackage (Part A output)")
    p.add_argument("--tiles_dir", required=True, help="Directory of downloaded TESSERA GeoTIFFs")
    p.add_argument("--year", type=int, required=True)
    p.add_argument("--cells", help="Optional CSV with eeacellcode column, restricts aggregation to these cells")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    grid = gpd.read_file(args.grid).to_crs(epsg=3035)
    if args.cells:
        keep = pd.read_csv(args.cells)["eeacellcode"]
        grid = grid[grid["CELLCODE"].isin(keep)].reset_index(drop=True)

    gt = GeoTessera()
    to_4326 = Transformer.from_crs("EPSG:3035", "EPSG:4326", always_xy=True)

    rows = []
    for i, row in enumerate(grid.itertuples(index=False), 1):
        try:
            result = aggregate_cell(gt, row, args.year, args.tiles_dir, to_4326)
            if result:
                rows.append(result)
        except Exception as e:
            print(f"Cell {row.CELLCODE} failed: {e}")
        if i % 100 == 0:
            print(f"{i}/{len(grid)} cells processed")

    pd.DataFrame(rows).to_parquet(args.out, engine="pyarrow", compression="zstd")
    print(f"Saved {len(rows)} cells -> {args.out}")


if __name__ == "__main__":
    main()
