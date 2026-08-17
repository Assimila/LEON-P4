"""
Part B / Part C - Step 1: download TESSERA embedding tiles.

Usage:
    python 01_download_tessera.py --year 2021 --bbox 3.31 50.74 7.22 53.63
    python 01_download_tessera.py --year 2025 --cells matched_units_Genetic.csv --grid eea_grids_filtered_nl.gpkg
"""
import argparse
import os
import pandas as pd
import geopandas as gpd
from geotessera import GeoTessera

OUT_DIR = "data/Tessera"  # folder location for the raw TESSERA files 

def bbox_from_cells(grid_path, cells_csv):
    """Bounding box (EPSG:4326) covering a list of EEA cell codes."""
    grid = gpd.read_file(grid_path).to_crs(4326)
    cells = pd.read_csv(cells_csv)["eeacellcode"]
    return tuple(grid[grid["CELLCODE"].isin(cells)].total_bounds)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--year", type=int, required=True)
    p.add_argument("--bbox", type=float, nargs=4, metavar=("MIN_LON", "MIN_LAT", "MAX_LON", "MAX_LAT"))
    p.add_argument("--cells", help="CSV with an eeacellcode column, e.g. matched_units_Genetic.csv")
    p.add_argument("--grid", help="EEA grid geopackage (from Part A); required with --cells")
    args = p.parse_args()

    if not args.bbox and not (args.cells and args.grid):
        p.error("provide either --bbox, or --cells together with --grid")

    bbox = tuple(args.bbox) if args.bbox else bbox_from_cells(args.grid, args.cells)

    gt = GeoTessera()
    tiles = gt.registry.load_blocks_for_region(bounds=bbox, year=args.year)

    os.makedirs(OUT_DIR, exist_ok=True)
    files = gt.export_embedding_geotiffs(
        tiles_to_fetch=tiles, output_dir=OUT_DIR, bands=None, compress="lzw"
    )
    print(f"Downloaded {len(files)} tile(s) for {args.year} -> {OUT_DIR}")


if __name__ == "__main__":
    main()
