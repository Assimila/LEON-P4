"""
Turn the Pilot 4 species prediction tables into GeoParquet.

Each parquet file under
/mnt/d/P4/D2.5_Output_Experimental_Dataset-V2.1-P4_data/predictions
is converted to GeoParquet by joining to the geometries 
in eea_grids_filtered_nl.gpkg.

Output files keep the source names and are written to
/mnt/d/P4/data/predictions/.

Requires the LEON-P4-STAC conda environment.
"""

import sys
from pathlib import Path

import geopandas as gpd
import pandas as pd

ROOT = Path("/mnt/d/P4")
SRC_DIR = ROOT / "D2.5_Output_Experimental_Dataset-V2.1-P4_data"
PREDICTIONS_DIR = SRC_DIR / "predictions"
GRID_PATH = SRC_DIR / "eea_grids_filtered_nl.gpkg"
DST_DIR = ROOT / "data" / "predictions"


def load_grid() -> gpd.GeoDataFrame:
    """Return one row per grid cell.

    Columns are:
    - `CELLCODE` (str)
    - `geometry` (Polygon, the active geometry column).
    
    The index is an unnamed `RangeIndex` starting at 0.
    """
    grid = gpd.read_file(GRID_PATH, columns=["CELLCODE"])
    if grid["CELLCODE"].duplicated().any():
        print(
            f"{GRID_PATH.name} has duplicate CELLCODE values",
            file=sys.stderr,
            flush=True,
        )
        raise SystemExit(1)
    return grid[["CELLCODE", "geometry"]]


def convert_one(src: Path, grid: gpd.GeoDataFrame) -> None:
    """Join one prediction table to the grid and write to GeoParquet.

    The file written to `DST_DIR / src.name`.

    The join is a left join of `eeacellcode` (src column) to `CELLCODE` (grid
    column), so every source row is kept. The script stops if any source cell
    has no polygon.

    Arguments:
        src: Path to a single non-geo parquet file.
        grid: Defines the geospatial grid cells.
    """
    dst = DST_DIR / src.name
    frame = pd.read_parquet(src)
    if frame["eeacellcode"].duplicated().any():
        print(
            f"{src.name} has duplicate eeacellcode values",
            file=sys.stderr,
            flush=True,
        )
        raise SystemExit(1)

    joined = frame.merge(
        grid,
        left_on="eeacellcode",
        right_on="CELLCODE",
        how="left",
        validate="one_to_one",
    )
    missing = joined["geometry"].isna()
    if missing.any():
        print(
            f"{src.name}: {int(missing.sum())} rows have no grid cell",
            file=sys.stderr,
            flush=True,
        )
        raise SystemExit(1)

    joined = joined.drop(columns=["CELLCODE"])
    gdf = gpd.GeoDataFrame(joined, geometry="geometry", crs=grid.crs)

    # Write aside, then rename, so a failed write cannot leave a corrupt file at dst.
    partial = dst.with_name(dst.name + ".partial")
    gdf.to_parquet(partial, index=False)
    partial.replace(dst)


def main() -> None:
    sources = sorted(PREDICTIONS_DIR.glob("*.parquet"))
    if not sources:
        print(f"No parquet files in {PREDICTIONS_DIR}", file=sys.stderr, flush=True)
        raise SystemExit(1)

    DST_DIR.mkdir(parents=True, exist_ok=True)
    grid = load_grid()

    n = len(sources)
    for i, src in enumerate(sources, start=1):
        print(f"[{i}/{n}]", flush=True)
        convert_one(src, grid)


if __name__ == "__main__":
    main()
