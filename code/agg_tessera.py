import os
import sys
import geopandas as gpd

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import argparse

from dask.distributed import Client, LocalCluster, as_completed
import rasterio
from rasterio.merge import merge as rio_merge
import pandas as pd
from pyproj import Transformer
import zlib
from contextlib import ExitStack
import gc

import pyprojroot
base_dir = pyprojroot.find_root(pyprojroot.has_dir(".git"))
scripts_path = os.path.join(base_dir, "scripts/")
sys.path.append(scripts_path)

import loadpaths
globals().update(loadpaths.loadpaths())

import psutil

def check_memory():
    """Monitor system memory usage"""
    mem = psutil.virtual_memory()
    used_gb = (mem.total - mem.available) / (1024**3)
    total_gb = mem.total / (1024**3)
    percent = mem.percent
    print(f"  [Memory: {used_gb:.1f}/{total_gb:.1f} GB ({percent:.1f}%)]")
    return used_gb


from geotessera import GeoTessera

# Loads arguments
parser = argparse.ArgumentParser()
parser.add_argument("--year", type=int, required=True)
parser.add_argument("--tile_id", type=int, required=True)
args = parser.parse_args()

COUNTRY = 'NL'
YEAR = args.year
TILE_ID = int(args.tile_id)

print(f"Loading GRID {TILE_ID} details")

output_dir = os.path.join(base_data, 'Tessera', COUNTRY, str(YEAR), 'EEA_1km')
output_file = os.path.join(output_dir, f"grid_{args.tile_id}.parquet")
os.makedirs(output_dir, exist_ok=True)

# load tile info, extract bbox data and break exec if file already exists
slurm_grid = gpd.read_file(os.path.join(data_folder,'nl_slurm_arrays.shp'))
row_grid = slurm_grid[slurm_grid['grid_id'] == TILE_ID]
grid_min_lon, grid_min_lat, grid_max_lon, grid_max_lat = row_grid.geometry.bounds.iloc[0]

# If output file already exists, break execution
if os.path.exists(output_file):
    print(f"GRID {TILE_ID} already processed. Closing")
    sys.exit(0)

def main():
    gt = GeoTessera(registry_path="/home/biol0325/.cache/geotessera/registry.parquet")

    # n_workers = 10

    # mem_str = os.getenv("SLURM_MEM_PER_NODE", "0")
    # # Remove any 'GB' or 'MB' suffix and convert
    # mem_mb = int(''.join(filter(str.isdigit, mem_str))) if  mem_str else 0

    # if mem_mb > 0:
    #     mem_gb = mem_mb / 1024
    #     # Leave 15% for OS + overhead, use 80% for workers (5% buffer)
    #     per_worker = int(mem_gb * 0.70 / n_workers)
    #     memory_limit = f"{per_worker}GB"
    # else:
    #     memory_limit = "5GB"  # safer default for geospatial

    # cluster = LocalCluster(
    #     n_workers=n_workers,
    #     threads_per_worker=2,  # Consider 2 threads for I/O overlap
    #     memory_limit=memory_limit,
            
    #     # Use SLURM temp directory
    #     local_directory=os.environ.get("SLURM_TMPDIR", "/tmp"),
        
    #     dashboard_address=None,
    
    #     # Increase timeout
    #     timeout='300s'
    # )
    # client = Client(cluster)

    grids_pth = os.path.join(
        base_data,
        "eea_v_3035_1_km_eea-ref-grid-europe_p_2011_v01_r00/Netherlands/nl_1km.shp",
    )

    tessera_path = os.path.join(base_data, "Tessera", COUNTRY, str(YEAR))
    
    # Load portion of EEA_grids for processing
    bbox_3035 = (
        grid_min_lon,
        grid_min_lat,
        grid_max_lon,
        grid_max_lat
    )

    # load chunk
    nl_grid = gpd.read_file(
        grids_pth,
        bbox=bbox_3035,
        engine="pyogrio", 
        use_arrow=True
    )

    to4326 = Transformer.from_crs("EPSG:3035", "EPSG:4326", always_xy=True)

    def pack_cube(arr):
        return zlib.compress(arr.astype("float32").tobytes())

    def _process_one_grid(ROW) -> dict | None:
        # direct field access
        CELLCODE = ROW.CELLCODE
        min_lon, min_lat, max_lon, max_lat = ROW.geometry.bounds
        bbox = (min_lon, min_lat, max_lon, max_lat)

        # reproject AOI to 4326 for registry lookup
        minx, miny = to4326.transform(bbox[0], bbox[1])
        maxx, maxy = to4326.transform(bbox[2], bbox[3])
        bbox_4326 = (minx, miny, maxx, maxy)


        tiles_to_fetch = gt.registry.load_blocks_for_region(bounds=bbox_4326, year=YEAR)
        if not tiles_to_fetch:
            return {
                "CELLCODE": CELLCODE,
                "cube": None,
                "mean": None,
                "valid_px": None
                }

        tiles_path = [
            os.path.join(tessera_path, f"grid_{lon}_{lat}_{YEAR}.tiff")
            for _, lon, lat in tiles_to_fetch
        ]

        with ExitStack() as stack:
            rasters = [stack.enter_context(rasterio.open(f)) for f in tiles_path]
            r0 = rasters[0]

            # transformer CRS
            toUTM = Transformer.from_crs("EPSG:3035", r0.crs, always_xy=True)

            minx, miny = toUTM.transform(bbox[0], bbox[1])
            maxx, maxy = toUTM.transform(bbox[2], bbox[3])
            aoi_UTM = (minx, miny, maxx, maxy)

            # merge or window read
            mosaic, _ = rio_merge(rasters, bounds=aoi_UTM, method="first")

            result = {
                "CELLCODE": CELLCODE,
                "cube": pack_cube(mosaic),
                "mean": np.nanmean(mosaic, axis=(1,2)).astype("float32"),
                "valid_px": int(np.sum(~np.isnan(mosaic[0])))
            }

            if mosaic is not None:
                del mosaic
            gc.collect()
            return result

    # ---------------------------
    # Results
    # ---------------------------

    print(f"Processing {len(nl_grid)} grids sequentially...")
    results = []
    failed_count = 0

    for i, row in enumerate(nl_grid.itertuples(index=False), 1):
        try:
            result = _process_one_grid(row)
            if result is not None:
                results.append(result)
        except Exception as e:
            print(f"Grid {row.CELLCODE} failed: {e}")
            failed_count += 1
        
        # Progress and memory check
        if i % 100 == 0:
            print(f"Progress: {i}/{len(nl_grid)} - Valid: {len(results)}, Failed: {failed_count}")
            check_memory()
            gc.collect()

    print(f"✓ Finished. Valid: {len(results)}, Failed: {failed_count}")

    # ----------------------------
    # Store as dataframe
    # ----------------------------
    df = pd.DataFrame([r for r in results if r is not None])

    df.to_parquet(
        output_file,
        engine="pyarrow",
        compression="zstd",
        row_group_size=128
    )

    print("Done.")
    print(f"Saved dataset: {output_file}")


if __name__ == "__main__":
    main()


# ------------ 
# Backyard
# ------------ 

# # ----------------------------
# # Parallel batch processing
# # ----------------------------

# BATCH_SIZE = 50
# results = []
# total_grids = len(nl_grid)

# print(f"Processing {total_grids} grids in batches of {BATCH_SIZE}...")

# for batch_start in range(0, total_grids, BATCH_SIZE):
#     batch_end = min(batch_start + BATCH_SIZE, total_grids)
#     batch = nl_grid.iloc[batch_start:batch_end]
    
#     print(f"Batch {batch_start//BATCH_SIZE + 1}/{(total_grids + BATCH_SIZE - 1)//BATCH_SIZE}: "
#         f"Processing grids {batch_start} to {batch_end-1}")
    
#     # Submit all tasks in this batch
#     futures = [
#         client.submit(_process_one_grid, row, pure=False) 
#         for row in batch.itertuples(index=False)
#     ]
    
#     # Wait for all tasks in batch to complete
#     batch_results = client.gather(futures)
    
#     # Collect non-None results
#     results.extend([r for r in batch_results if r is not None])
    
#     # Clean up to free memory
#     del futures, batch_results, batch
#     gc.collect()
    
#     print(f"  → Completed. Total results so far: {len(results)}")

# print(f"Finished processing. Total valid results: {len(results)}")