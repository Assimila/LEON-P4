import os 
import sys
import re
import pyprojroot
import rasterio
import pandas as pd
import geopandas as gpd
import argparse
from geotessera import GeoTessera

# Initialize the client
gt = GeoTessera()

parser = argparse.ArgumentParser()
parser.add_argument("--year", type=int, required=True)
parser.add_argument("--country", type=str, required=True)
parser.add_argument("--min_lon", type=float, required=True)
parser.add_argument("--min_lat", type=float, required=True)
parser.add_argument("--max_lon", type=float, required=True)
parser.add_argument("--max_lat", type=float, required=True)
parser.add_argument("--tile_id", type=str, required=True)
args = parser.parse_args()

pd.set_option("display.max_colwidth", None)
pd.set_option('display.max_rows', None)
pd.set_option('display.width', None)

base_dir = pyprojroot.find_root(pyprojroot.has_dir(".git"))

scripts_path = os.path.join(base_dir,'scripts/')
sys.path.append(scripts_path)

import loadpaths
globals().update(loadpaths.loadpaths())

COUNTRY = args.country
YEAR = args.year

output_dir = os.path.join(base_data, 'Tessera', COUNTRY, str(YEAR))
output_dir = os.path.join(output_dir, f"tile_{args.tile_id}")
os.makedirs(output_dir, exist_ok=True)

bbox = (
    args.min_lon,
    args.min_lat,
    args.max_lon,
    args.max_lat
)

tiles_to_fetch = gt.registry.load_blocks_for_region(bounds=bbox, year=args.year)

files = gt.export_embedding_geotiffs(
    tiles_to_fetch=tiles_to_fetch,
    output_dir=output_dir,
    bands=None,  # Export all 128 bands (default)
    compress="lzw"  # Compression method
)
