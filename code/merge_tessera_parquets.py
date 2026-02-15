import os 
import sys
import re
import pyprojroot
import duckdb
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.compute as pc
import glob
import argparse
import gc
import psutil
from collections import Counter


base_dir = pyprojroot.find_root(pyprojroot.has_dir(".git"))

# load scripts
scripts_path = os.path.join(base_dir,'scripts/')
sys.path.append(scripts_path)

import loadpaths
globals().update(loadpaths.loadpaths())


# ---------------------
# Add argument parser
parser = argparse.ArgumentParser(description='Merge parquet chunks with column alignment and deduplication')
parser.add_argument('--desired_order', nargs='+', required=True, 
                    help='Desired column order (e.g., CELLCODE cube mean valid_px)')
parser.add_argument('--column_types', nargs='+', required=True,
                    help='Column types in order (e.g., VARCHAR BLOB FLOAT[] BIGINT)')
parser.add_argument('--row_group_size', type=int, default=2097152,
                    help='Row group size for output parquet (default: 2097152)')
parser.add_argument('--folder_path', required=True,
                    help='Base folder containing parquet_chunks subdirectory')
parser.add_argument('--output_file', default='merged.parquet',
                    help='Output filename (will be created in folder_path)')

args = parser.parse_args()

# ---------- user paths ----------
folder_path = args.folder_path 
output_file = os.path.join(folder_path, '../', args.output_file)
temp_dedup_file = os.path.join(folder_path, "temp_dedup.parquet")

# Desired column order and types
desired_order = args.desired_order
column_types = args.column_types
ROW_GROUP_SIZE = args.row_group_size

# Validate column count
if len(desired_order) != len(column_types):
    raise ValueError(f"Column count mismatch: {len(desired_order)} columns but {len(column_types)} types")

# Get all parquet files
all_files = glob.glob(os.path.join(folder_path, "*.parquet"))
all_files.sort()

print(f"Found {len(all_files)} parquet files to merge")

# Helper function to print memory usage
def print_memory_usage(stage):
    mem = psutil.Process().memory_info().rss / 1024**3
    print(f"[{stage}] Memory usage: {mem:.2f} GB")

# Helper function to map type strings to PyArrow types
def get_pyarrow_type(type_str):
    type_map = {
        'VARCHAR': pa.string(),
        'STRING': pa.string(),
        'BLOB': pa.binary(),
        'BINARY': pa.binary(),
        'BLOB[]': pa.list_(pa.binary()),
        'FLOAT[]': pa.list_(pa.float32()),
        'FLOAT64[]': pa.list_(pa.float64()),
        'DOUBLE[]': pa.list_(pa.float64()),
        'INT[]': pa.list_(pa.int32()),
        'BIGINT[]': pa.list_(pa.int64()),
        'BIGINT': pa.int64(),
        'INT64': pa.int64(),
        'INT': pa.int32(),
        'INT32': pa.int32(),
        'FLOAT': pa.float32(),
        'FLOAT32': pa.float32(),
        'FLOAT64': pa.float64(),
        'DOUBLE': pa.float64(),
        'BOOL': pa.bool_(),
        'BOOLEAN': pa.bool_(),
    }
    
    if type_str.upper() not in type_map:
        raise ValueError(f"Unknown type: {type_str}. Supported types: {list(type_map.keys())}")
    
    return type_map[type_str.upper()]

# --------------------------
# Step 1: Build schema from arguments
# --------------------------
print("\n=== Step 1: Building schema from arguments ===")

final_fields = []
for col_name, col_type in zip(desired_order, column_types):
    pa_type = get_pyarrow_type(col_type)
    final_fields.append(pa.field(col_name, pa_type))
    print(f"  {col_name}: {pa_type}")

final_schema = pa.schema(final_fields)

# Verify CELLCODE is the first column
if desired_order[0] != 'CELLCODE':
    print(f"Warning: CELLCODE is not the first column. First column is '{desired_order[0]}'")

READ_COLUMNS = [c for c in desired_order if c != "cube"] # ignore cubes for now

print(f"\nFinal schema: {final_schema}")
print_memory_usage("After schema building")

# --------------------------------------------------------------------------------------------------------
# Step 2: Merge files and track CELLCODEs (STREAMING VERSION)
# ----------------------------------------------------------------------------------------------------------------------------------

print("\n=== Step 2: Merging files and tracking CELLCODEs (STREAMING) ===")

BATCH_SIZE = 500

writer = None
cellcode_tracker = Counter()
total_rows_read = 0
empty_files = 0
files_with_all_nulls = 0

for i, f in enumerate(all_files):
    try:
        parquet_file = pq.ParquetFile(f)

        if parquet_file.metadata.num_rows == 0:
            empty_files += 1
            continue

        for rg in range(parquet_file.num_row_groups):
            rowgroup = parquet_file.read_row_group(
                rg,
                columns=READ_COLUMNS,  
                use_threads=False
            )

            for batch in rowgroup.to_batches(max_chunksize=BATCH_SIZE):
                table = pa.Table.from_batches([batch])

                if 'CELLCODE' not in table.schema.names:
                    continue

                cellcodes = table['CELLCODE']
                if pc.sum(pc.is_null(cellcodes)).as_py() == len(table):
                    continue

                cols = []
                for field in final_schema:
                    if field.name in table.schema.names:
                        col = table[field.name]
                        if col.type != field.type:
                            try:
                                col = col.cast(field.type)
                            except:
                                col = pa.array([None] * len(table), type=field.type)
                    else:
                        col = pa.array([None] * len(table), type=field.type)
                    cols.append(col)

                aligned = pa.table(cols, schema=final_schema)

                cellcode_tracker.update(aligned['CELLCODE'].to_pylist())
                total_rows_read += len(aligned)

                if writer is None:
                    writer = pq.ParquetWriter(output_file, final_schema)

                writer.write_table(aligned, row_group_size=ROW_GROUP_SIZE)

                del table, aligned, cols

    except Exception as e:
        print(f"Error processing {os.path.basename(f)}: {e}")

    if (i + 1) % 10 == 0:
        gc.collect()
        print(f"Processed {i+1}/{len(all_files)} files | Rows written: {total_rows_read:,}")
        print_memory_usage(f"After file {i+1}")

if writer:
    writer.close()


# --------------------------
# Step 3: Identify duplicates
# --------------------------
print(f"\n=== Step 3: Identifying duplicate CELLCODEs ===")
print(f"Total rows written: {total_rows_read:,}")
print(f"Analyzing CELLCODE distribution...")

# Count occurrences of each CELLCODE
cellcode_counts = cellcode_tracker
duplicate_cellcodes = {cellcode for cellcode, count in cellcode_counts.items() if count > 1 and cellcode is not None}

print(f"Total unique CELLCODEs: {len(cellcode_counts):,}")
print(f"CELLCODEs with duplicates: {len(duplicate_cellcodes):,}")
print(f"Total duplicate rows to remove: {sum(count - 1 for count in cellcode_counts.values() if count > 1):,}")

# Clear the full tracker to free memory
gc.collect()
print_memory_usage("After CELLCODE analysis")

# Init downstream paramsif len(duplicate_cellcodes) == 0
total_rows_kept = total_rows_read
total_rows_removed = 0

# --------------------------
# Step 4: Stream deduplication
# --------------------------
if len(duplicate_cellcodes) == 0:
    print("\nNo duplicates found! Output file is already deduplicated.")
else:
    print(f"\n=== Step 4: Deduplicating rows with duplicate CELLCODEs ===")
    
    # Track which CELLCODEs we've seen (only for duplicates)
    seen_duplicate_cellcodes = set()
    
    # Read output file in batches and write deduplicated rows
    parquet_file = pq.ParquetFile(output_file)
    temp_writer = pq.ParquetWriter(temp_dedup_file, final_schema)
    
    total_rows_kept = 0
    total_rows_removed = 0
    
    print(f"Processing {parquet_file.num_row_groups} row groups...")
    
    for rg_idx in range(parquet_file.num_row_groups):
        # Read one row group at a time
        table = parquet_file.read_row_group(rg_idx)
        
        cellcodes = table['CELLCODE'].to_pylist()
        keep_mask = []
        
        for cellcode in cellcodes:
            # Always skip null CELLCODEs
            if cellcode is None:
                keep_mask.append(False)
                total_rows_removed += 1
                continue
            
            # If this CELLCODE has no duplicates, always keep it
            if cellcode not in duplicate_cellcodes:
                keep_mask.append(True)
                total_rows_kept += 1
            # If this CELLCODE has duplicates, only keep first occurrence
            elif cellcode not in seen_duplicate_cellcodes:
                keep_mask.append(True)
                seen_duplicate_cellcodes.add(cellcode)
                total_rows_kept += 1
            else:
                keep_mask.append(False)
                total_rows_removed += 1
        
        # Filter and write
        if any(keep_mask):
            filtered_table = table.filter(pa.array(keep_mask))
            temp_writer.write_table(filtered_table, row_group_size=ROW_GROUP_SIZE)
            del filtered_table
        
        del table, cellcodes, keep_mask
        
        # Periodic progress
        if (rg_idx + 1) % 100 == 0:
            gc.collect()
            print(f"  Processed {rg_idx + 1}/{parquet_file.num_row_groups} row groups | Kept: {total_rows_kept:,} | Removed: {total_rows_removed:,}")
            print_memory_usage(f"Row group {rg_idx + 1}")
    
    temp_writer.close()
    del temp_writer, parquet_file
    gc.collect()
    
    print(f"\nDeduplication complete:")
    print(f"  Rows kept: {total_rows_kept:,}")
    print(f"  Rows removed: {total_rows_removed:,}")
    
    # Replace original with deduplicated file
    print(f"Replacing {output_file} with deduplicated version...")
    os.replace(temp_dedup_file, output_file)
    
    print_memory_usage("After deduplication")

# --------------------------
# Final cleanup
# --------------------------
gc.collect()
print_memory_usage("Final")

print("\n=== Processing complete ===")
print(f"Output file: {output_file}")
if len(duplicate_cellcodes) > 0:
    print(f"Final row count: {total_rows_kept:,}")
else:
    print(f"Final row count: {total_rows_read:,}")
print("\n✓ Done!")