#!/usr/bin/env python3
"""
Run this first on the server to inspect the NetCDF structure.
Paste the output back to me so I can verify the variable names.

Usage: python3 explore_nc.py
"""
import xarray as xr
import numpy as np

nc_file = "/home/zool2561b/vietnam_r0_outputs_v1/csv_exports/vietnam_r0_environmental_v1.nc"

ds = xr.open_dataset(nc_file)

print("="*60)
print("DATASET OVERVIEW")
print("="*60)
print(ds)

print("\n" + "="*60)
print("DIMENSIONS")
print("="*60)
for dim_name, dim in ds.dims.items():
    print(f"  {dim_name}: {dim}")

print("\n" + "="*60)
print("VARIABLES")
print("="*60)
for var_name, var in ds.data_vars.items():
    print(f"\n  {var_name}:")
    print(f"    Shape: {var.shape}")
    print(f"    Dims:  {var.dims}")
    print(f"    Dtype: {var.dtype}")
    print(f"    Range: {float(var.min()):.4f} to {float(var.max()):.4f}")
    print(f"    Mean:  {float(var.mean()):.4f}")
    print(f"    NaN%:  {float(var.isnull().mean())*100:.1f}%")

print("\n" + "="*60)
print("COORDINATES")
print("="*60)
for coord_name, coord in ds.coords.items():
    vals = coord.values
    print(f"\n  {coord_name}:")
    print(f"    Shape: {vals.shape}")
    print(f"    Type:  {vals.dtype}")
    if np.issubdtype(vals.dtype, np.number):
        print(f"    Range: {vals.min()} to {vals.max()}")
        print(f"    First 5: {vals[:5]}")
        print(f"    Last 5:  {vals[-5:]}")
    else:
        print(f"    First 5: {vals[:5]}")
        print(f"    Last 5:  {vals[-5:]}")

# Check time/week coordinate specifically
print("\n" + "="*60)
print("TIME COORDINATE DETAILS")
print("="*60)
for coord_name in ds.coords:
    if 'time' in coord_name.lower() or 'week' in coord_name.lower() or 'date' in coord_name.lower():
        vals = ds.coords[coord_name].values
        print(f"  {coord_name}: {vals[:10]}...")
        print(f"  Total steps: {len(vals)}")
        if len(vals) > 1:
            diff = vals[1] - vals[0] if np.issubdtype(vals.dtype, np.number) else "N/A"
            print(f"  Step size: {diff}")

ds.close()
