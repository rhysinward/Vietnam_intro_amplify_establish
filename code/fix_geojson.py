#!/usr/bin/env python3
"""
Fix combined_asia_with_all_china.geojson for use with sf::st_read() and Python 3.13.

Issues:
  1) Old-style "crs" property that GDAL/sf rejects
  2) Python 3.13 has stricter JSON parsing that may reject the file

This script uses text-based extraction to avoid the full-file JSON parser,
then validates the output with json.loads().
"""
import re
import json
import os
import sys

input_file = os.path.expanduser(
    "~/vietnam_r0_outputs_v1/csv_exports/combined_asia_with_all_china.geojson"
)
output_vn = os.path.expanduser(
    "~/vietnam_r0_outputs_v1/csv_exports/vietnam_regions.geojson"
)

print(f"Python version: {sys.version}")
print(f"Reading: {input_file}")

with open(input_file, 'r') as f:
    content = f.read()

print(f"File size: {len(content):,} chars")

# ---- Strategy: regex-extract Vietnam features ----
# Each feature starts with { "type": "Feature", "properties": { "location": "..._Vietnam" }
# We find these starts, then brace-match to find the complete feature object.

vietnam_pattern = (
    r'\{\s*"type"\s*:\s*"Feature"\s*,\s*"properties"\s*:\s*\{'
    r'\s*"location"\s*:\s*"[^"]*Vietnam[^"]*"'
)
matches = list(re.finditer(vietnam_pattern, content))
print(f"Found {len(matches)} Vietnam feature starts")

features = []
for match in matches:
    start = match.start()

    # Find the matching closing brace by counting { and }
    depth = 0
    end = start
    for i in range(start, len(content)):
        if content[i] == '{':
            depth += 1
        elif content[i] == '}':
            depth -= 1
            if depth == 0:
                end = i + 1
                break

    feature_str = content[start:end]

    # Parse this individual feature
    try:
        feature = json.loads(feature_str)
        features.append(feature)
        print(f"  Extracted: {feature['properties']}")
    except json.JSONDecodeError as e:
        print(f"  WARNING: Failed to parse feature at pos {start}: {e}")
        # Truncate very long decimals as a fix attempt
        fixed = re.sub(r'(\d+\.\d{6})\d+', r'\1', feature_str)
        try:
            feature = json.loads(fixed)
            features.append(feature)
            print(f"  Fixed and extracted: {feature['properties']}")
        except json.JSONDecodeError as e2:
            print(f"  FAILED even after fix: {e2}")

if len(features) != 3:
    print(f"\nWARNING: Expected 3 Vietnam regions, got {len(features)}")
else:
    print(f"\nAll 3 Vietnam regions extracted successfully")

# Write clean GeoJSON
output_gj = {
    "type": "FeatureCollection",
    "features": features
}

with open(output_vn, 'w') as f:
    json.dump(output_gj, f)

print(f"Saved: {output_vn}")

# Validate
with open(output_vn, 'r') as f:
    validated = json.load(f)
print(f"Validation passed: {len(validated['features'])} features")
