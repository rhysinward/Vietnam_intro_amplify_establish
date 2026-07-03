#!/usr/bin/env python3

import re
import argparse

def main():
    parser = argparse.ArgumentParser(description="Fix mismatched ntax in a NEXUS taxa block.")
    parser.add_argument("--input", required=True, help="Path to input NEXUS file")
    parser.add_argument("--output", required=True, help="Path to output (fixed) NEXUS file")
    args = parser.parse_args()

    with open(args.input, "r") as f:
        lines = f.readlines()

    # We'll store the corrected lines here
    corrected_lines = []

    in_taxa_block = False
    in_taxlabels = False
    taxlabels_count = 0
    taxa_block_start_index = None
    taxa_block_end_index = None

    # Regex to detect the "dimensions ntax = <number>;" line (case-insensitive)
    # We'll only modify it if it's within the 'Begin taxa; ... End;' region.
    dim_re = re.compile(
        r'^(?P<prefix>\s*dimensions\s+.*ntax\s*=\s*)(?P<val>\d+)(?P<suffix>\s*;.*)$',
        re.IGNORECASE
    )

    # Pass 1: Identify the taxa block, count taxlabels, keep track of lines
    for i, line in enumerate(lines):
        line_lower = line.lower().strip()

        # Detect start of a taxa block
        if line_lower.startswith("begin taxa;"):
            in_taxa_block = True
            taxa_block_start_index = i

        # Detect end of a taxa block
        if in_taxa_block and line_lower.startswith("end;"):
            in_taxa_block = False
            taxa_block_end_index = i

        # If we're in the taxa block, look for Taxlabels
        if in_taxa_block:
            if not in_taxlabels and ("taxlabels" in line_lower):
                # Start reading taxlabels
                in_taxlabels = True
                # The line with 'Taxlabels' might also contain some labels if they are on the same line,
                # but typically it's just 'Taxlabels' alone, then subsequent lines. We'll assume the simpler case.
                continue

            if in_taxlabels:
                # If this line is just a semicolon, it's the end of Taxlabels
                if ";" in line_lower:
                    in_taxlabels = False
                else:
                    # Each non-empty line (within Taxlabels) is presumably one label
                    # Watch out for lines that might be blank or only whitespace
                    if line.strip():
                        taxlabels_count += 1

    if taxlabels_count == 0:
        print("[WARNING] No taxlabels found — either the file doesn't have a Taxlabels block or it's in a non-standard format.")
        # We’ll proceed, but there may be nothing to fix.

    # Pass 2: Rewrite the lines. If we see the 'dimensions ntax=...' line inside the taxa block, fix it.
    in_taxa_block = False
    for i, line in enumerate(lines):
        line_lower = line.lower().strip()

        # Detect start of a taxa block
        if line_lower.startswith("begin taxa;"):
            in_taxa_block = True

        # Detect end of a taxa block
        if in_taxa_block and line_lower.startswith("end;"):
            in_taxa_block = False

        if in_taxa_block:
            # Look for 'dimensions ntax=...;'
            match = dim_re.match(line)
            if match:
                # Build the corrected line
                prefix = match.group("prefix")  # e.g. "  Dimensions NTax="
                suffix = match.group("suffix")  # e.g. ";"
                # Replace the number with our actual count
                corrected_line = f"{prefix}{taxlabels_count}{suffix}\n"
                corrected_lines.append(corrected_line)
                continue

        # Otherwise, keep line as is
        corrected_lines.append(line)

    # Write out the fixed file
    with open(args.output, "w") as out:
        out.writelines(corrected_lines)

    print(f"[INFO] Done. Wrote corrected file to {args.output}. Found {taxlabels_count} taxlabels.")

if __name__ == "__main__":
    main()

