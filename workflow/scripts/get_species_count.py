#!/usr/bin/env python3
"""Automatically detect the number of species folders in DATA_DIR."""

import sys
from pathlib import Path

DATA_DIR = sys.argv[1]

if __name__ == "__main__":
    try:
        data_path = Path(DATA_DIR)
        if not data_path.exists():
            print(f"Error: {DATA_DIR} directory not found")
            sys.exit(1)

        # Count directories in DATA_DIR
        species_dirs = [p for p in data_path.iterdir() if p.is_dir() and not p.name.startswith('.')]

        if not species_dirs:
            print(f"Error: No species directories found in {DATA_DIR}")
            sys.exit(1)

        count = len(species_dirs)
        print(count)
        sys.exit(0)
    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)
