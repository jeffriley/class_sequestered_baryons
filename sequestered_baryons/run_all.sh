#!/bin/bash
# Reproduce all CLASS runs from Riley 2026 (Paper 2)
# Run from the CLASS root directory after `make`.

set -e

mkdir -p ./output

for ini in ./ini/*.ini; do
	    echo "=== Running $ini ==="
	        ../class "$ini"
	done

	echo "All runs complete. Outputs in ./output/"

