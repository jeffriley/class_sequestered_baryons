#!/bin/bash
# Reproduce all CLASS runs from Riley 2026 Sequestered Baryons paper
# Run from the sequestered_baryons directory.

set -e

mkdir -p ./output

for ini in ./ini/*.ini; do
	    echo "=== Running $ini ==="
	        ../class "$ini"
	done

	echo "All runs complete. Outputs in ./output/"

