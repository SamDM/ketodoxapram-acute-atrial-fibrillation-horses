#!/usr/bin/env bash
set -euo pipefail

# HTML outputs
rm -f ./*.html

# knitr figure and cache dirs
rm -rf ./*_files
rm -rf ./*_cache

# output data
rm -rf ./output_data
