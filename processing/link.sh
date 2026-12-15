#!/bin/bash
# Set the source directory
src="../LHCC35"
i=1

for f in "$src"/*; do
  [ -f "$f" ] || continue

  printf -v name 'patient_c%03d.tif' "$i"
  ln -s "$(realpath "$f")" "$name"

  i=$((i + 1))
done
