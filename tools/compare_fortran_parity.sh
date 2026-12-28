#!/usr/bin/env bash
## @file compare_fortran_parity.sh
# @brief Build both validation drivers and compare fixtures, seeded inputs and optional weather data.
# @author Watson
# @details Supply the original NRL source directory, then optionally a report path and CelesTrak CSV.

set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: $0 <NRL 2.1 Fortran directory> [report.json [CelesTrak.csv]]" >&2
  exit 2
fi
source_dir="$(cd "$1" && pwd)"
work="$(mktemp -d "${TMPDIR:-/tmp}/msis21-parity.XXXXXXXX")"
trap 'rm -rf "$work"' EXIT
cmp "$source_dir/msis21.parm" "$root/data/msis21.parm"
cp "$source_dir/msis21.parm" "$work/"
(
  cd "$work"
  gfortran -cpp -DDBLE -O0 -o reference \
    "$source_dir"/msis_{constants,utils,init,gfn,tfn,dfn,calc}.F90 "$root/validation/reference.F90"
)
cmake -S "$root" -B "$work/build" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DMSIS21_STRICT_PARITY_CPP=ON -DMSIS21_BUILD_VALIDATION=ON -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
cmake --build "$work/build" --target msis21_compare --parallel 4
python3 -B "$root/validation/test_compare.py" --cpp "$work/build/msis21_compare" --fortran "$work/reference"
python3 -B "$root/validation/compare.py" "$work" "$source_dir" "${2:-$root/build/parity.json}" "${@:3}"
