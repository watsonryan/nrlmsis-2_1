#!/usr/bin/env bash
## @file reset_ninja_state.sh
# @brief Clear the Ninja log and dependency database in the selected build directory.
# @author Watson
# @details Pass a build directory as the first argument. The default is build/macos-debug.

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="${1:-${ROOT_DIR}/build/macos-debug}"

if [[ ! -d "${BUILD_DIR}" ]]; then
  exit 0
fi

rm -f "${BUILD_DIR}/.ninja_log" "${BUILD_DIR}/.ninja_deps"
