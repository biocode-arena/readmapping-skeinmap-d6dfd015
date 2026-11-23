#!/usr/bin/env bash
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$DIR/bin"

ARCH_FLAGS=""
if [ -r /proc/cpuinfo ] && grep -qw avx2 /proc/cpuinfo && grep -qw bmi2 /proc/cpuinfo && grep -qw popcnt /proc/cpuinfo; then
    ARCH_FLAGS="-mavx2 -mbmi -mbmi2 -mpopcnt -mfma"
fi

g++ -O3 -std=c++20 $ARCH_FLAGS -pthread -Wall -Wextra -Wno-unused-parameter \
    "$DIR/src/main.cpp" -o "$DIR/bin/skeinmap"
