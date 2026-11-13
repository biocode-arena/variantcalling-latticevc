#!/usr/bin/env bash
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$DIR/build"

g++ -std=c++20 -O3 -march=native -pthread -Wall -Wextra -Wno-unused-parameter \
    "$DIR/src/main.cpp" \
    -o "$DIR/build/latticevc"
