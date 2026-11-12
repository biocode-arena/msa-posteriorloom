#!/usr/bin/env bash
set -euo pipefail

tool_dir="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
c++ -O3 -DNDEBUG -std=c++17 -fopenmp -march=native -static-libstdc++ -static-libgcc \
  "$tool_dir/protea.cpp" -o "$tool_dir/protea"
