#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "usage: $0 <in.fasta> <out.afa> <threads>" >&2
  exit 2
fi

tool_dir="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
exec "$tool_dir/protea" "$1" "$2" "$3"
