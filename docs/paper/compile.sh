#!/bin/sh
set -e
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
cd "$DIR"
if ! command -v tectonic >/dev/null 2>&1; then
  echo "tectonic not on PATH; install from https://tectonic-typesetting.github.io/" >&2
  exit 1
fi
exec tectonic release_time_bounds.tex
