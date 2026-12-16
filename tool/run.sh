#!/bin/sh
# Cadenza MSA -- usage: run.sh <in.fasta> <out.afa> [threads]
set -e
DIR=$(cd "$(dirname "$0")" && pwd)

if [ ! -x "$DIR/cadenza" ]; then
  sh "$DIR/build.sh" >&2
fi

exec "$DIR/cadenza" "$@"
