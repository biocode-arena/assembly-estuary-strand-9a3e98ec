#!/bin/sh
set -eu
if [ "$#" -ne 3 ]; then
    echo 'usage: run.sh <manifest.tsv> <out.fa> <threads>' >&2
    exit 2
fi
root=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$root/estuary" ]; then
    echo 'Build Estuary Strand with build.sh before running it.' >&2
    exit 2
fi
exec "$root/estuary" "$@"
