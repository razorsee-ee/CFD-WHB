#!/bin/bash
# Reproduce all sponge tests (serial, niced). Run from $FOAM_RUN/sponge_tests:
#   bash /path/to/docs/audit/sponge_tests/runs.sh [list-file]
# Each line of the list: case-name and make_sponge.py options.
G=$(dirname $(readlink -f $0))/make_sponge.py
LIST=${1:-$(dirname $(readlink -f $0))/cases.txt}
grep -v '^#' $LIST | grep . | xargs -P 2 -L 1 bash -c 'python3 '$G' "$0" "$@" > /dev/null && nice -n 19 ./$0/Allrun' 
