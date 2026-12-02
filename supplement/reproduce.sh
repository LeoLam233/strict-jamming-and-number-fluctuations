#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 verify_stresses.py
D=$(mktemp -d)
trap 'rm -rf "$D"' EXIT HUP INT TERM
${CXX:-c++} -O3 -std=c++17 mixed_stack_triples.cpp -o "$D/verify_triples"
"$D/verify_triples"
