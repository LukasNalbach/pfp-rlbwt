#!/usr/bin/env bash
# tests a package of a release: computes a run-length encoded BWT, and compresses and restores a file
# usage: test-package.sh <directory of the package>
set -eu
bin=$(cd "$1" && pwd)
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
cd "$dir"

# a FASTA file with 20 similar sequences and a text file
awk 'BEGIN {
    srand(1); split("A C G T", symbols, " ")
    for (i = 0; i < 20000; i++) base[i] = symbols[int(rand() * 4) + 1]
    for (s = 1; s <= 20; s++) {
        printf ">sequence%d\n", s
        for (i = 0; i < 20000; i++) {
            printf "%s", (rand() < 0.001 ? symbols[int(rand() * 4) + 1] : base[i])
            if (i % 80 == 79) printf "\n"
        }
    }
}' > genome.fa

"$bin/pfp-rlbwt" -sa genome.fa
[ -s genome.fa.bwt-run-data ]
"$bin/pfp-rlbwt-comp" genome.fa
"$bin/pfp-rlbwt-comp" -d -o restored genome.fa.rlbwt
cmp genome.fa restored
echo "the package works"
