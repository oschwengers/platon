#!/bin/sh

# Conjugation proteins
grep -E "Tra[^ICG]|Trb[A-Z]|Trw[^ABC]|VirB[0-9]" "$1" | cut -f2,3,4,8 | sort | uniq > conjugation.tsv
