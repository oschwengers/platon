#!/bin/sh

# Replication proteins
# RepH, plasmid rep

# Partitioning proteins
# SopA, KorB, ParM, ParR, plasmid partition

grep -E "RepH|SopA|KorB|ParM|ParR" "$1" | cut -f2,3,4,8 > replication.tmp.tsv
grep -i plasmid "$1" | grep -E -i "rep|partition" | cut -f2,3,4,8 >> replication.tmp.tsv

sort replication.tmp.tsv | uniq > replication.tsv
rm replication.tmp.tsv
