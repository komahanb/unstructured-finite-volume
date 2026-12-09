#!/bin/bash
# stage.sh run_dir target_dir [whole|functions] : setup, bodies, time, the log gzipped, the records gzipped, whole or
# only the functions and stress records
src=$1; dst=$2; mode=${3:-whole}; mkdir -p $dst
cp $src/setup.txt $src/rotor_bodies.txt $dst/; [ -f $src/time.txt ] && cp $src/time.txt $dst/
gzip -9 -c $src/log.txt > $dst/log.txt.gz
if [ $mode = whole ]; then gzip -9 -c $src/rotorcraft_dynamics.jsonl > $dst/rotorcraft_dynamics.jsonl.gz
else grep -E '"record":"(functions|stress)"' $src/rotorcraft_dynamics.jsonl | gzip -9 > $dst/rotorcraft_dynamics.functions.jsonl.gz; fi
