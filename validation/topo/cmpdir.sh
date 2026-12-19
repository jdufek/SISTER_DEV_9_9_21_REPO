#!/bin/bash
# cmpdir.sh A B -- list output files that differ (links, timing and stdout skipped)
d=""; n=0
for f in "$1"/*; do b=${f##*/}; [ -L "$f" ] && continue; case $b in ELLAPSED_TIME|TEST_POINT|stdout|SURFACE_INFO) continue;; esac
 n=$((n+1)); cmp -s "$f" "$2/$b" || d="$d $b"; done
echo "$1 vs $2: $n files, differ:${d:- none}"
