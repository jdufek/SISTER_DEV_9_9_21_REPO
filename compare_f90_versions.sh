#!/usr/bin/env bash
# compare_f90_versions.sh - compare the copies of the Fortran sources that live in
# a repository's top folder and in its development subfolders, to work out which
# version is the newest and how they differ.
#
# Usage:
#   ./compare_f90_versions.sh [REPO_DIR] [SUBDIR ...]
#
#   REPO_DIR  the repository (default: current dir)
#   SUBDIR    subfolders to compare with the top folder
#             (default: development development_3_12_25)
#
# Example (on talapas):
#   ./compare_f90_versions.sh /path/to/SISTER_DEV_12_1_25_REPO_GIT
#
# Writes everything into ./version_compare_<repo>_<date>/ in the folder you run it
# from (or in $HOME if you run it from inside the repository):
#   report.txt          summary: per-file table, git state, diff sizes
#   diffs/*.diff        full unified diffs, one per pair of differing copies
# Nothing in the repository itself is changed.

set -uo pipefail

REPO="${1:-.}"
shift || true
if [ "$#" -gt 0 ]; then SUBDIRS=("$@"); else SUBDIRS=(development development_3_12_25); fi

[ -d "$REPO" ] || { echo "Not a directory: $REPO" >&2; exit 1; }
REPO="$(cd "$REPO" && pwd)"
OUT="$PWD/version_compare_$(basename "$REPO")_$(date +%Y%m%d_%H%M)"
case "$OUT" in "$REPO"/*) OUT="$HOME/$(basename "$OUT")" ;; esac   # never write inside the repo
mkdir -p "$OUT/diffs"
REPORT="$OUT/report.txt"

# Locations to compare: "." is the top folder.
LOCS=(".")
for d in "${SUBDIRS[@]}"; do
  if [ -d "$REPO/$d" ]; then LOCS+=("$d"); else echo "Note: no subfolder '$d', skipped" >&2; fi
done

# Portable file info: "YYYY-MM-DD HH:MM:SS" modified time and md5.
if stat -c '%y' / >/dev/null 2>&1; then
  mtime() { stat -c '%y' "$1" | cut -c1-19; }                       # GNU (Linux)
else
  mtime() { stat -f '%Sm' -t '%Y-%m-%d %H:%M:%S' "$1"; }            # BSD (macOS)
fi
md5()   { if command -v md5sum >/dev/null; then md5sum "$1" | cut -c1-10; else md5 -q "$1" | cut -c1-10; fi; }

IS_GIT=0
git -C "$REPO" rev-parse --is-inside-work-tree >/dev/null 2>&1 && IS_GIT=1

{
  echo "Fortran version comparison"
  echo "Repository : $REPO"
  echo "Generated  : $(date '+%Y-%m-%d %H:%M:%S') on $(hostname)"
  echo "Locations  : ${LOCS[*]}   (. = top folder)"
  echo

  if [ "$IS_GIT" -eq 1 ]; then
    echo "=== Git state ==="
    echo "Branch: $(git -C "$REPO" branch --show-current 2>/dev/null)"
    echo "Last commits:"
    git -C "$REPO" log --format='  %h  %ad  %s' --date=format:'%Y-%m-%d %H:%M' -8
    echo
    echo "Uncommitted / untracked changes (M = modified, ?? = untracked):"
    git -C "$REPO" status --porcelain | sed 's/^/  /'
    echo
  else
    echo "(not a git repository)"
    echo
  fi

  # Every .f90/.F90 file name found directly in any location.
  NAMES=$(for l in "${LOCS[@]}"; do
            find "$REPO/$l" -maxdepth 1 -type f \( -name '*.f90' -o -name '*.F90' \) -exec basename {} \;
          done | sort -u)

  echo "=== Per-file table (newest copy marked with *) ==="
  echo "Same md5 = identical contents. 'git last commit' is when that path was last committed."
  echo
  for n in $NAMES; do
    echo "--- $n"
    newest=""; newest_t=""
    for l in "${LOCS[@]}"; do
      f="$REPO/$l/$n"; [ -f "$f" ] || continue
      t=$(mtime "$f"); [ -z "$newest_t" ] || [[ "$t" > "$newest_t" ]] && { newest_t="$t"; newest="$l"; }
    done
    for l in "${LOCS[@]}"; do
      f="$REPO/$l/$n"
      if [ ! -f "$f" ]; then printf '    %-22s (missing)\n' "$l"; continue; fi
      mark=" "; [ "$l" = "$newest" ] && mark="*"
      gitinfo=""
      if [ "$IS_GIT" -eq 1 ]; then
        rel="${l#./}/$n"; rel="${rel#./}"; [ "$l" = "." ] && rel="$n"
        last=$(git -C "$REPO" log -1 --format='%ad %h' --date=format:'%Y-%m-%d' -- "$rel" 2>/dev/null)
        st=$(git -C "$REPO" status --porcelain -- "$rel" 2>/dev/null | cut -c1-2)
        gitinfo="git last commit: ${last:-never}${st:+  [status: $st]}"
      fi
      printf '  %s %-22s %s  %6s lines  md5 %s  %s\n' "$mark" "$l" "$(mtime "$f")" \
        "$(wc -l < "$f" | tr -d ' ')" "$(md5 "$f")" "$gitinfo"
    done
  done
  echo

  echo "=== Differences between copies ==="
  echo "+added / -removed lines, going from the first location to the second."
  echo
  for n in $NAMES; do
    for ((i = 0; i < ${#LOCS[@]}; i++)); do
      for ((j = i + 1; j < ${#LOCS[@]}; j++)); do
        a="$REPO/${LOCS[i]}/$n"; b="$REPO/${LOCS[j]}/$n"
        [ -f "$a" ] && [ -f "$b" ] || continue
        if cmp -s "$a" "$b"; then
          printf '  %-28s %-22s vs %-22s identical\n' "$n" "${LOCS[i]}" "${LOCS[j]}"
        else
          tag="${n%.*}__${LOCS[i]//\//_}__vs__${LOCS[j]//\//_}"; tag="${tag//./top}"
          diff -u "$a" "$b" > "$OUT/diffs/$tag.diff"
          plus=$(grep -c '^+[^+]' "$OUT/diffs/$tag.diff"); minus=$(grep -c '^-[^-]' "$OUT/diffs/$tag.diff")
          printf '  %-28s %-22s vs %-22s +%-5s -%-5s diffs/%s.diff\n' "$n" "${LOCS[i]}" "${LOCS[j]}" \
            "$plus" "$minus" "$tag"
        fi
      done
    done
  done
  echo

  echo "=== Other files in the subfolders (not .f90) ==="
  for l in "${LOCS[@]:1}"; do
    echo "  $l/:"
    find "$REPO/$l" -maxdepth 1 -type f ! -name '*.f90' ! -name '*.F90' -exec basename {} \; | sort | sed 's/^/      /'
  done
} > "$REPORT"

cat "$REPORT"
echo
echo "Report and diffs saved in: $OUT"
