#!/usr/bin/env bash
# render_book.sh - render a Quarto book whose process-map chapter is SHOWN FIRST but RENDERED LAST
# (skill general-nf-metro-dokumentation-skill). Quarto renders book chapters in display order, so the map chapter is
# rendered once more after everything else. Run from the book folder (inside the analysis container).
#   bash render_book.sh [extra quarto args]
set -euo pipefail
MAP=${MAP_CHAPTER:-00_process_map.qmd}
quarto render "$@"                 # pass 1: all chapters in display order
quarto render "$MAP" "$@"          # pass 2: process map last (freeze: false in its header -> always rebuilt)
echo "rendered; process map ($MAP) rebuilt last"
