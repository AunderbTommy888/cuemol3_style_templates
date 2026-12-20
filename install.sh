#!/bin/bash
# Link every <name>/*_style.xml here into CueMol's style folder (~/.cuemol/styles, or
# $CUEMOL_HOME/styles), so CueMol3 loads them at startup. Links, not copies: an edited
# style takes effect at the next start. Run again after adding a template folder.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
dest="${CUEMOL_HOME:-$HOME/.cuemol}/styles"
mkdir -p "$dest"
for f in "$here"/*/*_style.xml; do
  [ -e "$f" ] || continue
  python3 -I -c 'import sys, xml.dom.minidom as m; m.parse(sys.argv[1])' "$f" || { echo "skipped (broken XML): $f" >&2; continue; }
  link="$dest/$(basename "$f")"
  if [ -e "$link" ] && [ ! -L "$link" ]; then echo "skipped (a real file is there): $link" >&2; continue; fi
  ln -sfn "$f" "$link"
  echo "linked $link"
done
echo "Restart CueMol3 to load them."
