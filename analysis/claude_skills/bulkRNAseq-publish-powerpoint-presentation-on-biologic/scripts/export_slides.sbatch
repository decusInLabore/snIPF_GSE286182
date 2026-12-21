#!/bin/bash
# export_slides.sbatch - PowerPoint deck -> one JPEG per slide, named 001_slide_1.jpg, 002_slide_2.jpg, ...
# (skill bulkRNAseq-publish-powerpoint-presentation-on-biologic)
#   sbatch --export=ALL,PROJECT=<project>,PPTX=<project>/presentations/<id>.result.summary.pptx[,OUT=...][,WIDTH=1920] export_slides.sbatch
# 1. pptx -> pdf : LibreOffice headless inside the pinned image envs/libreoffice/ (NEMO has no LibreOffice module)
# 2. pdf -> jpeg : PyMuPDF (pinned) in envs/slides_export_venv, run in the house R/python container (the poppler
#                  module on NEMO misses libpoppler.so; the LibreOffice image has no rasteriser and no python)
#SBATCH --job-name=slides_export
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=%x.%j.out
set -euo pipefail
: "${PROJECT:?set PROJECT}"; : "${PPTX:?set PPTX to the deck}"
OUT=${OUT:-$(dirname "$PPTX")/slides}
WIDTH=${WIDTH:-1920}          # px; 16:9 deck -> 1920 x 1080
QUALITY=${QUALITY:-88}
LO_SIF=${LO_SIF:-$PROJECT/envs/libreoffice/gotenberg_9.11.1-libreoffice.sif}
PY_SIF=${PY_SIF:-/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif}
VENV=${VENV:-$PROJECT/envs/slides_export_venv}
PYMUPDF=${PYMUPDF:-pymupdf==1.24.14}
module load Singularity/3.11.3
mkdir -p "$PROJECT/workdir/tmp" "$(dirname "$OUT")"   # a preview OUT may sit in a folder that does not exist yet
WORK=$(mktemp -d "$PROJECT/workdir/tmp/slides_export.XXXXXX")
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK/home"
cp "$PPTX" "$WORK/deck.pptx"

# 1. pptx -> pdf
singularity exec --cleanenv --home "$WORK/home" -B "$WORK" "$LO_SIF" bash -c \
  'S=$(command -v soffice || echo /usr/lib/libreoffice/program/soffice);
   "$S" --headless --norestore --nolockcheck --convert-to pdf --outdir "'"$WORK"'" "'"$WORK"'/deck.pptx"' 2>&1 \
   | grep -v dconf || true
[ -s "$WORK/deck.pdf" ] || { echo "pdf conversion failed"; exit 1; }

# 2. pdf -> jpeg (venv created once, recorded in envs/)
B="-B /nemo -B /camp -B /flask"
if [ ! -x "$VENV/bin/python" ]; then
  singularity exec --cleanenv $B "$PY_SIF" python3 -m venv "$VENV"
  singularity exec --cleanenv $B "$PY_SIF" "$VENV/bin/pip" install --quiet "$PYMUPDF"
  singularity exec --cleanenv $B "$PY_SIF" "$VENV/bin/pip" freeze > "$VENV/../slides_export_venv.lock"
fi
mkdir -p "$WORK/jpg"
singularity exec --cleanenv $B "$PY_SIF" "$VENV/bin/python" - "$WORK/deck.pdf" "$WORK/jpg" "$WIDTH" "$QUALITY" <<'EOF'
import sys, fitz
pdf, out, width, q = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
doc = fitz.open(pdf)
for i, page in enumerate(doc, start=1):
    z = width / page.rect.width
    pix = page.get_pixmap(matrix=fitz.Matrix(z, z), alpha=False)
    pix.save(f"{out}/{i:03d}_slide_{i}.jpg", jpg_quality=q)
print(f"rendered {len(doc)} pages at {width} px width, PyMuPDF {fitz.VersionBind}")
EOF

# 3. replace the output folder as a whole (old one kept as <OUT>.bak_<stamp>), pdf next to the deck
cp "$WORK/deck.pdf" "${PPTX%.pptx}.pdf"
rm -rf "$OUT.new"; cp -r "$WORK/jpg" "$OUT.new"
[ -d "$OUT" ] && mv "$OUT" "$OUT.bak_$(date +%Y%m%d_%H%M%S)"
mv "$OUT.new" "$OUT"
chmod 775 "$OUT"; chmod 664 "$OUT"/*.jpg
echo "exported $(ls "$OUT" | wc -l) slides to $OUT; pdf ${PPTX%.pptx}.pdf"
ls "$OUT" | head -3
