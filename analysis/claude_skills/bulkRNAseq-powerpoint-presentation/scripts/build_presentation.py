#!/usr/bin/env python3
"""build_presentation.py - result-summary PowerPoint deck from a YAML spec (skill bulkRNAseq-powerpoint-presentation).

    python build_presentation.py <spec.yaml> [--out <deck.pptx>]

The spec names the design template (.potx or .pptx), the project metadata JSON (cover slide), the figures and tables
already present in the rendered report folders (html_local/...), and one entry per slide. No analysis is run here.

What the script guarantees
  * every element is editable: text in placeholders or text boxes, tables as native PowerPoint tables, figures as
    separate pictures (an SVG figure is embedded as SVG with a PNG fallback, so PowerPoint can 'Convert to Shape');
    no slide is a flattened image;
  * figures are downsized to the size they are shown at (default 150 dpi) and re-encoded (palette PNG when it is
    smaller and the figure has few colours, else optimised PNG; JPEG only for photograph-like images);
  * the template's sample slides and every unused layout are dropped, so their media leave the file;
  * every number listed under `checks:` is read back from its source table and must match before the deck is written.
Exit code 1 when a check fails or the editability audit finds a problem.
"""
import argparse, copy, io, json, re, sys, zipfile
from pathlib import Path

import pandas as pd
import yaml
from PIL import Image
from lxml import etree
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE_TYPE, PP_PLACEHOLDER
from pptx.enum.text import MSO_ANCHOR
from pptx.opc.constants import RELATIONSHIP_TYPE as RT
from pptx.opc.package import Part
from pptx.util import Inches, Pt

TEXT_RGB = RGBColor(0x1A, 0x1A, 0x1A)
SVG_EXT_URI = "{96DAC541-7B7A-43D3-8B79-37D633B846F1}"
NS_ASVG = "http://schemas.microsoft.com/office/drawing/2016/SVG/main"
NS_R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
NS_A = "http://schemas.openxmlformats.org/drawingml/2006/main"


# --------------------------------------------------------------------------------------------------- template
def potx_to_pptx(src: Path, dst: Path) -> Path:
    """A .potx differs from a .pptx only in the main content type; rewrite it so python-pptx opens it."""
    if src.suffix.lower() == ".pptx":
        dst.write_bytes(src.read_bytes()); return dst
    with zipfile.ZipFile(src) as zin, zipfile.ZipFile(dst, "w", zipfile.ZIP_DEFLATED) as zout:
        for it in zin.infolist():
            data = zin.read(it.filename)
            if it.filename == "[Content_Types].xml":
                data = data.replace(b"presentationml.template.main+xml", b"presentationml.presentation.main+xml")
            zout.writestr(it, data)
    return dst


def drop_all_slides(prs):
    lst = prs.slides._sldIdLst
    for sld in list(lst):
        prs.part.drop_rel(sld.rId); lst.remove(sld)


def layout_by_name(prs, name):
    for lay in prs.slide_layouts:
        if lay.name == name:
            return lay
    raise SystemExit(f"layout '{name}' not in template; available: {[l.name for l in prs.slide_layouts]}")


def drop_unused_layouts(prs, used):
    for master in prs.slide_masters:
        for lay in list(master.slide_layouts):
            if lay.name not in used:
                master.slide_layouts.remove(lay)


# --------------------------------------------------------------------------------------------------- text helpers
MD_BOLD = re.compile(r"\*\*(.+?)\*\*")


def add_runs(par, text, size=None, bold=None, color=TEXT_RGB, italic=None):
    """Write `text` into paragraph `par`; **x** marks bold spans."""
    pos = 0
    for m in list(MD_BOLD.finditer(text)) + [None]:
        seg_end = m.start() if m else len(text)
        for seg, b in ((text[pos:seg_end], bold), ((m.group(1) if m else ""), True)):
            if not seg:
                continue
            r = par.add_run(); r.text = seg
            if size: r.font.size = Pt(size)
            if b is not None: r.font.bold = b
            if italic is not None: r.font.italic = italic
            if color is not None: r.font.color.rgb = color
        if m: pos = m.end()


def set_bullet(par, level=0):
    pPr = par._p.get_or_add_pPr()
    for tag in ("buNone", "buChar", "buAutoNum"):
        for e in pPr.findall("{%s}%s" % (NS_A, tag)):
            pPr.remove(e)
    pPr.set("marL", str(int(Inches(0.25 + 0.25 * level)))); pPr.set("indent", str(int(-Inches(0.2))))
    bu = etree.SubElement(pPr, "{%s}buChar" % NS_A); bu.set("char", "•")


def set_no_bullet(par):
    pPr = par._p.get_or_add_pPr()
    for tag in ("buChar", "buAutoNum"):
        for e in pPr.findall("{%s}%s" % (NS_A, tag)):
            pPr.remove(e)
    if pPr.find("{%s}buNone" % NS_A) is None:
        etree.SubElement(pPr, "{%s}buNone" % NS_A)
    pPr.set("marL", "0"); pPr.set("indent", "0")


def fill_frame(tf, items, size=14, space_after=6, bullet=False, color=TEXT_RGB):
    """items: str or {text, level, bold, size, bullet}. Keeps the template font; wrap on."""
    tf.word_wrap = True
    first = True
    for it in items:
        it = {"text": it} if isinstance(it, str) else it
        par = tf.paragraphs[0] if first else tf.add_paragraph(); first = False
        par.level = it.get("level", 0)
        add_runs(par, it["text"], size=it.get("size", size), bold=it.get("bold"), color=color)
        par.space_after = Pt(it.get("space_after", space_after))
        if it.get("bullet", bullet):
            set_bullet(par, it.get("level", 0))
        else:
            set_no_bullet(par)


def textbox(slide, box, items, size=14, bullet=False, anchor="top", name=None):
    l, t, w, h = (Inches(v) for v in box)
    tb = slide.shapes.add_textbox(l, t, w, h)
    if name: tb.name = name
    tf = tb.text_frame
    tf.vertical_anchor = {"top": MSO_ANCHOR.TOP, "middle": MSO_ANCHOR.MIDDLE, "bottom": MSO_ANCHOR.BOTTOM}[anchor]
    for side in ("margin_left", "margin_right"): setattr(tf, side, Inches(0.05))
    fill_frame(tf, items, size=size, bullet=bullet)
    return tb


# --------------------------------------------------------------------------------------------------- figures
def downsize(src: Path, box_w_in, box_h_in, dpi, work: Path):
    """Re-encode `src` at the pixel size it is shown at (fit into the box at `dpi`)."""
    im = Image.open(src); im.load()
    ar = im.width / im.height
    w_in, h_in = (box_w_in, box_w_in / ar) if box_w_in / ar <= box_h_in else (box_h_in * ar, box_h_in)
    tw, th = max(1, round(w_in * dpi)), max(1, round(h_in * dpi))
    if tw < im.width:
        im = im.resize((tw, th), Image.LANCZOS)
    if im.mode in ("RGBA", "LA", "P"):
        rgba = im.convert("RGBA"); bg = Image.new("RGB", im.size, "white"); bg.paste(rgba, mask=rgba.split()[-1]); im = bg
    else:
        im = im.convert("RGB")
    colours = im.getcolors(maxcolors=1 << 16)
    n_col = len(colours) if colours else 1 << 16
    cands = {}
    b = io.BytesIO(); im.save(b, "PNG", optimize=True); cands["png"] = b.getvalue()
    if n_col <= 4096:          # plots: few colours (+ anti-aliasing) -> palette PNG is visually loss-free
        q = im.quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
        b = io.BytesIO(); q.save(b, "PNG", optimize=True); cands["q.png"] = b.getvalue()
    if n_col >= 1 << 16:       # photograph-like
        b = io.BytesIO(); im.save(b, "JPEG", quality=85, optimize=True, progressive=True); cands["jpg"] = b.getvalue()
    ext = min(cands, key=lambda k: len(cands[k]))
    out = work / f"{src.stem}.{'png' if ext == 'q.png' else ext}"
    out.write_bytes(cands[ext])
    return out, w_in, h_in, src.stat().st_size, len(cands[ext])


def add_svg(slide, pic, svg_path: Path):
    """Attach an SVG to a picture (the PNG stays as fallback for viewers without SVG support)."""
    pkg = slide.part.package
    part = Part(pkg.next_partname("/ppt/media/image%d.svg"), "image/svg+xml", pkg, svg_path.read_bytes())
    rid = slide.part.relate_to(part, RT.IMAGE)
    blip = pic._element.find(".//{%s}blip" % NS_A)
    ext_lst = etree.SubElement(blip, "{%s}extLst" % NS_A)
    ext = etree.SubElement(ext_lst, "{%s}ext" % NS_A); ext.set("uri", SVG_EXT_URI)
    s = etree.SubElement(ext, "{%s}svgBlip" % NS_ASVG, nsmap={"asvg": NS_ASVG}); s.set("{%s}embed" % NS_R, rid)


def picture(slide, spec, box, ctx):
    src = ctx.path(spec["file"])
    l, t, w, h = box
    cap = spec.get("caption")
    cap_h = spec.get("caption_height", (0.5 if len(cap) < 200 else 0.75)) if cap else 0.0
    img, w_in, h_in, before, after = downsize(src, w, h - cap_h, ctx.dpi, ctx.work)
    ctx.sizes.append((src.name, before, after))
    x = l + (w - w_in) / 2 if spec.get("align", "center") == "center" else l
    pic = slide.shapes.add_picture(str(img), Inches(x), Inches(t), Inches(w_in), Inches(h_in))
    pic.name = f"Figure {src.stem}"
    if spec.get("svg"):
        add_svg(slide, pic, ctx.path(spec["svg"]))
    if cap:
        textbox(slide, (l, t + h_in + 0.04, w, cap_h), [cap], size=spec.get("caption_size", 10), name="Caption")
    return pic


# --------------------------------------------------------------------------------------------------- tables
def read_table(ctx, spec):
    f = ctx.path(spec["file"])
    d = pd.read_excel(f, sheet_name=spec.get("sheet", 0)) if f.suffix in (".xlsx", ".xls") else pd.read_csv(f, sep="\t" if f.suffix in (".tsv", ".txt") else ",")
    for c in d.columns:
        if d[c].dtype == object:
            d[c] = d[c].astype(str).str.replace(r"<[^>]+>", "", regex=True)
    if spec.get("query"): d = d.query(spec["query"], engine="python")
    if spec.get("columns"): d = d[list(spec["columns"])]
    if spec.get("rename"): d = d.rename(columns=spec["rename"])
    if spec.get("head"): d = d.head(spec["head"])
    return d


def fmt(v, digits):
    if isinstance(v, float):
        if v != v: return "NA"
        if v == int(v) and abs(v) >= 1: return f"{int(v)}"
        if abs(v) < 1e-3 and v != 0: return f"{v:.1e}"
        return f"{v:.{digits}f}"
    return str(v)


def native_table(slide, spec, box, ctx):
    d = read_table(ctx, spec) if "file" in spec else pd.DataFrame(spec["data"][1:], columns=spec["data"][0])
    l, t, w, h = box
    nrow, ncol = d.shape[0] + 1, d.shape[1]
    row_h = spec.get("row_height", 0.34)
    gf = slide.shapes.add_table(nrow, ncol, Inches(l), Inches(t), Inches(w), Inches(row_h * nrow))
    gf.name = spec.get("name", "Table")
    tbl = gf.table
    widths = spec.get("col_widths") or [1] * ncol
    for j, cw in enumerate(widths):
        tbl.columns[j].width = Inches(cw * w / sum(widths))
    size = spec.get("font_size", 11)
    for j, col in enumerate(d.columns):
        c = tbl.cell(0, j); c.text = ""; add_runs(c.text_frame.paragraphs[0], str(col), size=size, bold=True, color=None)
    for i, row in enumerate(d.itertuples(index=False), start=1):
        for j, v in enumerate(row):
            c = tbl.cell(i, j); c.text = ""
            add_runs(c.text_frame.paragraphs[0], fmt(v, spec.get("digits", 2)), size=size, color=None)
    for i in range(nrow):
        tbl.rows[i].height = Inches(row_h)
        for j in range(ncol):
            c = tbl.cell(i, j); c.margin_top = c.margin_bottom = Inches(0.03)
            c.text_frame.word_wrap = True
    if spec.get("caption"):
        textbox(slide, (l, t + row_h * nrow + 0.08, w, 0.5), [spec["caption"]], size=spec.get("caption_size", 10),
                name="Caption")
    return gf


# --------------------------------------------------------------------------------------------------- slides
class Ctx:
    def __init__(self, spec, spec_path):
        self.spec = spec
        self.base = Path(spec.get("project_dir", spec_path.parent))
        self.dpi = spec.get("dpi", 150); self.sizes = []
        self.work = self.path(spec.get("work_dir", "workdir/03_presentation/figures_downsized"))
        self.work.mkdir(parents=True, exist_ok=True)
        self.footer = spec.get("footer", "")

    def path(self, p):
        p = Path(str(p).replace("<project>", str(self.base)))
        return p if p.is_absolute() else self.base / p


def placeholders(slide):
    return {ph.placeholder_format.idx: ph for ph in slide.placeholders}


def add_footer(slide, layout, text):
    """Copy the layout's footer and slide-number placeholders onto the slide (python-pptx does not)."""
    for ph in layout.placeholders:
        t = ph.placeholder_format.type
        if t in (PP_PLACEHOLDER.FOOTER, PP_PLACEHOLDER.SLIDE_NUMBER):
            slide.shapes._spTree.append(copy.deepcopy(ph._element))
            if t == PP_PLACEHOLDER.FOOTER:
                shp = [s for s in slide.placeholders if s.placeholder_format.idx == ph.placeholder_format.idx][0]
                shp.text_frame.text = ""
                add_runs(shp.text_frame.paragraphs[0], text, color=None)


def set_title(ph, text, size=None, box=None):
    ph.text_frame.text = ""; ph.text_frame.word_wrap = True
    lines = text.split("\n")
    for k, line in enumerate(lines):
        par = ph.text_frame.paragraphs[0] if k == 0 else ph.text_frame.add_paragraph()
        add_runs(par, line, size=size, color=None)
    if box:
        ph.left, ph.top, ph.width, ph.height = (Inches(v) for v in box)


def build_slide(prs, s, ctx):
    lay = layout_by_name(prs, s["layout"])
    slide = prs.slides.add_slide(lay)
    phs = placeholders(slide)
    kind = s.get("kind", "content")
    used = set()
    if kind == "cover":
        m = json.loads(ctx.path(ctx.spec["metadata_json"]).read_text())["project"]
        ti, si = s.get("title_idx", 10), s.get("subtitle_idx", 11)
        set_title(phs[ti], (s.get("title") or m["experiment_title"]).format(**m), size=s.get("title_size", 44))
        sub = [x.format(**m) for x in s.get("subtitle", [])]
        fill_frame(phs[si].text_frame, sub, size=s.get("subtitle_size", 16), space_after=2, color=None)
        if s.get("subtitle_box"):
            ph = phs[si]; ph.left, ph.top, ph.width, ph.height = (Inches(v) for v in s["subtitle_box"])
        used |= {ti, si}
    elif kind == "closing":
        ti = s.get("title_idx", 15)
        set_title(phs[ti], s["title"]); used.add(ti)
        if s.get("text"):
            textbox(slide, s.get("text_box", [2.83, 2.4, 8.0, 3.0]), s["text"], size=s.get("text_size", 16))
    else:
        ti = s.get("title_idx", 0)
        set_title(phs[ti], s["title"], size=s.get("title_size", 26), box=s.get("title_box", ctx.spec.get("title_box", [0.55, 0.3, 11.15, 1.25])))
        used.add(ti)
    for el in s.get("elements", []):
        box = el["box"]
        if el["type"] == "text":
            textbox(slide, box, el["items"], size=el.get("size", 14), bullet=el.get("bullet", False),
                    anchor=el.get("anchor", "top"), name=el.get("name"))
        elif el["type"] == "figure":
            picture(slide, el, box, ctx)
        elif el["type"] == "table":
            native_table(slide, el, box, ctx)
        else:
            raise SystemExit(f"unknown element type {el['type']}")
    for idx, ph in list(placeholders(slide).items()):      # no empty 'Click to add ...' boxes
        if idx not in used:
            ph._element.getparent().remove(ph._element)
    if s.get("footer", kind not in ("cover", "closing")):
        add_footer(slide, lay, ctx.footer)
    if s.get("notes"):
        slide.notes_slide.notes_text_frame.text = s["notes"]
    return slide


# --------------------------------------------------------------------------------------------------- checks
def run_checks(spec, ctx):
    ok = True
    for c in spec.get("checks", []):
        d = read_table(ctx, {"file": c["file"], "query": c.get("query")})
        if c.get("agg"):
            v = getattr(d[c["column"]], c["agg"])()
        elif len(d) != 1:
            print(f"check {c['id']}: query matched {len(d)} rows -> FAIL"); ok = False; continue
        else:
            v = d[c["column"]].iloc[0]
        exp = c["expect"]
        good = (abs(float(v) - float(exp)) <= c.get("tol", 0)) if isinstance(exp, (int, float)) else str(v) == str(exp)
        print(f"check {c['id']}: table {v} vs deck {exp} -> {'ok' if good else 'FAIL'}")
        ok &= good
    return ok


def audit(path):
    """Editability audit: text in text frames, tables native, no full-slide picture, nothing off the slide."""
    prs = Presentation(str(path)); problems = []; sw, sh = prs.slide_width, prs.slide_height
    n = dict(slides=len(prs.slides), pictures=0, svg_pictures=0, tables=0, text_shapes=0)
    for i, sl in enumerate(prs.slides, 1):
        for shp in sl.shapes:
            if shp.shape_type == MSO_SHAPE_TYPE.PICTURE:
                n["pictures"] += 1
                n["svg_pictures"] += int(SVG_EXT_URI.encode() in etree.tostring(shp._element))
                if shp.width >= 0.95 * sw and shp.height >= 0.95 * sh:
                    problems.append(f"slide {i}: full-slide picture '{shp.name}' (slide flattened to an image)")
            elif getattr(shp, "has_table", False) and shp.has_table:
                n["tables"] += 1
            elif shp.has_text_frame:
                n["text_shapes"] += 1
                if shp.is_placeholder and not shp.text_frame.text.strip() \
                        and shp.placeholder_format.type != PP_PLACEHOLDER.SLIDE_NUMBER:
                    problems.append(f"slide {i}: empty placeholder '{shp.name}'")
            if shp.left is not None and shp.width is not None and \
                    (shp.left + shp.width > sw * 1.002 or shp.top + shp.height > sh * 1.002):
                problems.append(f"slide {i}: '{shp.name}' extends beyond the slide")
    return problems, n


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("spec"); ap.add_argument("--out")
    a = ap.parse_args()
    spec_path = Path(a.spec).resolve(); spec = yaml.safe_load(spec_path.read_text())
    ctx = Ctx(spec, spec_path)
    if not run_checks(spec, ctx):
        print("number checks failed - deck not written"); sys.exit(1)
    out = Path(a.out) if a.out else ctx.path(spec["output"])
    out.parent.mkdir(parents=True, exist_ok=True)
    prs = Presentation(str(potx_to_pptx(ctx.path(spec["template"]), ctx.work / "template_as_pptx.pptx")))
    drop_all_slides(prs)
    for s in spec["slides"]:
        build_slide(prs, s, ctx)
    drop_unused_layouts(prs, {s["layout"] for s in spec["slides"]})
    prs.save(str(out))
    problems, counts = audit(out)
    before = sum(b for _, b, _ in ctx.sizes); after = sum(x for _, _, x in ctx.sizes)
    print(f"wrote {out} ({out.stat().st_size / 1e6:.2f} MB); {counts}")
    print(f"figures: {len(ctx.sizes)}, {before / 1e6:.2f} MB -> {after / 1e6:.2f} MB after downsizing")
    if problems:
        print("EDITABILITY AUDIT FAILED:"); [print("  " + p) for p in problems]; sys.exit(1)
    print("editability audit: OK")


if __name__ == "__main__":
    main()
