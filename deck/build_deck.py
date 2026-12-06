"""Build the DentiFlow results deck as an editable PowerPoint file.

Every chart is a native PowerPoint chart whose numbers are embedded (right-click > Edit Data),
read straight from the result tables in cfd/results/. Pictures come from deck/figures/
(make_figures.py). The script also writes deck/DentiFlow_deck_figure_data.xlsx with one sheet
per chart, and checks the headline numbers against the result tables before saving.

Run from the repo root:  python deck/build_deck.py
"""
import glob, io, json, os, re, zipfile
import numpy as np, pandas as pd
from lxml import etree
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill
from PIL import Image
from pptx import Presentation
from pptx.chart.data import CategoryChartData, XyChartData
from pptx.dml.color import RGBColor
from pptx.enum.chart import XL_AXIS_CROSSES, XL_CHART_TYPE, XL_LABEL_POSITION, XL_LEGEND_POSITION, XL_MARKER_STYLE, XL_TICK_MARK, XL_TICK_LABEL_POSITION
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt, Emu

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CFD = os.path.join(ROOT, "cfd"); RES = os.path.join(CFD, "results"); FIG = os.path.join(ROOT, "deck", "figures")
OUT = os.path.join(ROOT, "deck", "DentiFlow_results_deck.pptx"); XLSX = os.path.join(ROOT, "deck", "DentiFlow_deck_figure_data.xlsx")
TMP = os.path.join(ROOT, "deck", ".build"); os.makedirs(TMP, exist_ok=True)

INK, MUTE, GRID, BG, CARD, LINE = "1D2330", "6B7280", "E3DFD6", "F7F5F0", "FFFFFF", "E3DFD6"
RED, BLUE, GREY, AMBER, BODY = "A8322D", "2F5D8A", "A9AEB6", "C8702A", "3A4150"
SERIF, SANS = "Georgia", "Arial"
C = "http://schemas.openxmlformats.org/drawingml/2006/chart"; A = "http://schemas.openxmlformats.org/drawingml/2006/main"
q = lambda ns, tag: "{%s}%s" % (ns, tag)

# ------------------------------------------------------------------ data
DES = ["bare", "F1_rounded", "F2_faired", "H1_hybrid", "R2_big_round", "H2_round_bigfillet", "T2_long_taper"]
SHORT = {"bare": "Bare", "F1_rounded": "F1", "F2_faired": "F2", "H1_hybrid": "H1", "R2_big_round": "R2", "H2_round_bigfillet": "H2", "T2_long_taper": "T2"}
LONG = {"bare": "Bare (square edges)", "F1_rounded": "F1 rounded edges", "F2_faired": "F2 tapered", "H1_hybrid": "H1 rounded + base fillet",
        "R2_big_round": "R2 big rounded edges", "H2_round_bigfillet": "H2 big rounded + big fillet", "T2_long_taper": "T2 long taper"}
summ = pd.read_csv(os.path.join(RES, "3_lad_waveform", "new_designs_medium_lad", "summary.csv")).set_index("design")
pw_new = pd.read_csv(os.path.join(RES, "3_lad_waveform", "new_designs_medium_lad", "pairwise.csv"))
pw_old = pd.read_csv(os.path.join(RES, "3_lad_waveform", "seeds_medium_lad", "seeds_pairwise.csv"))
strg = pd.read_csv(os.path.join(RES, "4_structural", "strength", "summary.csv")).set_index("design")


def seeds(d, key="platelets_adhered_to_stent"):
    f = [os.path.join(RES, "3_lad_waveform", "platelet_comparison_medium_lad", d, "summary.json")] + sorted(glob.glob(os.path.join(RES, "3_lad_waveform", "seeds_medium_lad", d, "seed*", "summary.json")))
    return [json.load(open(x))[key] for x in f]


SEED = {d: seeds(d) for d in DES}
DENS = {d: seeds(d, "mean_deposit_density_per_mm2") for d in DES}
for d in DES:  # the per-seed values must reproduce the summary table
    assert len(SEED[d]) == 5 and abs(np.mean(SEED[d]) - summ.loc[d, "adhered_mean"]) < 1, d
    assert abs(np.std(SEED[d], ddof=1) - summ.loc[d, "adhered_sd"]) < 1, d
    assert abs(np.mean(DENS[d]) - summ.loc[d, "density_mean"]) < 1, d
B = summ.loc["bare"]
pct = lambda v, b: 100 * (v / b - 1)
red = {d: pct(summ.loc[d, "adhered_mean"], B.adhered_mean) for d in DES}
lowshear = {d: pct(summ.loc[d, "lowWSS_wall_plus_stent_mm2"], B.lowWSS_wall_plus_stent_mm2) for d in DES}
recirc = {d: pct(summ.loc[d, "recirc_mm3"], B.recirc_mm3) for d in DES}


def pval(d, vs, metric="adhered"):
    for t in (pw_new, pw_old):
        r = t[(t.design == d) & (t.vs == vs) & (t.metric == metric)] if "design" in t else t.iloc[0:0]
        if len(r): return r.iloc[0]
    raise KeyError((d, vs, metric))


# headline checks against the write-ups
checks = [("F2 vs bare adhered", round(red["F2_faired"]), -44), ("F1 vs bare", round(red["F1_rounded"]), -42), ("H1 vs bare", round(red["H1_hybrid"]), -39),
          ("R2 vs bare", round(red["R2_big_round"]), -47), ("H2 vs bare", round(red["H2_round_bigfillet"]), -38),
          ("H2 recirculation vs bare", round(recirc["H2_round_bigfillet"]), -79), ("F2 low-shear vs bare", round(lowshear["F2_faired"]), -40),
          ("H2 wall TAWSS", summ.loc["H2_round_bigfillet", "wall_TAWSS_Pa"], 0.75), ("H2 wall low-shear %", summ.loc["H2_round_bigfillet", "wall_lowWSS_pct"], 2.9),
          ("T2 adhered", round(summ.loc["T2_long_taper", "adhered_mean"]), 39507)]
checks += [("bare crush resistance", round(strg.loc["bare", "radial_strength_kPa"], 1), 92.7), ("H2 crush vs bare", round(strg.loc["H2_round_bigfillet", "radial_strength_vs_bare_pct"]), 152),
           ("H1 crush vs bare", round(strg.loc["H1_hybrid", "radial_strength_vs_bare_pct"]), 76), ("F2 crush vs bare", round(strg.loc["F2_faired", "radial_strength_vs_bare_pct"]), -81),
           ("R2 crush vs bare", round(strg.loc["R2_big_round", "radial_strength_vs_bare_pct"]), -21), ("T2 crush vs bare", round(strg.loc["T2_long_taper", "radial_strength_vs_bare_pct"]), -88)]
for name, got, want in checks:
    assert got == want, f"number check failed: {name}: {got} != {want}"
print("number checks:", len(checks), "OK")

# waveform: the Chiastra 2013 case A shape, stretched to 0.9 s and rescaled to mean 42.2 / peak 79.1 mL/min as the solver does
wf = pd.read_csv(os.path.join(CFD, "config", "waveform_LAD_Chiastra2013_caseA.csv"))
cfg = json.load(open(os.path.join(CFD, "config", "experiment.json")))["inlet"]
t = wf.time_s.values; qv = wf.flow_mL_min.values
t = (t - t[0]) * cfg["period_s"] / (t[-1] - t[0] + (t[1] - t[0]))
a = (cfg["peak_mL_min"] - cfg["mean_mL_min"]) / (qv.max() - qv.mean()); qv = cfg["mean_mL_min"] + a * (qv - qv.mean())
WF = pd.DataFrame({"Time in heartbeat, s": np.round(t, 4), "Blood flow, mL/min": np.round(qv, 2)})

# ------------------------------------------------------------------ workbook of chart data
wb = Workbook(); wb.remove(wb.active)
def sheet(name, df, note):
    ws = wb.create_sheet(name[:31]); ws.append([note]); ws["A1"].font = Font(italic=True, color=MUTE); ws.append([]); ws.append(list(df.columns))
    for c in ws[3]: c.font = Font(bold=True); c.fill = PatternFill("solid", fgColor="EDEAE3")
    for rr in df.itertuples(index=False): ws.append([v.item() if hasattr(v, "item") else v for v in rr])
    for col in ws.columns: ws.column_dimensions[col[0].column_letter].width = min(50, max(12, max(len(str(c.value or "")) for c in col[2:]) + 2))
    ws.freeze_panes = "A4"

# ------------------------------------------------------------------ pptx helpers
prs = Presentation(); prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
BLANK = prs.slide_layouts[6]
rgb = RGBColor.from_string


def new_slide(kicker=None, headline=None, notes=None, number=True):
    s = prs.slides.add_slide(BLANK)
    s.background.fill.solid(); s.background.fill.fore_color.rgb = rgb(BG)
    if kicker: text(s, kicker.upper(), 0.6, 0.42, 12, 0.3, size=10.5, color=RED, bold=True, spacing=120)
    if headline: text(s, headline, 0.6, 0.72, 12.1, 1.15, size=27, font=SERIF, color=INK, anchor=MSO_ANCHOR.TOP, line=1.05)
    if notes: s.notes_slide.notes_text_frame.text = notes
    if number: text(s, str(len(prs.slides)), 12.3, 7.0, 0.5, 0.3, size=9, color=MUTE, align=PP_ALIGN.RIGHT)
    return s


def text(s, body, x, y, w, h, size=14, color=BODY, bold=False, font=SANS, align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.TOP, spacing=None, line=None, italic=False):
    tb = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h)); tf = tb.text_frame; tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0; tf.vertical_anchor = anchor
    for i, ln in enumerate(body.split("\n") if isinstance(body, str) else body):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph(); p.alignment = align
        if line: p.line_spacing = line
        runs = ln if isinstance(ln, list) else [(ln, {})]
        for seg in runs:
            seg_text, opts = (seg, {}) if isinstance(seg, str) else seg
            r = p.add_run(); r.text = seg_text; f = r.font
            f.name = opts.get("font", font); f.size = Pt(opts.get("size", size)); f.bold = opts.get("bold", bold); f.italic = opts.get("italic", italic)
            f.color.rgb = rgb(opts.get("color", color))
            if spacing: r._r.get_or_add_rPr().set("spc", str(spacing))
    return tb


def bullets(s, items, x, y, w, h, size=15, color=BODY, gap=8):
    tb = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h)); tf = tb.text_frame; tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    for i, it in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        pPr = p._p.get_or_add_pPr(); pPr.set("marL", str(int(Inches(0.25)))); pPr.set("indent", str(-int(Inches(0.25))))
        bu = etree.SubElement(pPr, q(A, "buFont")); bu.set("typeface", "Arial")
        bc = etree.SubElement(pPr, q(A, "buChar")); bc.set("char", "•")
        p.space_after = Pt(gap); p.line_spacing = 1.08
        segs = it if isinstance(it, list) else [it]
        for seg in segs:
            seg_text, opts = (seg, {}) if isinstance(seg, str) else seg
            r = p.add_run(); r.text = seg_text; r.font.name = SANS; r.font.size = Pt(opts.get("size", size)); r.font.bold = opts.get("bold", False)
            r.font.color.rgb = rgb(opts.get("color", color))
    return tb


def box(s, x, y, w, h, fillc=CARD, linec=LINE, shape=MSO_SHAPE.RECTANGLE, lw=0.75):
    sh = s.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    sh.fill.solid(); sh.fill.fore_color.rgb = rgb(fillc)
    if linec: sh.line.color.rgb = rgb(linec); sh.line.width = Pt(lw)
    else: sh.line.fill.background()
    sh.shadow.inherit = False
    if shape == MSO_SHAPE.ROUNDED_RECTANGLE: sh.adjustments[0] = 0.06
    sh.text_frame.text = ""
    return sh


def card(s, x, y, w, h, label, body, size=13.5, label_color=RED, fillc=CARD):
    box(s, x, y, w, h, fillc=fillc)
    text(s, label.upper(), x + 0.22, y + 0.2, w - 0.44, 0.3, size=10, color=label_color, bold=True, spacing=100)
    if isinstance(body, list): bullets(s, body, x + 0.22, y + 0.55, w - 0.44, h - 0.7, size=size, gap=5)
    else: text(s, body, x + 0.22, y + 0.55, w - 0.44, h - 0.7, size=size, line=1.1)


def trimmed(name, pad=8):
    """Copy of a figure with its transparent or white margins cut off."""
    im = Image.open(os.path.join(FIG, name)).convert("RGBA")
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255)); flat = Image.alpha_composite(bg, im).convert("RGB")
    diff = Image.eval(flat, lambda v: 255 - v).convert("L").point(lambda v: 255 if v > 12 else 0)
    bb = diff.getbbox(); bb = (max(bb[0] - pad, 0), max(bb[1] - pad, 0), min(bb[2] + pad, im.width), min(bb[3] + pad, im.height))
    out = os.path.join(TMP, name.replace(".png", "_trim.png")); im.crop(bb).save(out); return out


def picture(s, path, x, y, w=None, h=None, fit=None):
    """Place a picture; with fit=(w, h) it is scaled to fit inside that box and centred in it."""
    if fit:
        iw, ih = Image.open(path).size; bw, bh = fit; sc = min(bw / iw, bh / ih)
        w, h = iw * sc, ih * sc; x, y = x + (bw - w) / 2, y + (bh - h) / 2
    return s.shapes.add_picture(path, Inches(x), Inches(y), Inches(w) if w else None, Inches(h) if h else None)


def caption(s, body, x, y, w, h=0.5, size=11):
    return text(s, body, x, y, w, h, size=size, color=MUTE, line=1.1)


def source(s, body):
    caption(s, body, 0.6, 7.0, 11.4, 0.3, size=9)


# chart helpers (same approach as the P2 meeting deck: native charts, embedded data, custom error bars)
def style(chart, legend=False, size=12):
    chart.font.name = SANS; chart.font.size = Pt(size); chart.font.color.rgb = rgb(INK); chart.has_legend = legend
    if legend: chart.legend.position = XL_LEGEND_POSITION.TOP; chart.legend.include_in_layout = False; chart.legend.font.size = Pt(size)
    cs = chart._chartSpace; sp = cs.find(q(C, "spPr"))
    if sp is None:
        sp = etree.SubElement(cs, q(C, "spPr")); txpr = cs.find(q(C, "txPr"))
        if txpr is not None: txpr.addprevious(sp)
    for ch in list(sp): sp.remove(ch)
    etree.SubElement(sp, q(A, "noFill")); ln = etree.SubElement(sp, q(A, "ln")); etree.SubElement(ln, q(A, "noFill"))


def axis(ax, title=None, mn=None, mx=None, unit=None, grid=True, fmt=None, size=12):
    if title:
        ax.has_title = True; ax.axis_title.text_frame.text = title; r = ax.axis_title.text_frame.paragraphs[0].runs[0]; r.font.size = Pt(size); r.font.bold = False; r.font.color.rgb = rgb(BODY)
    if mn is not None: ax.minimum_scale = mn
    if mx is not None: ax.maximum_scale = mx
    if unit is not None: ax.major_unit = unit
    ax.has_major_gridlines = grid
    if grid: ax.major_gridlines.format.line.color.rgb = rgb(GRID); ax.major_gridlines.format.line.width = Pt(0.75)
    ax.format.line.color.rgb = rgb(MUTE); ax.tick_labels.font.size = Pt(size)
    if fmt: ax.tick_labels.number_format = fmt; ax.tick_labels.number_format_is_linked = False


def fill(fmt, hexc): fmt.fill.solid(); fmt.fill.fore_color.rgb = rgb(hexc)


def series_labels(ser, fmt, pos, size=12, color=INK):
    dl = ser.data_labels; dl.show_value = True; dl.number_format = fmt; dl.number_format_is_linked = False
    dl.font.size = Pt(size); dl.font.bold = True; dl.font.color.rgb = rgb(color); dl.position = pos


def embed(chart, rows, header):
    wbx = Workbook(); ws = wbx.active; ws.title = "Sheet1"; ws.append([None] + header)
    for rr in rows: ws.append([v.item() if hasattr(v, "item") else v for v in rr])
    bio = io.BytesIO(); wbx.save(bio); chart.part.chart_workbook.update_from_xlsx_blob(bio.getvalue())


def num_ref(parent, tag, ref, vals, fmt="General"):
    el = etree.SubElement(parent, q(C, tag)); nr = etree.SubElement(el, q(C, "numRef")); etree.SubElement(nr, q(C, "f")).text = ref
    nc = etree.SubElement(nr, q(C, "numCache")); etree.SubElement(nc, q(C, "formatCode")).text = fmt
    etree.SubElement(nc, q(C, "ptCount")).set("val", str(len(vals)))
    for i, v in enumerate(vals):
        pt = etree.SubElement(nc, q(C, "pt")); pt.set("idx", str(i)); etree.SubElement(pt, q(C, "v")).text = repr(float(v))


def err_bars(ser, n, col, vals, color=INK, width=1.5):
    eb = etree.Element(q(C, "errBars"))
    etree.SubElement(eb, q(C, "errDir")).set("val", "y"); etree.SubElement(eb, q(C, "errBarType")).set("val", "both")
    etree.SubElement(eb, q(C, "errValType")).set("val", "cust"); etree.SubElement(eb, q(C, "noEndCap")).set("val", "0")
    num_ref(eb, "plus", f"Sheet1!${col}$2:${col}${n + 1}", vals); num_ref(eb, "minus", f"Sheet1!${col}$2:${col}${n + 1}", vals)
    sp = etree.SubElement(eb, q(C, "spPr")); ln = etree.SubElement(sp, q(A, "ln")); ln.set("w", str(int(width * 12700)))
    sf = etree.SubElement(ln, q(A, "solidFill")); etree.SubElement(sf, q(A, "srgbClr")).set("val", color)
    ser._element.find(q(C, "cat")).addprevious(eb)


def cat_axis(ch, size=12):
    ca = ch.category_axis; ca.format.line.color.rgb = rgb(MUTE); ca.tick_labels.font.size = Pt(size); ca.major_tick_mark = XL_TICK_MARK.NONE
    ca.tick_label_position = XL_TICK_LABEL_POSITION.LOW


def bar_chart(s, box_in, cats, vals, colors, fmt, yt, mn, mx, unit, sd=None, extra_cols=None, size=12, label_fmt=None, gap=70):
    cd = CategoryChartData(); cd.categories = cats; cd.add_series(yt, vals, number_format=fmt)
    gf = s.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, *[Inches(v) for v in box_in], cd); ch = gf.chart
    header = [yt] + (["Standard deviation over 5 runs"] if sd is not None else []) + [c for c, _ in (extra_cols or [])]
    rows = []
    for i, c in enumerate(cats):
        r = [c.replace("\n", " "), vals[i]] + ([sd[i]] if sd is not None else []) + [v[i] for _, v in (extra_cols or [])]; rows.append(r)
    embed(ch, rows, header); style(ch, size=size); pl = ch.plots[0]; pl.gap_width = gap; ser = pl.series[0]; ser.invert_if_negative = False
    for i, col in enumerate(colors): fill(ser.points[i].format, col)
    for dpt in ser._element.iter(q(C, "dPt")):
        if dpt.find(q(C, "invertIfNegative")) is None:
            inv = etree.Element(q(C, "invertIfNegative")); inv.set("val", "0"); dpt.find(q(C, "idx")).addnext(inv)
    if sd is not None: err_bars(ser, len(cats), "C", sd)
    series_labels(ser, label_fmt or fmt, XL_LABEL_POSITION.INSIDE_BASE if sd is not None else XL_LABEL_POSITION.OUTSIDE_END, size, color="FFFFFF" if sd is not None else INK)
    axis(ch.value_axis, yt, mn, mx, unit, fmt=fmt, size=size); cat_axis(ch, size)
    return ch


# ------------------------------------------------------------------ slides
H2, F2, R2, H1, F1, T2 = "H2_round_bigfillet", "F2_faired", "R2_big_round", "H1_hybrid", "F1_rounded", "T2_long_taper"
f0 = lambda v: f"{v:,.0f}"; sgn = lambda v: f"{v:+.0f}%".replace("-", "−")

# 1 title
s = new_slide(number=False, notes="DentiFlow tests whether the shape of a coronary stent's struts changes how many platelets stick to it, using a computer model of blood flow. "
              "This deck covers the medium-mesh results with the real coronary artery waveform: seven strut shapes, five platelet runs each.")
text(s, "DENTIFLOW  ·  SCIENCE FAIR PROJECT  ·  RESULTS", 0.6, 0.55, 12, 0.3, size=10.5, color=RED, bold=True, spacing=120)
text(s, "Smoother stent struts cut platelet sticking by about 40% in a blood-flow simulation", 0.6, 1.25, 7.6, 2.4, size=38, font=SERIF, color=INK, line=1.02)
text(s, "Seven strut shapes tested in a computer model of a heart artery, with five platelet runs per design", 0.6, 3.75, 7.0, 0.9, size=17, color=BODY, line=1.1)
picture(s, trimmed("stent_full.png"), 7.9, 1.2, fit=(5.0, 3.6))
caption(s, "The stent model used in every simulation: 20 mm long, 3.2 mm across, 16 rings", 8.1, 4.75, 4.6, 0.5, size=10.5)
ln = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(0.6), Inches(5.9), Inches(12.73), Inches(5.9)); ln.line.color.rgb = rgb(GRID); ln.line.width = Pt(1)
text(s, "Sanhita Tummala", 0.6, 6.1, 6, 0.35, size=15, color=INK, bold=True)
text(s, "December 2026", 0.6, 6.5, 6, 0.3, size=12, color=MUTE)

# 2 problem
s = new_slide("Why this matters", "Clots can start on a stent where blood slows down next to its struts",
              "A stent is a small metal mesh tube that props open a narrowed heart artery. Each strut sticks into the blood stream. Beside and behind the struts the blood slows, and that slow flow is where platelets tend to stick.")
bullets(s, [
    "A stent is a small metal mesh tube that holds a narrowed heart artery open.",
    "Its metal wires, called struts, stick about 0.09 mm into the blood stream.",
    "Right next to each strut the blood slows down, and in places it even turns around and flows backwards.",
    "Platelets are the blood cells that start clots. They are more likely to stick where the flow is slow.",
    "A clot on a stent can block the artery again, so a strut shape that keeps the blood moving could make stents safer."],
    0.6, 2.1, 5.6, 4.6, size=16, gap=10)
picture(s, os.path.join(FIG, "flow_nearwall_bare.png"), 6.6, 2.1, w=6.13)
caption(s, "Simulated blood flow past two square-edged struts (white) at the peak of a heartbeat. Black and purple mean slow blood, orange means fast. "
        "The thin lines show the paths the blood follows. The height is stretched 4 times so the thin layer near the wall is visible.", 6.6, 3.8, 6.13, 1.0)
card(s, 6.6, 4.85, 6.13, 1.9, "Words used in this deck", [
    [("Wall shear stress: ", {"bold": True}), "how hard the moving blood rubs along a surface, in pascals (Pa). Under 0.4 Pa counts as slow flow."],
    [("Backwards flow: ", {"bold": True}), "small pockets where blood circles back instead of moving downstream."]], size=12.5)
source(s, "Simulation: bare stent, medium mesh, real heart-artery waveform, time of peak flow (0.585 s into the heartbeat).")

# 3 strut shapes on the market (Jimenez and Davies 2009)
# Table 1 of the article, as printed: stent, company, approximate strut geometry, strut thickness (um)
MARKET = [("Cypher", "Cordis (Johnson & Johnson)", "Trapezoid", 140), ("Taxus Express", "Boston Scientific", "Trapezoid", 132),
          ("Endeavor", "Medtronic", "Circular", 91), ("Xience V", "Abbott", "Rectangular", 81), ("Taxus Liberté", "Boston Scientific", "Rectangular", 97)]
n_rect = sum(m[2] == "Rectangular" for m in MARKET); n_trap = sum(m[2] == "Trapezoid" for m in MARKET); n_circ = sum(m[2] == "Circular" for m in MARKET)
assert (len(MARKET), n_rect, n_trap, n_circ) == (5, 2, 2, 1), "Table 1 counts changed"
s = new_slide("Stent struts today", "Commercial stent struts are mostly flat-sided with slightly rounded corners, not streamlined",
              "Jiménez and Davies (2009) describe commercial stent strut shapes as predominantly rectangular with slightly rounded corners and not streamlined. "
              "Their Table 1 lists five well-known stents: two rectangular, two trapezoid and one circular. That is a sample of five stents from 2009, not a count of every stent on the market. "
              "The bare strut in this project is the same flat-sided kind.")
box(s, 0.6, 2.05, 5.6, 2.55)
text(s, "\u201c", 0.8, 1.95, 0.6, 0.9, size=60, font=SERIF, color=RED)
text(s, "...specific commercial stent strut geometries, which are predominantly rectangular with slightly rounded corners and nonstreamlined.", 0.85, 2.7, 5.1, 1.3, size=17, font=SERIF, color=INK, line=1.1)
text(s, "Jiménez and Davies, Annals of Biomedical Engineering, 2009", 0.85, 4.1, 5.1, 0.3, size=11.5, color=MUTE)
card(s, 0.6, 4.8, 5.6, 1.95, "What this means for the project", [
    f"{n_rect + n_trap} of the {len(MARKET)} stents in the table have flat-sided struts ({n_rect} rectangular, {n_trap} trapezoid); the other is circular.",
    "The same article notes that more than 500,000 coronary stents are implanted each year in the USA alone."], size=13)
text(s, "TABLE 1 OF THE ARTICLE: SEVERAL COMMERCIAL STENTS", 6.55, 2.05, 6.2, 0.3, size=10, color=RED, bold=True, spacing=100)
tbl = s.shapes.add_table(len(MARKET) + 1, 4, Inches(6.55), Inches(2.45), Inches(6.18), Inches(3.3)).table
for j, wdt in enumerate([1.55, 2.33, 1.25, 1.05]): tbl.columns[j].width = Inches(wdt)
for j, hname in enumerate(["Stent", "Company", "Strut shape", "Strut thickness"]): tbl.cell(0, j).text = hname
for i, (nm, co, shp, th) in enumerate(MARKET, start=1):
    for j, v in enumerate([nm, co, shp, f"{th} µm"]): tbl.cell(i, j).text = v
for i in range(len(MARKET) + 1):
    for j in range(4):
        c = tbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = rgb("EDEAE3" if i == 0 else "FFFFFF"); c.vertical_anchor = MSO_ANCHOR.MIDDLE
        c.margin_left = c.margin_right = Inches(0.08)
        for p_ in c.text_frame.paragraphs:
            for r in p_.runs:
                r.font.size = Pt(12.5); r.font.name = SANS; r.font.bold = i == 0
                r.font.color.rgb = rgb(RED if (i > 0 and j == 2 and MARKET[i - 1][2] != "Circular") else INK)
tbl._tbl.tblPr.set("bandRow", "0")
caption(s, "The bare strut simulated here is a 100 µm square-edged rectangle, the same flat-sided kind. The table is a sample of five stents, not a market survey.", 6.55, 5.95, 6.18, 0.7, size=11.5)
sheet(f"Slide {len(prs.slides)} stents on the market", pd.DataFrame(MARKET, columns=["Stent", "Company", "Approximate strut geometry", "Strut thickness, um"]),
      "Source: Jimenez JM, Davies PF. Ann Biomed Eng 2009;37(8):1483. Table 1 (drug coating column left out)")
source(s, "Jiménez J.M., Davies P.F. Hemodynamically driven stent strut design. Ann Biomed Eng 2009;37(8):1483. Quote from Methods; stents from Table 1; 500,000 figure from Discussion.")

# 4 where the project started
s = new_slide("Where the project started", "Shark-skin bumps on top of the struts made things worse, so the project switched to reshaping the strut itself",
              "The original idea was a shark-skin texture. The first round of simulations showed that adding bumps on top of the struts raised platelet sticking, because it made the struts taller. So the later rounds keep the strut's height and change only its cross-section shape.")
card(s, 0.6, 2.25, 5.9, 4.3, "Round 1: add a shark-skin texture", [
    "Tiny tooth-like bumps (denticles, like shark skin) were added on top of each strut.",
    "Sanhita's own denticle design: 32,900 platelets stuck, 2.7 times the 12,100 on the bare stent.",
    "Every denticle design left more of the artery wall in slow flow than the bare stent (25 to 27.5% of the wall, against 23.5%).",
    "The extra height was the problem: anything that sticks further into the blood disturbs the flow more."], size=15.5)
card(s, 6.83, 2.25, 5.9, 4.3, "Rounds 2 and 3: smooth the strut", [
    "Keep the stent pattern, the strut footprint and the peak height the same.",
    "Change only the cross-section: round the edges, taper the sides, or add a curved ramp (a fillet) where the strut meets the wall.",
    "Six smoothed shapes were compared with the square-edged bare strut.",
    "This deck reports these two rounds on the medium mesh with the real heartbeat waveform."], size=15.5, label_color=BLUE)
source(s, "Round 1 numbers: coarse mesh, one platelet run per design, generic waveform (cfd/results/1_denticles_generic_waveform/platelet_comparison/README.md). Treat them as preliminary.")

# 4 question
s = new_slide("Question and hypothesis", "Does a smoother strut shape, at the same height, reduce platelet sticking?",
              "The independent variable is the strut's cross-section shape. Everything else is held the same in every run.")
card(s, 0.6, 2.2, 6.0, 1.75, "Question", "Does changing the cross-section shape of a stent strut, without making it taller, reduce platelet sticking and slow wall flow compared with a square-edged strut?", size=15)
card(s, 0.6, 4.15, 6.0, 2.4, "Hypothesis", "Struts with rounded or tapered edges will let blood flow past more smoothly. There will be less slow-moving blood next to the wall and fewer platelets will stick than on the square-edged bare strut.", size=15, label_color=BLUE)
card(s, 6.85, 2.2, 5.88, 4.35, "Variables", [
    [("Changed: ", {"bold": True}), "the strut cross-section (7 designs)."],
    [("Measured: ", {"bold": True}), "platelets stuck to the stent, slow-flow area on the wall and strut (wall shear stress under 0.4 pascals), average wall shear stress, and the volume of backwards flow."],
    [("Kept the same: ", {"bold": True}), "the stent pattern, artery size, blood properties, heartbeat waveform, mesh settings and the platelet model."]], size=14)

# 5 study pathway
s = new_slide("How the study was done", "Every design went through the same five steps",
              "Each design was built, meshed, run through two simulated heartbeats, and then had platelets released into its flow five separate times with different random numbers. The five runs give a mean and a spread, which the statistics compare.")
steps = [("1", "Build the geometry", "7 strut shapes on the same stent. Simulate a 120-degree slice, 2 rings long.", "sector_closeup.png"),
         ("2", "Make the mesh", "Split the blood into 0.56 to 0.70 million small cells, smallest at the struts.", "mesh_cross_section.png"),
         ("3", "Simulate blood flow", "2 heartbeats of real heart-artery flow with blood that thins as it moves faster.", "mesh_flow_longitudinal.png"),
         ("4", "Track platelets", "Release about 4.9 million platelets and count the ones that stick. Repeat 5 times.", "deposition_3.png"),
         ("5", "Compare with statistics", "Mean and spread of the 5 runs. Each design against bare, and against each other.", None)]
x0, wbx, gapx = 0.6, 2.25, 0.21
for i, (n, title, body, img) in enumerate(steps):
    x = x0 + i * (wbx + gapx)
    hdr = box(s, x, 2.15, wbx, 0.95, fillc=INK if i < 4 else RED, linec=None, shape=MSO_SHAPE.RECTANGLE)
    text(s, n, x + 0.18, 2.27, 0.4, 0.7, size=26, font=SERIF, color="FFFFFF")
    text(s, title, x + 0.62, 2.27, wbx - 0.75, 0.75, size=14.5, color="FFFFFF", bold=True, anchor=MSO_ANCHOR.MIDDLE)
    box(s, x, 3.1, wbx, 3.55)
    text(s, body, x + 0.17, 3.25, wbx - 0.34, 1.2, size=12.5, line=1.08)
    if img:
        p = trimmed(img)
        if img == "sector_closeup.png":
            im = Image.open(p); p2 = os.path.join(TMP, "thumb_sector.png"); im.crop((im.width * 0.36, im.height * 0.17, im.width * 0.66, im.height)).save(p2); p = p2
        if img == "deposition_3.png":
            im = Image.open(p); p2 = os.path.join(TMP, "thumb_dep.png"); im.crop((0, im.height * 0.13, im.width * 0.33, im.height * 0.92)).save(p2); p = p2
        if img == "mesh_cross_section.png":
            im = Image.open(p); p2 = os.path.join(TMP, "thumb_mesh.png"); im.crop((0, 0, im.width * 0.46, im.height)).save(p2); p = p2
        if img == "mesh_flow_longitudinal.png":
            im = Image.open(p); p2 = os.path.join(TMP, "thumb_flow.png"); im.crop((im.width * 0.17, 0, im.width * 0.62, im.height * 0.86)).save(p2); p = p2
        picture(s, p, x + 0.12, 4.45, fit=(wbx - 0.24, 2.05))
    else:
        bullets(s, ["Mean ± standard deviation", "95% confidence interval (bootstrap)", "Welch t-test p-value"], x + 0.17, 4.6, wbx - 0.3, 1.9, size=12, gap=6)
    if i < 4:
        ar = s.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW, Inches(x + wbx + 0.015), Inches(2.47), Inches(gapx - 0.03), Inches(0.32))
        ar.fill.solid(); ar.fill.fore_color.rgb = rgb(RED); ar.line.fill.background()
source(s, "Tools: Python geometry code (trimesh, manifold3d), OpenFOAM 2406 (snappyHexMesh for the mesh, pimpleFoam for the flow), a Python platelet model with Sorensen 1999 adhesion rates.")

# 6 geometry
s = new_slide("Simulation setup: geometry", "The stent is 20 mm long; the simulation uses a 120-degree slice of it, two rings long",
              "Simulating the whole stent at this resolution would take far too long, so the model uses one repeating piece: a third of the circumference, two rings long. The sides of the slice are mirror planes, so the flow behaves as if the rest of the stent were there.")
picture(s, trimmed("stent_full.png"), 0.6, 2.0, fit=(6.0, 2.0))
caption(s, "Full stent CAD model (stent fr.stl)", 0.6, 4.05, 6.0, 0.3)
picture(s, trimmed("sector_closeup.png"), 0.6, 4.45, fit=(6.0, 2.2))
caption(s, "The simulated strut surfaces, seen from inside the artery, at the link between the two rings", 0.6, 6.62, 6.2, 0.3)
card(s, 7.0, 2.0, 5.73, 4.65, "What is in the model", [
    "Stent: 3.2 mm across, 16 rings, struts 100 µm (0.1 mm) thick.",
    "Each strut sits 10 µm into the artery wall, so 90 µm sticks into the blood.",
    "Artery: a rigid tube 3.18 mm across, with 1 mm of artery before the stent and 6 mm after it.",
    "Slice: 120 degrees of the circle and 2 rings long (2.5 mm of stent), with mirror planes on its sides.",
    "Every design uses the same slice, so only the strut shape differs."], size=14)

# 7 strut shapes
s = new_slide("Simulation setup: the seven strut shapes", "Seven strut cross-sections, all on the same stent pattern and at nearly the same height",
              "Each panel is one strut cut across. Bare is the original square strut. F1, F2 and H1 were the second round. R2, H2 and T2 each push one idea further: bigger rounded edges, a bigger fillet, or a longer taper.")
picture(s, trimmed("strut_profiles.png"), 0.6, 1.9, fit=(12.13, 3.45))
card(s, 0.6, 5.45, 3.9, 1.45, "Round 2", "F1 rounds the top edges. F2 tapers the sides down to the wall. H1 adds a curved ramp (fillet) at the base.", size=12)
card(s, 4.72, 5.45, 3.9, 1.45, "Round 3", "R2 uses bigger rounded edges. H2 uses bigger edges and a bigger fillet. T2 uses a longer taper.", size=12, label_color=BLUE)
card(s, 8.84, 5.45, 3.89, 1.45, "Things to keep in mind", "The fillets in H1 and H2 add metal and widen the footprint. T2's top is 6 µm lower than the others.", size=12, label_color=MUTE)

# 8 mesh
s = new_slide("Simulation setup: the mesh", "The blood is split into about 600,000 small cells, much smaller next to the struts",
              "The flow solver computes the blood's speed and pressure in each cell. Cells are 60 µm across in the middle of the artery, 30 µm at the wall and 7.5 µm at the struts, where the flow changes fastest.")
picture(s, os.path.join(FIG, "mesh_cross_section.png"), 0.6, 2.0, fit=(7.4, 3.6))
caption(s, "A cut straight across the artery through the bare-stent mesh. Each square is one cell. The notches at the edge are struts.", 0.6, 5.65, 7.4, 0.6)
card(s, 8.3, 2.0, 4.43, 4.65, "Mesh facts", [
    f"0.56 to 0.70 million cells per design.",
    "Cell size: 60 µm in the middle, 30 µm at the wall, 7.5 µm at the struts.",
    "This is the medium mesh. An earlier check found the coarse and medium meshes gave the same rounded-strut versus bare differences in wall shear and slow-flow area, to within half a percentage point.",
    "Built with OpenFOAM's snappyHexMesh and checked with checkMesh."], size=13)
source(s, "Mesh picture: rendered from the bare stent's OpenFOAM case. Mesh check: cfd/results/1_denticles_generic_waveform/platelet_comparison/README.md, section 4 (steady flow, bare and F1).")

# 9 waveform + blood
s = new_slide("Simulation setup: blood and heartbeat", "Blood flow follows a real heart-artery waveform, rising to 79 mL per minute at its peak",
              "The waveform was digitized from Chiastra and colleagues (2013), Figure 3, for the left anterior descending artery, the main artery on the front of the heart. "
              "It is stretched to a 0.9 second heartbeat and scaled to a mean of 42.2 and a peak of 79.1 mL per minute.")
cd = XyChartData(); sr = cd.add_series("Blood flow into the artery")
for tt, qq in zip(WF.iloc[:, 0], WF.iloc[:, 1]): sr.add_data_point(tt, qq)
gf = s.shapes.add_chart(XL_CHART_TYPE.XY_SCATTER_LINES_NO_MARKERS, Inches(0.5), Inches(2.0), Inches(7.4), Inches(4.7), cd); ch = gf.chart
style(ch, size=12); ser = ch.plots[0].series[0]; ser.smooth = False; ser.format.line.color.rgb = rgb(RED); ser.format.line.width = Pt(2.75); ser.marker.style = XL_MARKER_STYLE.NONE
axis(ch.value_axis, "Blood flow (mL per minute)", 0, 90, 10, size=12, fmt="0"); axis(ch.category_axis, "Time within one heartbeat (seconds)", 0, 0.9, 0.1, grid=False, size=12, fmt="0.0")
sheet(f"Slide {len(prs.slides)} heartbeat waveform", WF, "Chiastra et al. 2013, Fig. 3 inset (case A), digitized; stretched to 0.9 s and rescaled to mean 42.2, peak 79.1 mL/min as the solver does")
card(s, 8.2, 2.0, 4.53, 4.65, "Held the same in every run", [
    "Blood density 1,060 kg per cubic metre.",
    "Blood gets thinner as it flows faster (Carreau model, standard values from Cho and Kensey 1991).",
    "Mean flow 42.2 mL per minute, peak 79.1 mL per minute, heartbeat 0.9 seconds.",
    "Two heartbeats simulated; flow results come from the second one.",
    "Rigid artery wall; blood does not slip at the wall or the stent."], size=13)
source(s, "Waveform: Chiastra C. et al., J R Soc Interface 2013;10:20130193, Fig. 3 inset (cfd/config/waveform_LAD_Chiastra2013_caseA.csv).")

# 10 flow field comparison
s = new_slide("Simulation setup: flow next to the struts", "At peak flow, a rounded strut with a fillet lets blood glide over it instead of stalling beside it",
              "Both panels are the same slice through two struts at the moment of peak flow. Next to the bare strut there are dark pockets of nearly still blood. H2's curved shape and base ramp keep the paths of the blood closer to the strut surface.")
for i, (d, lab) in enumerate([("bare", "Bare (square edges)"), (H2, "H2 big rounded + big fillet")]):
    y = 1.95 + i * 2.45
    text(s, lab, 0.6, y, 4, 0.35, size=14, bold=True, color=INK)
    picture(s, os.path.join(FIG, f"flow_nearwall_{d}.png"), 0.6, y + 0.38, w=7.6)
im = Image.open(os.path.join(FIG, "flow_nearwall_colorbar.png")); cbp = os.path.join(TMP, "cbar.png"); im.save(cbp)
picture(s, cbp, 8.35, 2.33, h=4.4)
text(s, "fast: 8 cm/s", 8.88, 2.3, 1.1, 0.3, size=10.5, color=MUTE)
text(s, "still: 0 cm/s", 8.88, 6.5, 1.1, 0.3, size=10.5, color=MUTE)
card(s, 10.0, 1.95, 2.73, 4.8, "How to read it", [
    "Blood flows left to right. The artery wall is at the top and the struts are white.",
    "Black next to the bare struts means blood that has nearly stopped. Platelets have more time to stick there.",
    "Height is stretched 4 times."], size=12.5)
source(s, "Frames: cfd/results/3_lad_waveform/platelet_comparison_medium_lad/<design>/frame_peak_flow.png, near-wall panel, a slice 30 degrees around the artery.")

# 11 platelet result
s = new_slide("Result 1: platelets", "Every smoothed strut cut platelet sticking by 38 to 47% compared with the bare strut",
              "Bars are the average over five platelet runs and the black lines show one standard deviation. All five smoothed designs are well below bare, with p-values of 0.001 or smaller. T2 is left out here: its platelet count is not reliable (see the limitations slide).")
D6 = ["bare", F1, F2, H1, R2, H2]
cats = [f"{SHORT[d]}\n" + ("" if d == "bare" else sgn(red[d])) for d in D6]
cols = [GREY] + [BLUE] * 5
vals = [round(summ.loc[d, "adhered_mean"]) for d in D6]; sds = [round(summ.loc[d, "adhered_sd"]) for d in D6]
ch = bar_chart(s, (0.5, 2.0, 6.2, 4.75), cats, vals, cols, "#,##0", "Platelets stuck to the stent slice", 0, 8000, 2000, sd=sds, size=12)
ch.has_title = True; ch.chart_title.text_frame.text = "Platelets stuck per stent slice"; ch.chart_title.text_frame.paragraphs[0].runs[0].font.size = Pt(14); ch.chart_title.text_frame.paragraphs[0].runs[0].font.bold = True
sheet(f"Slide {len(prs.slides)} platelets per stent", pd.DataFrame({"Design": [LONG[d] for d in D6], "Mean of 5 runs": vals, "Standard deviation": sds,
      "Change vs bare, %": [round(red[d], 1) for d in D6], **{f"Run {k + 1}": [round(SEED[d][k]) for d in D6] for k in range(5)}}), "Source: cfd/results/3_lad_waveform/new_designs_medium_lad/summary.csv; runs from summary.json per seed")
dv = [round(summ.loc[d, "density_mean"]) for d in D6]; dsd = [round(summ.loc[d, "density_sd"]) for d in D6]
dred = {d: pct(summ.loc[d, "density_mean"], B.density_mean) for d in D6}
cats2 = [f"{SHORT[d]}\n" + ("" if d == "bare" else sgn(dred[d])) for d in D6]
ch = bar_chart(s, (6.75, 2.0, 6.1, 4.75), cats2, dv, cols, "#,##0", "Platelets per square millimetre of stent surface", 0, 2500, 500, sd=dsd, size=12)
ch.has_title = True; ch.chart_title.text_frame.text = "Per square millimetre of stent surface"; ch.chart_title.text_frame.paragraphs[0].runs[0].font.size = Pt(14); ch.chart_title.text_frame.paragraphs[0].runs[0].font.bold = True
sheet(f"Slide {len(prs.slides)} platelets per mm2", pd.DataFrame({"Design": [LONG[d] for d in D6], "Mean of 5 runs": dv, "Standard deviation": dsd, "Change vs bare, %": [round(dred[d], 1) for d in D6]}),
      "Source: cfd/results/3_lad_waveform/new_designs_medium_lad/summary.csv (density_mean, density_sd)")
source(s, "Error bars: ±1 standard deviation over 5 platelet runs. P-values (Welch t-test against bare): F1 0.0007, F2 0.0008, H1 0.001, R2 0.0006, H2 0.0013.")

# 12 seed spread
s = new_slide("Result 2: how sure are we?", "The smoothed designs are statistically tied with each other on platelets",
              "Each dot is one platelet run. Runs of the same design differ by 11 to 18 percent just from random chance in the platelet model, so differences smaller than about 25 percent between designs are not meaningful.")
cd = CategoryChartData(); cd.categories = [SHORT[d] for d in D6]
for k in range(5): cd.add_series(f"Run {k + 1}", [round(SEED[d][k]) for d in D6], number_format="#,##0")
gf = s.shapes.add_chart(XL_CHART_TYPE.LINE_MARKERS, Inches(0.5), Inches(2.0), Inches(6.6), Inches(4.75), cd); ch = gf.chart; style(ch, legend=True, size=12)
shades = ["1D2330", "2F5D8A", "5C84AD", "8FADC9", "C0D0E1"]
for k, ser in enumerate(ch.plots[0].series):
    ser.smooth = False; ser.format.line.fill.background(); ser.marker.style = XL_MARKER_STYLE.CIRCLE; ser.marker.size = 10
    fill(ser.marker.format, shades[k]); ser.marker.format.line.color.rgb = rgb("FFFFFF")
axis(ch.value_axis, "Platelets stuck to the stent slice", 0, 9000, 1000, fmt="#,##0"); cat_axis(ch); ch.legend.position = XL_LEGEND_POSITION.BOTTOM
rows = [("R2 vs F2", R2, F2), ("H2 vs H1", H2, H1), ("H1 vs F1", H1, F1), ("F2 vs F1", F2, F1), ("H2 vs F2", H2, F2)]
def cmp(a_, b_, metric="adhered"):
    try:
        r = pval(a_, b_, metric); return r.diff_pct, r.ci95_lo_pct, r.ci95_hi_pct, r.welch_p
    except KeyError:
        r = pval(b_, a_, metric); m1, m0 = summ.loc[a_], summ.loc[b_]
        key = "adhered_mean" if metric == "adhered" else "density_mean"
        return pct(m1[key], m0[key]), np.nan, np.nan, r.welch_p
card(s, 7.4, 2.0, 5.33, 4.75, "Design against design", "", size=13)
tbl = s.shapes.add_table(len(rows) + 1, 3, Inches(7.62), Inches(2.55), Inches(4.9), Inches(2.6)).table
tbl.columns[0].width = Inches(1.6); tbl.columns[1].width = Inches(1.9); tbl.columns[2].width = Inches(1.4)
hdr = ["Comparison", "Difference in platelets", "p-value"]
pw_rows = []
for j, hname in enumerate(hdr):
    c = tbl.cell(0, j); c.text = hname
for i, (lab, a_, b_) in enumerate(rows, start=1):
    dpc, lo, hi, p = cmp(a_, b_)
    pw_rows.append([lab, round(dpc, 1), round(p, 3)])
    for j, v in enumerate([lab, sgn(dpc), f"{p:.2f}"]): tbl.cell(i, j).text = v
for i in range(len(rows) + 1):
    for j in range(3):
        c = tbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = rgb("EDEAE3" if i == 0 else "FFFFFF")
        c.margin_left = c.margin_right = Inches(0.08)
        for p_ in c.text_frame.paragraphs:
            for r in p_.runs: r.font.size = Pt(12.5); r.font.name = SANS; r.font.bold = i == 0; r.font.color.rgb = rgb(INK)
tblxml = tbl._tbl; tblxml.tblPr.set("bandRow", "0"); tblxml.tblPr.set("firstRow", "1")
sheet(f"Slide {len(prs.slides)} runs per design", pd.DataFrame({"Design": [LONG[d] for d in D6], **{f"Run {k + 1}": [round(SEED[d][k]) for d in D6] for k in range(5)}}), "Platelets stuck per stent slice, 5 runs")
sheet(f"Slide {len(prs.slides)} design vs design", pd.DataFrame(pw_rows, columns=["Comparison", "Difference in platelets stuck, %", "Welch p-value"]), "Source: cfd/results/3_lad_waveform/new_designs_medium_lad/pairwise.csv and seeds_medium_lad/seeds_pairwise.csv")
text(s, "None of these differences is statistically significant (all p > 0.2). Per square millimetre of stent, H1 and H2 have about 22% fewer platelets than F2 (p = 0.014 and 0.022).",
     7.62, 5.3, 4.9, 1.3, size=12.5, line=1.1)
source(s, "Run-to-run spread (coefficient of variation): 11 to 18% per design. Five runs share one flow solution, so the spread measures the platelet model's randomness only.")

# 13 wall flow
s = new_slide("Result 3: blood flow at the wall", "H2 leaves the least slow-moving blood of the designs we can fully trust",
              "Slow-flow area counts every bit of artery wall and strut surface where the wall shear stress averages under 0.4 pascals. Backwards flow is the volume of blood moving the wrong way. T2's flow numbers are trustworthy even though its platelet count is not, but its top is 6 µm lower, which helps it.")
ls = [round(summ.loc[d, "lowWSS_wall_plus_stent_mm2"], 2) for d in DES]
colsF = [GREY, BLUE, BLUE, BLUE, BLUE, RED, "C7CDD4"]
ch = bar_chart(s, (0.5, 2.0, 6.2, 4.75), [f"{SHORT[d]}\n" + ("" if d == "bare" else sgn(lowshear[d])) for d in DES], ls, colsF, "0.0", "Slow-flow area, square millimetres", 0, 4, 1, size=12, label_fmt="0.00")
ch.has_title = True; ch.chart_title.text_frame.text = "Slow-flow area on wall and struts"; ch.chart_title.text_frame.paragraphs[0].runs[0].font.size = Pt(14); ch.chart_title.text_frame.paragraphs[0].runs[0].font.bold = True
rc = [round(100 + recirc[d]) for d in DES]
ch = bar_chart(s, (6.75, 2.0, 6.1, 4.75), [SHORT[d] for d in DES], rc, colsF, "0", "Backwards-flow volume, % of bare", 0, 120, 20, size=12, label_fmt='0"%"')
ch.has_title = True; ch.chart_title.text_frame.text = "Backwards flow, compared with bare"; ch.chart_title.text_frame.paragraphs[0].runs[0].font.size = Pt(14); ch.chart_title.text_frame.paragraphs[0].runs[0].font.bold = True
sheet(f"Slide {len(prs.slides)} wall flow", pd.DataFrame({"Design": [LONG[d] for d in DES], "Slow-flow area wall + strut, mm2": ls, "Change vs bare, %": [round(lowshear[d], 1) for d in DES],
      "Backwards-flow volume, mm3": [summ.loc[d, "recirc_mm3"] for d in DES], "Backwards flow, % of bare": rc, "Average wall shear stress, Pa": [summ.loc[d, "wall_TAWSS_Pa"] for d in DES],
      "Exposed wall under 0.4 Pa, %": [summ.loc[d, "wall_lowWSS_pct"] for d in DES]}), "Source: cfd/results/3_lad_waveform/new_designs_medium_lad/summary.csv")
source(s, f"H2: average wall shear 0.750 Pa (bare 0.638), {summ.loc[H2, 'wall_lowWSS_pct']:.1f}% of exposed wall under 0.4 Pa (bare 23.0%), 79% less backwards flow. Pale bar: T2, platelet count unreliable.")

# 14 wall maps
s = new_slide("Result 3, seen on the wall", "The red slow-flow bands beside the struts are thinnest for F2, H2 and T2",
              "Each map is the artery wall in the simulated slice, unrolled flat. Red marks wall where blood moves slowly along it. H2's wide fillet covers more of the wall (21% against 12% for H1), so part of its gain comes from covering wall, which is why the combined wall plus strut number on the last slide is the fair comparison.")
picture(s, trimmed("wss_maps_all.png"), 0.6, 1.95, fit=(9.0, 4.95))
card(s, 9.85, 1.95, 2.88, 4.8, "How to read it", [
    "The artery wall in the simulated slice, unrolled flat. Blood flows left to right.",
    [("Red: ", {"bold": True, "color": RED}), "slow flow along the wall (shear under 0.4 Pa)."],
    [("Blue: ", {"bold": True, "color": BLUE}), "faster flow; darker is faster."],
    [("Dark grey: ", {"bold": True}), "the stent struts."]], size=12.5)

# 15 deposition maps
s = new_slide("Result 1, seen on the stent", "Platelets pile up on the strut bends that face the oncoming blood, and far fewer stick to smoothed struts",
              "Red dots are where simulated platelets stuck during two heartbeats in run 1. The bends on the upstream side of each ring collect the most, because blood hits them head on and then slows.")
picture(s, trimmed("deposition_3.png"), 0.6, 1.95, fit=(12.13, 5.0))

# 16 metal vs benefit
s = new_slide("Result 4: metal against benefit", "F2 and R2 get the platelet benefit with less metal; H2 adds 7% metal for the best wall flow",
              "Less metal can make a strut weaker. F2 removes 40% of the metal and R2 removes 9%. H1 and H2 add metal because of their fillets. The strength test on the next three slides checks what each shape costs or gains.")
def scatter(box_in, yvals, ytitle, title, mn, mx, unit, sheetname):
    cd = XyChartData()
    for d in D6:
        sr = cd.add_series(LONG[d]); sr.add_data_point(summ.loc[d, "metal_change_pct"], yvals[d])
    gf = s.shapes.add_chart(XL_CHART_TYPE.XY_SCATTER, *[Inches(v) for v in box_in], cd); ch = gf.chart; style(ch, size=12)
    for d, ser in zip(D6, ch.plots[0].series):
        ser.format.line.fill.background(); ser.marker.style = XL_MARKER_STYLE.CIRCLE; ser.marker.size = 13
        c_ = GREY if d == "bare" else (RED if d == H2 else BLUE); fill(ser.marker.format, c_); ser.marker.format.line.color.rgb = rgb("FFFFFF")
        pt = ser.points[0]; tf = pt.data_label.text_frame; tf.text = SHORT[d]
        r = tf.paragraphs[0].runs[0]; r.font.size = Pt(13); r.font.bold = True; r.font.color.rgb = rgb(INK)
        pt.data_label.position = XL_LABEL_POSITION.LEFT if d in (H1, F1) else XL_LABEL_POSITION.RIGHT
    axis(ch.value_axis, ytitle, mn, mx, unit, fmt='0"%"'); axis(ch.category_axis, "Metal compared with bare, %", -45, 15, 15, grid=False, fmt='0"%"')
    ch.value_axis.crosses = XL_AXIS_CROSSES.MINIMUM; ch.category_axis.crosses = XL_AXIS_CROSSES.MINIMUM
    ch.has_title = True; ch.chart_title.text_frame.text = title; ch.chart_title.text_frame.paragraphs[0].runs[0].font.size = Pt(14); ch.chart_title.text_frame.paragraphs[0].runs[0].font.bold = True
    sheet(sheetname, pd.DataFrame({"Design": [LONG[d] for d in D6], "Metal vs bare, %": [summ.loc[d, "metal_change_pct"] for d in D6], ytitle: [round(yvals[d], 1) for d in D6]}),
          "Source: cfd/results/3_lad_waveform/new_designs_medium_lad/summary.csv")
scatter((0.5, 2.0, 6.2, 4.75), red, "Change in platelets stuck, %", "Platelets stuck", -60, 10, 10, f"Slide {len(prs.slides)} metal vs platelets")
scatter((6.75, 2.0, 6.1, 4.75), lowshear, "Change in slow-flow area, %", "Slow-flow area on wall and struts", -60, 10, 10, f"Slide {len(prs.slides)} metal vs slow flow")
source(s, "Lower is better on both charts. Metal change is the strut volume compared with the bare strut. T2 (60% less metal) is left out because its platelet count is unreliable.")

STRENGTH_HEADLINE = "Base fillets make the strut much stronger; tapered edges make it much weaker"
CS_MAX = 250
STRENGTH_SOURCE = ("Stiffness, kilopascals per 1% squeeze: bare 18.4, F1 17.0, F2 4.5, H1 33.2, R2 14.8, H2 60.2, T2 3.1. "
                   "Mesh check on bare: crush resistance 93.7, 92.7 and 91.4 kilopascals on the coarse, standard and fine meshes.")
# 17 strength test setup
s = new_slide("Strength test: setup", "A computer stress test bends one crown of the stent the way crimping, expanding and the artery bend it",
              "Each design's cross-section was swept along one crown of the real stent pattern and loaded in four steps: crimp onto the balloon, expand, let go, then squeeze. "
              "The metal is the cobalt-chromium alloy used for stents (L605). The same crown, loads and mesh settings were used for every design, so only the cross-section differs.")
picture(s, trimmed("crown_unit.png"), 0.6, 1.95, fit=(4.6, 3.2))
caption(s, "One ring of the stent, unrolled flat. The red piece (half a crown, one straight arm, half a crown) repeats all around the ring, so testing it tests the ring.", 0.6, 5.2, 4.6, 0.9, size=11)
picture(s, trimmed("crown_sections.png"), 5.45, 1.95, fit=(7.3, 1.0))
caption(s, "The seven cross-sections as in the blood-flow model: 100 µm tall and 100 µm wide, with the fillets of H1 and H2 widening the base", 5.45, 3.0, 7.3, 0.3, size=11)
card(s, 5.45, 3.45, 3.55, 3.3, "Four loading steps", [
    "Crimp: squeeze the ring from 3.2 to 2.0 mm across.",
    "Expand: open it to 3.5 mm, as a balloon would.",
    "Let go: the springback is the recoil.",
    "Squeeze 10%: the pressure needed is the crush resistance."], size=12.5)
card(s, 9.18, 3.45, 3.55, 3.3, "Metal and method", [
    "Cobalt-chromium L605: stiffness 243 gigapascals, starts to bend for good at 552 megapascals, breaks at 1,103 megapascals.",
    "CalculiX finite element solver with large bending and permanent (plastic) bending.",
    "Mesh check on bare: results changed by less than 2%."], size=12.5, label_color=BLUE)
source(s, "Material: Hashim et al. 2022 (stiffness), Minitubes L605 stent tubing data sheet (yield and tensile strength). Approach after Migliavacca et al. 2002 and Etave et al. 2001.")

# 18 strength results
s = new_slide("Result 5: strength", STRENGTH_HEADLINE,
              "Crush resistance is the outside pressure needed to squeeze the expanded stent by 10% of its diameter, worked out from the force on one crown. Recoil is how much the stent springs back after the balloon lets go. "
              "Tapering the strut edges removes the metal that resists bending at the crown, so F2 and T2 lose most of their strength. The base fillets in H1 and H2 widen the strut where it bends, so they gain strength.")
SD = DES
cs = [round(strg.loc[d, "radial_strength_kPa"]) for d in SD]
csv_ = {d: strg.loc[d, "radial_strength_vs_bare_pct"] for d in SD}
colS = [GREY if d == "bare" else (RED if csv_[d] < -50 else BLUE) for d in SD]
ch = bar_chart(s, (0.5, 2.0, 6.2, 4.75), [f"{SHORT[d]}\n" + ("" if d == "bare" else sgn(csv_[d])) for d in SD], cs, colS, "0", "Crush resistance, kilopascals", 0, CS_MAX, 50, size=12)
ch.has_title = True; ch.chart_title.text_frame.text = "Crush resistance at 10% squeeze"; ch.chart_title.text_frame.paragraphs[0].runs[0].font.size = Pt(14); ch.chart_title.text_frame.paragraphs[0].runs[0].font.bold = True
rec = [round(strg.loc[d, "recoil_pct"], 1) for d in SD]
ch = bar_chart(s, (6.75, 2.0, 6.1, 4.75), [SHORT[d] for d in SD], rec, [GREY] + [BLUE] * 6, "0.0", "Recoil, % of diameter", 0, 7, 1, size=12)
ch.has_title = True; ch.chart_title.text_frame.text = "Springback after the balloon lets go"; ch.chart_title.text_frame.paragraphs[0].runs[0].font.size = Pt(14); ch.chart_title.text_frame.paragraphs[0].runs[0].font.bold = True
sheet(f"Slide {len(prs.slides)} strength", pd.DataFrame({"Design": [LONG[d] for d in SD], "Crush resistance at 10% squeeze, kPa": cs, "Change vs bare, %": [csv_[d] for d in SD],
      "Recoil, %": rec, "Stiffness, kPa per 1% squeeze": [strg.loc[d, "radial_stiffness_kPa_per_pct"] for d in SD], "Metal vs bare, %": [strg.loc[d, "metal_vs_bare_pct"] for d in SD]}),
      "Source: cfd/results/4_structural/strength/summary.csv (one crown unit, L605 cobalt-chromium, CalculiX)")
source(s, STRENGTH_SOURCE)

# 19 strength on the crown
s = new_slide("Result 5, seen on the crown", "The crown tip is where the metal bends for good, and where a weak shape would crack first",
              "Each map looks down on half a crown after expansion. Dark means the metal has been stretched for good. In every design the permanent stretch is packed into the tip of the crown. "
              "The single highest value is above what this alloy can stretch before breaking in every design, which reflects the tight crown and severe load history used here; the share of metal past that point is tiny and is compared between designs, not read as a prediction of cracking.")
picture(s, trimmed("crown_strain_maps.png"), 0.6, 1.95, fit=(12.13, 3.2))
card(s, 0.6, 5.3, 6.0, 1.5, "What the maps show", "Permanent stretch is concentrated in the crown tip. The tapered shapes (F2, T2) bend at a thinner tip with less metal working, which is why they are so much weaker.", size=12.5)
card(s, 6.83, 5.3, 5.9, 1.5, "How sure are we?", "Crush resistance, stiffness and recoil changed by less than 2% across a coarser, the standard and a finer mesh. The single highest stretch value depends on the mesh and is not used to rank designs.", size=12.5, label_color=BLUE)
source(s, "Permanent (plastic) strain after the expansion step, highest value through the strut thickness at each point. Per-run summaries: cfd/strength/runs (raw solver output not kept); tables and write-up: cfd/results/4_structural/strength/.")

# 17 which design
s = new_slide("Conclusion", "H2 is the best all-round design: the least slow flow, as few platelets as any, and the strongest strut",
              "The hypothesis is supported in the model: every smoothed shape cut platelet sticking and slow wall flow. The smoothed designs tie on platelets, so the choice comes down to wall flow and strength. The strength test shows that the light designs pay for their metal savings: F2 and T2 lose most of their crush resistance, while the fillets in H1 and H2 add a lot of it.")
hdr = ["Design", "Platelets stuck vs bare", "Slow-flow area vs bare", "Crush resistance vs bare", "Metal vs bare", "Takeaway"]
data = [(F1, "Keeps most of the strength, but leaves most slow flow"), (F2, "Big flow gain, but loses most of its strength"), (H1, "Fewest platelets per square millimetre; much stronger"),
        (R2, "Lowest average platelets; keeps about 80% of the strength"), (H2, "Best wall flow and about 2.5 times the strength"), (T2, "Best flow numbers, but weakest strut; platelet count unreliable")]
tbl = s.shapes.add_table(len(data) + 1, 6, Inches(0.6), Inches(2.1), Inches(12.13), Inches(4.2)).table
for j, wdt in enumerate([2.45, 1.6, 1.6, 1.7, 1.25, 3.53]): tbl.columns[j].width = Inches(wdt)
rows_out = []
for j, hname in enumerate(hdr): tbl.cell(0, j).text = hname
for i, (d, take) in enumerate(data, start=1):
    vals_ = [LONG[d], "not reliable" if d == T2 else sgn(red[d]), sgn(lowshear[d]), sgn(strg.loc[d, "radial_strength_vs_bare_pct"]), sgn(summ.loc[d, "metal_change_pct"]), take]
    rows_out.append(vals_)
    for j, v in enumerate(vals_): tbl.cell(i, j).text = v
for i in range(len(data) + 1):
    for j in range(6):
        c = tbl.cell(i, j); c.fill.solid(); c.fill.fore_color.rgb = rgb("EDEAE3" if i == 0 else ("FBEDEC" if data[i - 1][0] == H2 else "FFFFFF"))
        c.margin_left = c.margin_right = Inches(0.1); c.vertical_anchor = MSO_ANCHOR.MIDDLE
        for p_ in c.text_frame.paragraphs:
            for r in p_.runs:
                r.font.size = Pt(12.5); r.font.name = SANS; r.font.bold = (i == 0) or (i > 0 and data[i - 1][0] == H2 and j == 0)
                r.font.color.rgb = rgb(RED if (i > 0 and ((data[i - 1][0] == T2 and j == 1) or (j == 3 and strg.loc[data[i - 1][0], "radial_strength_vs_bare_pct"] < -50))) else INK)
tbl._tbl.tblPr.set("bandRow", "0")
sheet(f"Slide {len(prs.slides)} summary", pd.DataFrame(rows_out, columns=hdr), "Platelets: mean of 5 runs. Slow-flow area: wall plus strut under 0.4 Pa. Source: summary.csv")
source(s, "Crush resistance: the outside pressure needed to squeeze the expanded stent by 10%, from the computer strength test of one crown. A bench crush test of real stents would confirm it.")

# 18 limitations
s = new_slide("Limitations", "What this model cannot tell us yet",
              "T2's platelet count is about ten times every other design on all five runs. That is consistent, so it is not chance, but the checks point to the platelet tracking code rather than real biology. Its flow results come from OpenFOAM and are fine.")
card(s, 0.6, 2.05, 6.0, 2.75, "T2's platelet count is not reliable", [
    "About 10 times as many platelets as any other design (39,500), on all 5 runs.",
    "The flow next to T2 is not slower, and its surface matches the design to about 1 µm.",
    "Free platelets pile up in the stent region instead of leaving, which points to the tracking code and this low, gently sloped shape."], size=14)
card(s, 6.83, 2.05, 5.9, 2.75, "Only one mesh size", [
    "All of these runs use the medium mesh. No fine-mesh check has been done for them.",
    "The platelet counts have never been checked on a second mesh.",
    "The mesh checker flagged a few distorted cells in 6 of the 7 meshes."], size=14)
card(s, 0.6, 5.0, 6.0, 1.75, "The strength test is simplified", "One crown, laid flat, with no balloon or artery, and alloy values from data sheets. The highest stretch at the crown tip passes the breaking point in every design, so it is compared, not read as a crack prediction.", size=12.5)
card(s, 6.83, 5.0, 5.9, 1.75, "A simplified model", "One heartbeat waveform, a rigid artery, a 120-degree slice, and a platelet model not yet compared with lab data. Five runs measure only the platelet model's randomness.", size=14)

# 19 next steps
s = new_slide("Future steps", "Next: check the mesh, fix the T2 platelet count, strengthen the light designs, then test real surfaces in a flow chamber",
              "The first two steps make the computer results more trustworthy. The last two move the project from the computer to physical testing, which was the plan for the later phases of the project.")
steps2 = [("1", "Fine-mesh check", "Rerun bare, F2 and H2 on a finer mesh and confirm the platelet and wall-flow differences hold."),
          ("2", "Fix the T2 platelet count", "Find why platelets pile up near T2's low sloped struts, fix the tracking code, and rerun T2's five runs."),
          ("3", "Strengthen the light designs", "Widen R2 and F2 until their crush resistance matches bare, rerun their blood flow, then test a whole stent with a balloon and a flat-plate crush."),
          ("4", "Lab flow test", "3D-print strut-shaped ridges on a flat plate, copy them into a biodegradable stent polymer (PLGA), run blood or platelets over them in a flow chamber, and count what sticks.")]
for i, (n, title, body) in enumerate(steps2):
    x = 0.6 + i * 3.08
    box(s, x, 2.15, 2.88, 3.55)
    text(s, n, x + 0.22, 2.3, 0.6, 0.7, size=34, font=SERIF, color=RED)
    text(s, title, x + 0.22, 3.1, 2.45, 0.7, size=16, color=INK, bold=True, line=1.05)
    text(s, body, x + 0.22, 3.85, 2.45, 2.7, size=13, line=1.12)
card(s, 0.6, 5.85, 12.13, 0.95, "After that, from the research plan", "Bacterial attachment and biofilm tests on the same polymer surfaces, against a flat control.", size=13.5)

# 20 references
s = new_slide("Sources and files", "Sources, methods and where to find everything")
bullets(s, [
    "Jiménez J.M., Davies P.F. Hemodynamically driven stent strut design. Annals of Biomedical Engineering 2009;37(8):1483. doi:10.1007/s10439-009-9719-9 (PMC2819751). Strut shapes of commercial stents (Table 1) and stent numbers.",
    "Chiastra C. et al. J R Soc Interface 2013;10:20130193. Left anterior descending artery waveform (Figure 3 inset, case A), digitized.",
    "Cho and Kensey 1991: Carreau blood viscosity values (as cited in cfd/README.md).",
    "Sorensen et al. 1999: platelet adhesion and activation rates used by the platelet model (as cited in the results write-ups).",
    "OpenFOAM v2406 (opencfd): snappyHexMesh, checkMesh, pimpleFoam. CalculiX 2.21 and gmsh 4.15 for the strength test.",
    "Strength test approach: Migliavacca F. et al. J Biomech 2002;35:803 and Etave F. et al. J Biomech 2001;34:1065 (finite element tests of stent recoil and crush resistance).",
    "Cobalt-chromium L605: stiffness 243 gigapascals from Hashim V. et al. Appl Bionics Biomech 2022:7232809; yield 552 and tensile strength 1,103 megapascals from the Minitubes L605 stent tubing data sheet (annealed).",
    "Results: cfd/results/3_lad_waveform/new_designs_medium_lad/, cfd/results/3_lad_waveform/seeds_medium_lad/ and cfd/results/4_structural/strength/ on the lad-waveform-medium-results branch.",
    "Deck: deck/build_deck.py, deck/make_figures.py and deck/make_strength_figures.py; chart numbers in deck/DentiFlow_deck_figure_data.xlsx (and inside each chart: right-click, Edit Data)."],
    0.6, 1.95, 12.1, 5.0, size=12.5, gap=6)

# ------------------------------------------------------------------ save + fix the parts that trigger PowerPoint's repair prompt
wb.save(XLSX)
tmp = OUT + ".tmp"; prs.save(tmp)
VIEW = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<p:viewPr xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main">'
        '<p:normalViewPr><p:restoredLeft sz="15620"/><p:restoredTop sz="94660"/></p:normalViewPr><p:gridSpacing cx="76200" cy="76200"/></p:viewPr>')
with zipfile.ZipFile(tmp) as zi, zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as zo:
    for it in zi.infolist():
        data = zi.read(it.filename)
        if it.filename == "ppt/viewProps.xml": data = VIEW.encode()
        if re.match(r"ppt/charts/chart\d+\.xml$", it.filename):  # python-pptx can write negative axis ids, which the schema rejects
            data = re.sub(rb'(<c:(?:axId|crossAx) val=")-(\d+)"', rb'\g<1>\2"', data)
        zo.writestr(it, data)
os.remove(tmp)
print("wrote", OUT, "with", len(prs.slides), "slides, and", XLSX)
