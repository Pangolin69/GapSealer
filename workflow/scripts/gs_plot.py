"""Coverage plots in the KASVIO layout (1200 x 360 canvas, vector PDF written in plain Python)."""
import json
import zlib

REGION_COLOURS = {"LSC": "#dbe8f5", "IRb": "#f6e3c8", "SSC": "#dff0dc", "IRa": "#f6e3c8"}
def nice_ticks(ymax):
    for step in (1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000):
        if ymax / step <= 5:
            break
    return [step * i for i in range(int(ymax // step) + 1)]


def build_plot(sample, seq, depth, regions, notes, mean_called):
    L = len(seq)
    W, H = 1200, 360
    ml, mr, mt, mb = 70, 20, 50, 80
    pw, ph = W - ml - mr, H - mt - mb
    nbins = min(pw, L)
    width = L / nbins
    bins, masked = [], []
    for b in range(nbins):
        lo, hi = int(b * width), max(int((b + 1) * width), int(b * width) + 1)
        bins.append(sum(depth[lo:hi]) / (hi - lo))
        masked.append("N" in seq[lo:hi])
    called = sorted(d for d, c in zip(depth, seq) if c != "N")
    p99 = called[int(0.99 * (len(called) - 1))] if called else 1
    med = called[len(called) // 2] if called else 1
    ymax = max(min(p99 * 1.15, 4 * med), 5)   # collapsed repeats (e.g. accD) would otherwise flatten the plot
    yt = nice_ticks(ymax)
    ymax = max(ymax, yt[-1])
    x = lambda pos: ml + pw * pos / L
    y = lambda v: mt + ph - ph * min(v, ymax) / ymax

    ops = [("rect", 0, 0, W, H, "#ffffff", 1.0)]
    for r, (s, e) in regions.items():
        ops.append(("rect", x(s), mt, x(e) - x(s), ph, REGION_COLOURS.get(r, "#eeeeee"), 1.0))
        ops.append(("text", (x(s) + x(e)) / 2, mt - 8, r, 12, "middle", "#444444", False, 0))
    b = 0
    while b < nbins:
        if masked[b]:
            e = b
            while e < nbins and masked[e]:
                e += 1
            ops.append(("rect", ml + pw * b / nbins, mt + ph + 4, max(pw * (e - b) / nbins, 0.8), 6, "#888888", 1.0))
            b = e
        else:
            b += 1
    for t in yt:
        ops.append(("line", ml, y(t), ml + pw, y(t), "#cccccc", 0.6, None))
        ops.append(("text", ml - 6, y(t) + 4, f"{t:g}", 12, "end", "#333333", False, 0))
    pts = [(x(0), y(0))] + [(ml + pw * (b + 0.5) / nbins, y(v)) for b, v in enumerate(bins)] + [(x(L), y(0))]
    ops.append(("poly", pts, "#2b6cb0", 0.55, "#1d4f86", 0.8))
    if mean_called > 0:
        ops.append(("line", ml, y(mean_called), ml + pw, y(mean_called), "#c53030", 1.0, (5, 4)))
        label = f"mean {mean_called:.1f}x"
        lw, ly = text_width(label, 12, True) + 8, y(mean_called) - 5
        ops.append(("rect", ml + pw - 4 - lw, ly - 13, lw, 17, "#ffffff", 0.85))
        ops.append(("text", ml + pw - 8, ly, label, 12, "end", "#c53030", True, 0))
    ops.append(("line", ml, mt + ph, ml + pw, mt + ph, "#333333", 1.0, None))
    step = 10000 if L <= 200000 else 20000
    if L < 30000:
        step = 1000 if L < 8000 else 5000
    for k in range(0, L + 1, step):
        ops.append(("line", x(k), mt + ph, x(k), mt + ph + 14, "#333333", 1.0, None))
        ops.append(("text", x(k), mt + ph + 28, f"{k / 1000:g}", 12, "middle", "#333333", False, 0))
    ops.append(("text", ml + pw / 2, H - 18, f"Position (kb), full length {L / 1000:.1f} kb", 12, "middle",
                "#333333", False, 0))
    ops.append(("text", 18, mt + ph / 2, "Read depth", 12, "middle", "#333333", False, 90))
    ops.append(("text", ml, 22, sample, 15, "start", "#111111", True, 0))
    caption = "grey bars = N (masked)" + (f"; {notes}" if notes else "")
    if ymax < max(bins + [0]):
        caption += f"; depth axis capped at {ymax:.1f}x"
    ops.append(("text", ml + pw, 22, caption, 12, "end", "#555555", False, 0))
    return W, H, ops


_HELV = [278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556, 556,
         556, 556, 556, 556, 556, 556, 278, 278, 584, 584, 584, 556, 1015, 667, 667, 722, 722, 667, 611, 778,
         722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 278,
         278, 278, 469, 556, 333, 556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556,
         556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584]


def text_width(txt, size, bold=False):
    w = sum(_HELV[ord(c) - 32] if 32 <= ord(c) <= 126 else 556 for c in txt)
    return w * size / 1000 * (1.06 if bold else 1.0)


def _rgb(hexcol):
    h = hexcol.lstrip("#")
    return " ".join(f"{int(h[i:i + 2], 16) / 255:.3f}" for i in (0, 2, 4))


def _pdf_page(W, H, ops, alphas):
    c = []
    for op in ops:
        k = op[0]
        if k == "rect":
            _, x0, y0, w, h, fill, alpha = op
            c.append(f"q /{alphas[(alpha, 1.0)]} gs {_rgb(fill)} rg {x0:.2f} {H - y0 - h:.2f} {w:.2f} {h:.2f} re f Q")
        elif k == "line":
            _, x1, y1, x2, y2, col, lw, dash = op
            d = f"[{dash[0]} {dash[1]}] 0 d " if dash else ""
            c.append(f"q {d}{_rgb(col)} RG {lw} w {x1:.2f} {H - y1:.2f} m {x2:.2f} {H - y2:.2f} l S Q")
        elif k == "poly":
            _, pts, fill, alpha, stroke, lw = op
            path = f"{pts[0][0]:.2f} {H - pts[0][1]:.2f} m " + " ".join(f"{a:.2f} {H - b:.2f} l" for a, b in pts[1:])
            c.append(f"q /{alphas[(alpha, 1.0)]} gs {_rgb(fill)} rg {_rgb(stroke)} RG {lw} w 1 j {path} h b Q")
        elif k == "text":
            _, x0, y0, txt, size, anc, col, bold, rot = op
            tw = text_width(txt, size, bold)
            shift = {"start": 0, "middle": tw / 2, "end": tw}[anc]
            t = txt.encode("latin-1", "replace").decode("latin-1")
            t = t.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
            font = "F2" if bold else "F1"
            tm = f"0 1 -1 0 {x0:.2f} {H - y0 - shift:.2f}" if rot == 90 else f"1 0 0 1 {x0 - shift:.2f} {H - y0:.2f}"
            c.append(f"BT /{font} {size} Tf {_rgb(col)} rg {tm} Tm ({t}) Tj ET")
    return "\n".join(c)


def write_pdf(path, pages, scale=0.6):
    alphas = {}
    for _W, _H, ops in pages:
        for op in ops:
            if op[0] in ("rect", "poly"):
                alphas.setdefault((op[6] if op[0] == "rect" else op[3], 1.0), f"A{len(alphas)}")
    objs = {}
    objs[3] = b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>"
    objs[4] = b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>"
    gs = " ".join(f"/{name} << /Type /ExtGState /ca {a} /CA {s} >>" for (a, s), name in alphas.items())
    objs[5] = f"<< /Font << /F1 3 0 R /F2 4 0 R >> /ExtGState << {gs} >> >>".encode()
    kids, n = [], 6
    for W, H, ops in pages:
        stream = zlib.compress(f"{scale} 0 0 {scale} 0 0 cm\n{_pdf_page(W, H, ops, alphas)}".encode("latin-1"))
        objs[n + 1] = (f"<< /Length {len(stream)} /Filter /FlateDecode >>\nstream\n".encode() + stream + b"\nendstream")
        objs[n] = (f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {W * scale:.2f} {H * scale:.2f}] "
                   f"/Resources 5 0 R /Contents {n + 1} 0 R >>").encode()
        kids.append(f"{n} 0 R")
        n += 2
    objs[1] = b"<< /Type /Catalog /Pages 2 0 R >>"
    objs[2] = f"<< /Type /Pages /Kids [{' '.join(kids)}] /Count {len(kids)} >>".encode()
    out = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
    offsets = {}
    for i in sorted(objs):
        offsets[i] = len(out)
        out += f"{i} 0 obj\n".encode() + objs[i] + b"\nendobj\n"
    xref = len(out)
    size = max(objs) + 1
    out += f"xref\n0 {size}\n0000000000 65535 f \n".encode()
    for i in range(1, size):
        out += (f"{offsets[i]:010d} 00000 n \n" if i in offsets else "0000000000 65535 f \n").encode()
    out += f"trailer\n<< /Size {size} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode()
    open(path, "wb").write(out)



def page(sample, seq, depth, regions, notes):
    v = [d for d, c in zip(depth, seq) if c != "N"]
    mean_called = sum(v) / len(v) if v else 0
    regions = {k: (regions[k][0] - 1, regions[k][1]) for k in ("LSC", "IRb", "SSC", "IRa") if regions and k in regions}
    return build_plot(sample, seq, depth, regions, notes, mean_called)


def combine(page_files, out_pdf):
    pages = [tuple(json.load(open(p))) for p in page_files]
    write_pdf(out_pdf, pages)


if __name__ == "__main__":
    import sys
    combine(sys.argv[2:], sys.argv[1])
