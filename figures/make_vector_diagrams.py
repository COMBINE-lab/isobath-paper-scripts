#!/usr/bin/env python3
"""Generate publication-grade native vector SVG schematic diagrams (Figures 1-6)
for the Isobath manuscript.

Visual system matches `make_subpanel_figures.py` (Swiss Editorial Mineral-Ink Print):
- Deep Cobalt (#1A4B8C) / Deep Ink Navy (#0F2D59)
- Burnt Ochre (#D48806) / Dark Ochre (#925403)
- Deep Forest Pine (#2B6E4B)
- Deep Brick Crimson (#A62639)
- Charcoal Slate (#3B4252) / Warm Graphite (#6B7280)
- Crisp Warm Paper (#F6F5F1) / Warm Stone (#D6D3CD) / Ink (#1C1917)
- Sans-serif typography: Liberation Sans / Helvetica / Arial / DejaVu Sans
"""
from __future__ import annotations

import math
from pathlib import Path
from xml.sax.saxutils import escape

OUT = Path(__file__).resolve().parent / "diagrams"
OUT.mkdir(parents=True, exist_ok=True)

FONT = "Liberation Sans, Helvetica, Arial, DejaVu Sans, sans-serif"

C = {
    "cobalt": "#1A4B8C",
    "cobalt_dark": "#0F2D59",
    "cobalt_soft": "#E8EFF8",
    "cobalt_mid": "#B8CCE8",
    "ochre": "#D48806",
    "ochre_dark": "#925403",
    "ochre_soft": "#FDF4E3",
    "ochre_mid": "#F3D399",
    "pine": "#2B6E4B",
    "pine_soft": "#E8F3EC",
    "crimson": "#A62639",
    "crimson_soft": "#F9EAEA",
    "slate": "#3B4252",
    "slate_soft": "#EEF0F4",
    "graphite": "#6B7280",
    "stone": "#D6D3CD",
    "paper": "#F6F5F1",
    "ink": "#1C1917",
    "white": "#FFFFFF",
    "grid": "#E5E7EB",
}


class Svg:
    def __init__(self, w: float, h: float):
        self.w = w
        self.h = h
        self.defs: list[str] = []
        self.body: list[str] = []
        self._add_default_markers()

    def _add_default_markers(self):
        for name, color in [
            ("arr-ink", C["ink"]),
            ("arr-slate", C["slate"]),
            ("arr-cobalt", C["cobalt"]),
            ("arr-ochre", C["ochre"]),
            ("arr-pine", C["pine"]),
            ("arr-crimson", C["crimson"]),
            ("arr-graphite", C["graphite"]),
        ]:
            self.defs.append(
                f'<marker id="{name}" viewBox="0 0 10 10" refX="8.5" refY="5" '
                f'markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">'
                f'<path d="M 1 1.8 L 9 5 L 1 8.2 z" fill="{color}"/></marker>'
            )

    def add(self, elem: str):
        self.body.append(elem)

    def rect(
        self,
        x: float,
        y: float,
        w: float,
        h: float,
        fill: str = "none",
        stroke: str = "none",
        sw: float = 1.0,
        rx: float = 0.0,
        dash: str = "",
        opacity: float | None = None,
    ):
        attrs = [
            f'x="{x:.2f}"',
            f'y="{y:.2f}"',
            f'width="{w:.2f}"',
            f'height="{h:.2f}"',
            f'fill="{fill}"',
        ]
        if stroke != "none":
            attrs.append(f'stroke="{stroke}" stroke-width="{sw:.2f}"')
        if rx > 0:
            attrs.append(f'rx="{rx:.2f}"')
        if dash:
            attrs.append(f'stroke-dasharray="{dash}"')
        if opacity is not None:
            attrs.append(f'opacity="{opacity:.2f}"')
        self.add(f"<rect {' '.join(attrs)}/>")

    def line(
        self,
        x1: float,
        y1: float,
        x2: float,
        y2: float,
        stroke: str = C["ink"],
        sw: float = 1.2,
        dash: str = "",
        marker_end: str = "",
        marker_start: str = "",
        opacity: float | None = None,
    ):
        attrs = [
            f'x1="{x1:.2f}"',
            f'y1="{y1:.2f}"',
            f'x2="{x2:.2f}"',
            f'y2="{y2:.2f}"',
            f'stroke="{stroke}"',
            f'stroke-width="{sw:.2f}"',
            'stroke-linecap="round"',
        ]
        if dash:
            attrs.append(f'stroke-dasharray="{dash}"')
        if marker_end:
            attrs.append(f'marker-end="url(#{marker_end})"')
        if marker_start:
            attrs.append(f'marker-start="url(#{marker_start})"')
        if opacity is not None:
            attrs.append(f'opacity="{opacity:.2f}"')
        self.add(f"<line {' '.join(attrs)}/>")

    def path(
        self,
        d: str,
        fill: str = "none",
        stroke: str = "none",
        sw: float = 1.2,
        dash: str = "",
        marker_end: str = "",
        marker_start: str = "",
        opacity: float | None = None,
    ):
        attrs = [f'd="{d}"', f'fill="{fill}"']
        if stroke != "none":
            attrs.append(f'stroke="{stroke}" stroke-width="{sw:.2f}" stroke-linecap="round" stroke-linejoin="round"')
        if dash:
            attrs.append(f'stroke-dasharray="{dash}"')
        if marker_end:
            attrs.append(f'marker-end="url(#{marker_end})"')
        if marker_start:
            attrs.append(f'marker-start="url(#{marker_start})"')
        if opacity is not None:
            attrs.append(f'opacity="{opacity:.2f}"')
        self.add(f"<path {' '.join(attrs)}/>")

    def circle(
        self,
        cx: float,
        cy: float,
        r: float,
        fill: str = C["cobalt"],
        stroke: str = "none",
        sw: float = 1.0,
        dash: str = "",
        opacity: float | None = None,
    ):
        attrs = [f'cx="{cx:.2f}"', f'cy="{cy:.2f}"', f'r="{r:.2f}"', f'fill="{fill}"']
        if stroke != "none":
            attrs.append(f'stroke="{stroke}" stroke-width="{sw:.2f}"')
        if dash:
            attrs.append(f'stroke-dasharray="{dash}"')
        if opacity is not None:
            attrs.append(f'opacity="{opacity:.2f}"')
        self.add(f"<circle {' '.join(attrs)}/>")

    def polygon(
        self,
        pts: list[tuple[float, float]],
        fill: str = "none",
        stroke: str = "none",
        sw: float = 1.0,
        opacity: float | None = None,
    ):
        pstr = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        attrs = [f'points="{pstr}"', f'fill="{fill}"']
        if stroke != "none":
            attrs.append(f'stroke="{stroke}" stroke-width="{sw:.2f}" stroke-linejoin="round"')
        if opacity is not None:
            attrs.append(f'opacity="{opacity:.2f}"')
        self.add(f"<polygon {' '.join(attrs)}/>")

    def text(
        self,
        x: float,
        y: float,
        s: str,
        size: float = 11.0,
        weight: str = "normal",
        fill: str = C["ink"],
        anchor: str = "start",
        italic: bool = False,
        rotate: float | None = None,
    ):
        attrs = [
            f'x="{x:.2f}"',
            f'y="{y:.2f}"',
            f'font-family="{FONT}"',
            f'font-size="{size:.2f}"',
            f'font-weight="{weight}"',
            f'fill="{fill}"',
            f'text-anchor="{anchor}"',
        ]
        if italic:
            attrs.append('font-style="italic"')
        if rotate is not None:
            attrs.append(f'transform="rotate({rotate:.1f} {x:.2f} {y:.2f})"')
        self.add(f"<text {' '.join(attrs)}>{escape(s)}</text>")

    def rich_text(
        self,
        x: float,
        y: float,
        parts: list[tuple[str, str]],
        size: float = 11.0,
        weight: str = "normal",
        fill: str = C["ink"],
        anchor: str = "start",
    ):
        """Render text with true SVG <tspan> subscripts ('sub'), superscripts ('sup'),
        or italic ('it') runs without raw underscores."""
        attrs = [
            f'x="{x:.2f}"',
            f'y="{y:.2f}"',
            f'font-family="{FONT}"',
            f'font-size="{size:.2f}"',
            f'font-weight="{weight}"',
            f'fill="{fill}"',
            f'text-anchor="{anchor}"',
        ]
        sub_sz = size * 0.72
        dy_sub = size * 0.25
        dy_sup = -size * 0.32
        spans = []
        cur_dy = 0.0
        for txt, kind in parts:
            t = escape(txt)
            if kind == "sub":
                step = dy_sub - cur_dy
                spans.append(f'<tspan dy="{step:.2f}" font-size="{sub_sz:.2f}">{t}</tspan>')
                cur_dy = dy_sub
            elif kind == "sup":
                step = dy_sup - cur_dy
                spans.append(f'<tspan dy="{step:.2f}" font-size="{sub_sz:.2f}">{t}</tspan>')
                cur_dy = dy_sup
            elif kind == "it":
                step = -cur_dy
                dy_attr = f' dy="{step:.2f}"' if abs(step) > 0.01 else ""
                spans.append(f'<tspan{dy_attr} font-style="italic">{t}</tspan>')
                cur_dy = 0.0
            else:
                step = -cur_dy
                dy_attr = f' dy="{step:.2f}"' if abs(step) > 0.01 else ""
                spans.append(f'<tspan{dy_attr}>{t}</tspan>')
                cur_dy = 0.0
        self.add(f"<text {' '.join(attrs)}>{''.join(spans)}</text>")

    def pill(
        self,
        x: float,
        y: float,
        w: float,
        h: float,
        label: str,
        fill: str,
        text_color: str = C["white"],
        stroke: str = "none",
        sw: float = 1.0,
        size: float = 10.0,
        weight: str = "bold",
        rx: float = 4.0,
    ):
        self.rect(x, y, w, h, fill=fill, stroke=stroke, sw=sw, rx=rx)
        self.text(x + w / 2, y + h / 2 + size * 0.35, label, size=size, weight=weight, fill=text_color, anchor="middle")

    def transcript(
        self,
        y: float,
        exons: list[tuple[float, float]],
        h: float = 8.0,
        color: str = C["cobalt"],
        intron_style: str = "chevron",
        intron_color: str | None = None,
        sw: float = 1.1,
        polya: bool = False,
        polya_size: float = 7.5,
    ):
        ic = intron_color or color
        for (x1, x2), (nx1, nx2) in zip(exons, exons[1:]):
            mx = (x2 + nx1) / 2
            if intron_style == "chevron":
                self.path(f"M {x2:.2f} {y:.2f} L {mx:.2f} {y - h * 0.65:.2f} L {nx1:.2f} {y:.2f}", stroke=ic, sw=sw)
            elif intron_style == "arc":
                self.path(f"M {x2:.2f} {y:.2f} Q {mx:.2f} {y - h * 1.15:.2f} {nx1:.2f} {y:.2f}", stroke=ic, sw=sw)
            else:
                self.line(x2, y, nx1, y, stroke=ic, sw=sw)
        for x1, x2 in exons:
            self.rect(x1, y - h / 2, max(2.0, x2 - x1), h, fill=color, rx=1.2)
        if polya and exons:
            self.text(exons[-1][1] + 4, y + polya_size * 0.35, "AAA", size=polya_size, weight="bold", fill=C["graphite"])

    def write(self, filename: str):
        svg = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.w:.0f} {self.h:.0f}" '
            f'width="{self.w:.0f}" height="{self.h:.0f}">',
            "<defs>",
            *self.defs,
            "</defs>",
            f'<rect x="0" y="0" width="{self.w:.0f}" height="{self.h:.0f}" fill="{C["white"]}"/>',
            *self.body,
            "</svg>",
        ]
        path = OUT / filename
        path.write_text("\n".join(svg) + "\n", encoding="utf-8")
        print(f"Wrote diagrams/{filename}")


# =============================================================================
# FIGURE 1: Pipeline Overview (no baked-in slide title, biologically exact)
# =============================================================================
def build_fig1():
    s = Svg(960, 388)

    # Column headings
    cols = [
        (12, "1. Inputs"),
        (216, "2. Locus Splice Graph"),
        (468, "3. Joint Path-Space Mixture Engine"),
        (760, "4. Outputs"),
    ]
    for cx, title in cols:
        s.text(cx, 22, title, size=13.0, weight="bold", fill=C["ink"])

    # --- COL 1: Inputs (x: 12..194) ---
    # Aligned Long Reads card
    s.rect(12, 34, 182, 206, fill=C["white"], stroke=C["stone"], sw=1.2, rx=6)
    s.text(24, 54, "Aligned Long Reads", size=11.0, weight="bold", fill=C["ink"])
    # Full-length reads (3 showing 4-exon isoform, 1 showing 3-exon skip isoform)
    fl_exons_a = [(24, 48), (62, 86), (104, 126), (142, 166)]
    fl_exons_b = [(24, 48), (62, 86), (142, 166)]
    for i, ex in enumerate([fl_exons_a, fl_exons_a, fl_exons_b, fl_exons_a]):
        col = C["ochre"] if i == 2 else C["cobalt"]
        s.transcript(72 + i * 16, ex, h=6.5, color=col, intron_style="arc", sw=1.0, polya=True, polya_size=6.8)
    s.text(24, 136, "Full-length reads (phased)", size=8.6, fill=C["graphite"])
    s.line(24, 145, 182, 145, stroke=C["grid"], sw=0.9)
    # 5'-truncated reads (progressively shortened from 5' end)
    truncs = [
        [(36, 48), (62, 86), (104, 126), (142, 166)],
        [(68, 86), (104, 126), (142, 166)],
        [(108, 126), (142, 166)],
        [(130, 166)],
    ]
    for i, ex in enumerate(truncs):
        s.transcript(160 + i * 16, ex, h=6.5, color=C["slate"], intron_style="arc", sw=1.0, polya=True, polya_size=6.8)
    s.text(24, 226, "5'-truncated reads", size=8.6, fill=C["graphite"])

    # Reference Annotation card (optional, two visibly distinct isoforms!)
    s.rect(12, 252, 182, 122, fill=C["white"], stroke=C["stone"], sw=1.2, rx=6)
    s.text(24, 272, "Reference Annotation", size=11.0, weight="bold", fill=C["ink"])
    s.text(142, 272, "(optional)", size=8.5, fill=C["graphite"], italic=True)
    s.text(24, 292, "Isoform 1 (4 exons)", size=8.8, fill=C["slate"])
    s.transcript(306, [(24, 48), (64, 88), (106, 128), (146, 174)], h=7.5, color=C["cobalt"], intron_style="chevron", sw=1.1)
    s.text(24, 334, "Isoform 2 (skips Exon 3)", size=8.8, fill=C["slate"])
    s.transcript(348, [(24, 48), (64, 88), (146, 174)], h=7.5, color=C["cobalt_dark"], intron_style="chevron", sw=1.1)

    # Arrow Col 1 -> Col 2
    s.line(195, 198, 218, 198, stroke=C["slate"], sw=1.6, marker_end="arr-slate")

    # --- COL 2: Locus Splice Graph (x: 216..446) ---
    s.rect(216, 34, 230, 340, fill=C["paper"], stroke=C["stone"], sw=1.1, rx=6)

    # Clean strictly left-to-right splice DAG with NO duplicate edges
    # Nodes: Source(244,185), E1(286,185), E2(334,132), E3(334,238), E4(386,185), Sink(424,185)
    # Wait: let's do 5 clean exons left-to-right so every splice jump is unambiguous:
    # Source (238, 178), E1 (276, 178), E2 (322, 126), E3 (322, 230), E4 (376, 178), Sink (422, 178)
    # Edges (all strictly left-to-right, no duplicate pairs!):
    #   Annotated (solid cobalt): Source->E1, E1->E2, E1->E3, E2->E4, E3->E4, E4->Sink, Source->E2 (alt 5' TSS)
    #   Novel (dashed ochre):     E2->Sink (novel exon-skipping / alt 3'), E1->E4 (novel double-skip)
    src = (238, 176)
    snk = (422, 176)
    e1 = (276, 176)  # rect x=260..292, y=166..186
    e2 = (326, 124)  # rect x=310..342, y=114..134
    e3 = (326, 228)  # rect x=310..342, y=218..238
    e4 = (376, 176)  # rect x=360..392, y=166..186

    # Draw edges first
    # Annotated solid cobalt edges
    s.line(src[0] + 10, src[1], e1[0] - 17, e1[1], stroke=C["cobalt_dark"], sw=1.4, marker_end="arr-cobalt")
    s.path(f"M {src[0]+6} {src[1]-8} Q 268 118 {e2[0]-17} {e2[1]}", stroke=C["cobalt_dark"], sw=1.4, marker_end="arr-cobalt")
    s.line(e1[0] + 10, e1[1] - 10, e2[0] - 16, e2[1] + 7, stroke=C["cobalt_dark"], sw=1.4, marker_end="arr-cobalt")
    s.line(e1[0] + 10, e1[1] + 10, e3[0] - 16, e3[1] - 7, stroke=C["cobalt_dark"], sw=1.4, marker_end="arr-cobalt")
    s.line(e2[0] + 16, e2[1] + 7, e4[0] - 10, e4[1] - 10, stroke=C["cobalt_dark"], sw=1.4, marker_end="arr-cobalt")
    s.line(e3[0] + 16, e3[1] - 7, e4[0] - 10, e4[1] + 10, stroke=C["cobalt_dark"], sw=1.4, marker_end="arr-cobalt")
    s.line(e4[0] + 17, e4[1], snk[0] - 11, snk[1], stroke=C["cobalt_dark"], sw=1.4, marker_end="arr-cobalt")

    # Novel dashed ochre edges (completely distinct node pairs!)
    s.path(f"M {e1[0]+16} {e1[1]} L {e4[0]-17} {e4[1]}", stroke=C["ochre"], sw=1.7, dash="4,3", marker_end="arr-ochre")
    s.path(f"M {e2[0]+16} {e2[1]-2} Q 388 106 {snk[0]-6} {snk[1]-9}", stroke=C["ochre"], sw=1.7, dash="4,3", marker_end="arr-ochre")

    # Source & Sink circles
    s.circle(src[0], src[1], 10, fill=C["white"], stroke=C["slate"], sw=1.5)
    s.text(src[0], src[1] + 22, "Source", size=8.5, weight="bold", fill=C["slate"], anchor="middle")
    s.text(src[0], src[1] + 32, "(5')", size=8.0, fill=C["graphite"], anchor="middle")
    s.circle(snk[0], snk[1], 10, fill=C["white"], stroke=C["slate"], sw=1.5)
    s.text(snk[0], snk[1] + 22, "Sink", size=8.5, weight="bold", fill=C["slate"], anchor="middle")
    s.text(snk[0], snk[1] + 32, "(3')", size=8.0, fill=C["graphite"], anchor="middle")

    # Exon nodes
    for (ex, ey), label in [(e1, "E1"), (e2, "E2"), (e3, "E3"), (e4, "E4")]:
        s.rect(ex - 16, ey - 10, 32, 20, fill=C["cobalt_soft"], stroke=C["cobalt"], sw=1.3, rx=4)
        s.text(ex, ey + 3.5, label, size=9.5, weight="bold", fill=C["cobalt_dark"], anchor="middle")

    # Graph subtitle + legend + accurate pill
    s.text(331, 60, "Streaming Per-Locus DAG", size=10.0, weight="bold", fill=C["slate"], anchor="middle")
    s.text(331, 74, "(+ de novo locus discovery)", size=8.4, fill=C["graphite"], anchor="middle")

    s.line(266, 276, 290, 276, stroke=C["cobalt_dark"], sw=1.6)
    s.text(296, 279.5, "Annotated junction", size=8.8, fill=C["ink"])
    s.line(266, 294, 290, 294, stroke=C["ochre"], sw=1.8, dash="4,3")
    s.text(296, 297.5, "Novel junction", size=8.8, fill=C["ink"])

    s.pill(
        234, 322, 194, 28,
        "Combinatorial Phased Path Space",
        fill=C["cobalt_soft"], text_color=C["cobalt_dark"], stroke=C["cobalt"], sw=1.1, size=9.4, rx=14,
    )

    # Arrow Col 2 -> Col 3
    s.line(447, 198, 466, 198, stroke=C["slate"], sw=1.6, marker_end="arr-slate")

    # --- COL 3: Joint Path-Space Mixture Engine (x: 468..738) ---
    s.rect(468, 34, 270, 340, fill=C["white"], stroke=C["cobalt_dark"], sw=1.8, rx=8)

    # Top-left sub-card: Direct Mixture on Simplex
    s.rect(480, 48, 114, 132, fill=C["paper"], stroke=C["cobalt"], sw=1.2, rx=5)
    s.text(537, 65, "Direct Mixture", size=9.8, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    s.text(537, 77, "over Paths", size=9.8, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    # Crisp 2-simplex triangle
    p_top = (537, 92)
    p_bl = (500, 152)
    p_br = (574, 152)
    s.polygon([p_top, p_bl, p_br], fill=C["cobalt_soft"], stroke=C["cobalt_dark"], sw=1.4)
    # Interior theta point with light projections
    pt = (533, 130)
    s.line(p_top[0], p_top[1], pt[0], pt[1], stroke=C["cobalt_mid"], sw=1.0, dash="2,2")
    s.line(p_bl[0], p_bl[1], pt[0], pt[1], stroke=C["cobalt_mid"], sw=1.0, dash="2,2")
    s.line(p_br[0], p_br[1], pt[0], pt[1], stroke=C["ochre_mid"], sw=1.0, dash="2,2")
    s.circle(p_top[0], p_top[1], 3.8, fill=C["cobalt"])
    s.circle(p_bl[0], p_bl[1], 3.8, fill=C["cobalt"])
    s.circle(p_br[0], p_br[1], 3.8, fill=C["ochre"])
    s.circle(pt[0], pt[1], 3.5, fill=C["ink"])
    s.text(542, 133, "θ", size=9.5, weight="bold", fill=C["ink"])
    s.text(537, 170, "Active Support S", size=8.4, fill=C["slate"], anchor="middle")

    # Top-right sub-card: Exact Phased DP Pricing
    s.rect(612, 48, 114, 132, fill=C["ochre_soft"], stroke=C["ochre"], sw=1.2, rx=5)
    s.text(669, 65, "Exact Phased", size=9.8, weight="bold", fill=C["ochre_dark"], anchor="middle")
    s.text(669, 77, "DP Pricing", size=9.8, weight="bold", fill=C["ochre_dark"], anchor="middle")
    # Crisp mini DAG with highlighted ochre path
    mn = [(626, 124), (650, 106), (650, 142), (684, 106), (684, 142), (712, 124)]
    for a, b in [(0, 2), (2, 4), (4, 5), (1, 4)]:
        s.line(mn[a][0], mn[a][1], mn[b][0], mn[b][1], stroke=C["stone"], sw=1.1)
    for a, b in [(0, 1), (1, 3), (3, 5)]:
        s.line(mn[a][0], mn[a][1], mn[b][0], mn[b][1], stroke=C["ochre"], sw=2.1)
    for i, (mx, my) in enumerate(mn):
        col = C["ochre"] if i in (0, 1, 3, 5) else C["white"]
        st = C["ochre_dark"] if i in (0, 1, 3, 5) else C["graphite"]
        s.circle(mx, my, 4.2, fill=col, stroke=st, sw=1.1)
    s.text(669, 170, "Steepest-ascent path", size=8.4, fill=C["ochre_dark"], anchor="middle")

    # Bidirectional loop arrows between Simplex and DP Pricing
    s.path("M 594 102 Q 603 94 611 102", stroke=C["slate"], sw=1.4, marker_end="arr-slate")
    s.path("M 612 132 Q 603 140 595 132", stroke=C["ochre_dark"], sw=1.4, marker_end="arr-ochre")

    # Feed-in arrow from Library Self-Calibration -> Mixture Engine
    s.line(603, 210, 603, 184, stroke=C["pine"], sw=1.5, marker_end="arr-pine")
    s.rich_text(612, 200, [("feeds ", ""), ("L", "it"), ("cp", "sub"), (" & end model", "")], size=7.9, fill=C["pine"], weight="bold")

    # Lower card: Library Self-Calibration & Truncation Model
    s.rect(480, 212, 246, 106, fill=C["paper"], stroke=C["slate"], sw=1.1, rx=5)
    s.text(603, 229, "Library Self-Calibration & Truncation Model", size=9.6, weight="bold", fill=C["ink"], anchor="middle")

    # Left mini-plot: 2D truncation triangle (exponential decay along top edge!)
    tx0, ty0, tw, th = 496, 240, 82, 54
    s.rect(tx0, ty0, tw, th, fill=C["white"], stroke=C["stone"], sw=0.9)
    s.polygon([(tx0, ty0), (tx0 + tw, ty0), (tx0, ty0 + th)], fill=C["cobalt_soft"], stroke=C["cobalt"], sw=1.1)
    # Exponentially decaying dots along top edge (5' truncation)
    dots = [(4, 3), (7, 4), (10, 3), (13, 5), (16, 4), (21, 5), (27, 4), (35, 6), (44, 5), (55, 6), (11, 10), (19, 12)]
    for dx, dy in dots:
        s.circle(tx0 + dx, ty0 + dy, 1.5, fill=C["cobalt_dark"])
    s.text(tx0 + tw / 2, ty0 + th + 13, "2D Truncation + Jitter", size=8.0, fill=C["slate"], anchor="middle")

    # Right mini-plot: Asymmetric 5' truncation decay curve (exponential, NOT bell curve!)
    ex0, ey0, ew, eh = 612, 240, 98, 54
    s.rect(ex0, ey0, ew, eh, fill=C["white"], stroke=C["stone"], sw=0.9)
    # Point mass spike at x=0 (intact 5' TSS) + exponential decay rightward
    pts_curve = []
    for k in range(36):
        u = k / 35.0
        px = ex0 + 8 + u * (ew - 14)
        val = 0.92 * math.exp(-u * 4.5) + 0.04
        py = ey0 + eh - 4 - val * (eh - 10)
        pts_curve.append((px, py))
    d_fill = f"M {ex0+8:.2f} {ey0+eh-4:.2f} " + " ".join(f"L {px:.2f} {py:.2f}" for px, py in pts_curve) + f" L {pts_curve[-1][0]:.2f} {ey0+eh-4:.2f} Z"
    d_line = f"M {pts_curve[0][0]:.2f} {pts_curve[0][1]:.2f} " + " ".join(f"L {px:.2f} {py:.2f}" for px, py in pts_curve[1:])
    s.path(d_fill, fill=C["pine_soft"])
    s.path(d_line, stroke=C["pine"], sw=1.6)
    s.line(ex0 + 8, ey0 + 4, ex0 + 8, ey0 + eh - 4, stroke=C["ink"], sw=1.0, dash="2,2")
    s.text(ex0 + ew / 2, ey0 + eh + 13, "5'/3' End Completeness", size=8.0, fill=C["slate"], anchor="middle")

    # Bottom cohort bar inside Col 3
    s.rect(480, 326, 246, 38, fill=C["pine_soft"], stroke=C["pine"], sw=1.0, rx=5)
    s.rect(480, 326, 6, 38, fill=C["pine"], rx=2)
    s.text(496, 342, "Optional Multi-Sample Cohort Sharing", size=9.4, weight="bold", fill=C["pine"])
    s.text(496, 355, "(shared union graph, independent per-sample θ & error)", size=7.8, fill=C["slate"])

    # Arrow Col 3 -> Col 4
    s.line(739, 198, 758, 198, stroke=C["slate"], sw=1.6, marker_end="arr-slate")

    # --- COL 4: Outputs (x: 760..948) ---
    # Card 1: Quantified Isoforms + Profile CIs
    s.rect(760, 34, 188, 118, fill=C["white"], stroke=C["stone"], sw=1.2, rx=6)
    s.text(772, 53, "Quantified Isoforms", size=10.8, weight="bold", fill=C["ink"])
    out_rows = [
        ([(772, 788), (796, 810), (818, 830), (838, 852)], C["cobalt"], 52, "62%"),
        ([(772, 788), (796, 810), (838, 852)], C["cobalt_dark"], 24, "26%"),
        ([(772, 788), (818, 830), (838, 852)], C["ochre"], 13, "12%"),
    ]
    for i, (ex, col, bw, pct) in enumerate(out_rows):
        ry = 76 + i * 26
        s.transcript(ry, ex, h=6.5, color=col, intron_style="chevron", sw=0.95)
        s.rect(862, ry - 4.5, bw, 9, fill=col, rx=1.5)
        # Profile-CI whisker
        s.line(862 + max(2, bw - 5), ry, 862 + bw + 5, ry, stroke=C["ink"], sw=1.0)
        s.text(862 + bw + 9, ry + 3.2, pct, size=8.4, weight="bold", fill=C["ink"])

    # Card 2: Ambiguity Families (two VISIBLY DIFFERENT isoforms differing at 5' end!)
    s.rect(760, 164, 188, 100, fill=C["white"], stroke=C["stone"], sw=1.2, rx=6)
    s.text(772, 183, "Ambiguity Families", size=10.8, weight="bold", fill=C["ink"])
    # Gray shaded 5'-truncated (unobserved) region explaining WHY they are ambiguous
    s.rect(770, 194, 34, 54, fill=C["slate_soft"], stroke=C["stone"], sw=0.8, dash="2,2", rx=3)
    s.text(787, 257, "5' trunc.", size=7.2, fill=C["graphite"], anchor="middle")
    # Isoform A starts with E1a (772..784) -> E2 (808..824) -> E3 (834..852) -> E4 (862..878)
    s.transcript(208, [(772, 784), (808, 824), (834, 852), (862, 878)], h=6.5, color=C["cobalt"], intron_style="chevron", sw=0.95)
    # Isoform B starts with alt exon E1b (788..800) -> E2 -> E3 -> E4 (same downstream exons!)
    s.transcript(234, [(788, 800), (808, 824), (834, 852), (862, 878)], h=6.5, color=C["cobalt_dark"], intron_style="chevron", sw=0.95)
    # Right brace + label
    s.path("M 883 200 L 889 200 L 889 242 L 883 242 M 889 221 L 894 221", stroke=C["slate"], sw=1.2)
    s.text(898, 217, "Identifiability", size=8.0, weight="bold", fill=C["slate"])
    s.text(898, 228, "Group", size=8.0, weight="bold", fill=C["slate"])

    # Card 3: Calibrated 5' & 3' Ends
    s.rect(760, 276, 188, 98, fill=C["white"], stroke=C["stone"], sw=1.2, rx=6)
    s.text(772, 295, "Calibrated 5' & 3' Ends", size=10.8, weight="bold", fill=C["ink"])
    # Dashed ref TSS vs shifted read-supported TSS (ochre) and 3' TES (pine)
    s.line(784, 308, 784, 344, stroke=C["graphite"], sw=1.0, dash="2,2")
    s.text(784, 355, "Ref", size=7.6, fill=C["graphite"], anchor="middle")
    s.line(812, 308, 812, 344, stroke=C["ochre"], sw=1.4)
    s.text(812, 355, "5' TSS", size=8.0, weight="bold", fill=C["ochre_dark"], anchor="middle")
    # Transcript with ochre shifted 5' end and cobalt body + AAA
    s.rect(784, 323, 28, 7, fill=C["stone"], rx=1.0)
    s.transcript(326.5, [(812, 846), (862, 886), (900, 920)], h=7.5, color=C["cobalt"], intron_style="chevron", sw=1.0, polya=True, polya_size=7.2)
    s.line(920, 308, 920, 344, stroke=C["pine"], sw=1.4)
    s.text(920, 355, "3' TES", size=8.0, weight="bold", fill=C["pine"], anchor="middle")

    s.write("fig1_pipeline_overview.svg")


# =============================================================================
# FIGURE 2: Two-Stage vs Direct Path-Space Mixture (fig2a + fig2b)
# =============================================================================
def build_fig2a():
    s = Svg(920, 300)
    # Header bar
    s.pill(0, 0, 920, 32, "Conventional Two-Stage Pipelines (Decoupled Assembly and Quantification)",
           fill=C["slate"], text_color=C["white"], size=13.0, rx=4)

    # Box 1: Reads & Splice Graph
    s.rect(10, 46, 186, 242, fill=C["white"], stroke=C["stone"], sw=1.2, rx=6)
    s.text(103, 66, "Reads & Splice Graph", size=11.0, weight="bold", fill=C["ink"], anchor="middle")
    # Clean mini splice graph
    g_nodes = [(28, 120), (66, 98), (66, 142), (106, 120), (144, 98), (144, 142), (178, 120)]
    g_edges = [(0, 1), (0, 2), (1, 3), (2, 3), (3, 4), (3, 5), (4, 6), (5, 6), (1, 4)]
    for a, b in g_edges:
        col = C["ochre"] if (a, b) == (2, 3) or (a, b) == (3, 5) else C["slate"]
        s.line(g_nodes[a][0], g_nodes[a][1], g_nodes[b][0], g_nodes[b][1], stroke=col, sw=1.2)
    for i, (gx, gy) in enumerate(g_nodes):
        col = C["cobalt"] if i == 3 else (C["ochre"] if i in (2, 5) else C["slate"])
        s.circle(gx, gy, 4.5, fill=col)
    s.text(103, 174, "Aligned Reads", size=9.5, weight="bold", fill=C["slate"], anchor="middle")
    for i, ex in enumerate([
        [(24, 56), (72, 108), (124, 178)],
        [(36, 56), (72, 108), (124, 178)],
        [(72, 108), (124, 178)],
        [(90, 108), (124, 178)],
        [(124, 178)],
    ]):
        s.transcript(192 + i * 18, ex, h=6.0, color=C["slate"], intron_style="line", sw=0.9)

    s.line(198, 166, 224, 166, stroke=C["slate"], sw=1.6, marker_end="arr-slate")

    # Box 2: Stage 1 Heuristic Candidate Fixing
    s.rect(226, 46, 206, 242, fill=C["white"], stroke=C["stone"], sw=1.2, rx=6)
    s.text(329, 66, "Stage 1: Heuristic", size=11.0, weight="bold", fill=C["ink"], anchor="middle")
    s.text(329, 81, "Candidate Fixing", size=11.0, weight="bold", fill=C["ink"], anchor="middle")

    # 3 sub-cards
    sub_y = [96, 156, 216]
    sub_labels = [("Greedy path", "extraction"), ("Read-class", "collapsing"), ("Local", "classifier")]
    for idx, (sy, (l1, l2)) in enumerate(zip(sub_y, sub_labels)):
        s.rect(238, sy, 182, 48, fill=C["paper"], stroke=C["stone"], sw=1.0, rx=4)
        s.text(248, sy + 20, l1, size=9.2, weight="bold", fill=C["ink"])
        s.text(248, sy + 33, l2, size=9.2, fill=C["slate"])
        if idx == 0:
            # Greedy path icon
            pts = [(334, sy + 24), (356, sy + 12), (378, sy + 24), (356, sy + 36), (402, sy + 24)]
            for a, b in [(0, 1), (1, 4)]:
                s.line(pts[a][0], pts[a][1], pts[b][0], pts[b][1], stroke=C["stone"], sw=1.0, dash="2,2")
            for a, b in [(0, 3), (3, 2), (2, 4)]:
                s.line(pts[a][0], pts[a][1], pts[b][0], pts[b][1], stroke=C["ochre"], sw=1.7)
            for i, (px, py) in enumerate(pts):
                s.circle(px, py, 3.2, fill=C["ochre"] if i in (0, 2, 3, 4) else C["white"], stroke=C["ochre_dark"], sw=0.9)
        elif idx == 1:
            # Collapsing fan icon
            for dy in (-10, -3, 4, 11):
                s.line(332, sy + 24 + dy, 360, sy + 24, stroke=C["graphite"], sw=1.0)
            s.line(360, sy + 24, 404, sy + 24, stroke=C["cobalt"], sw=2.0)
            for px in (362, 378, 396):
                s.circle(px, sy + 24, 3.2, fill=C["cobalt"])
        else:
            # Local binary filter icon
            s.line(336, sy + 24, 358, sy + 14, stroke=C["slate"], sw=1.1)
            s.line(336, sy + 24, 358, sy + 34, stroke=C["slate"], sw=1.1)
            s.rect(360, sy + 10, 44, 8, fill=C["cobalt"], rx=1.5)
            s.rect(360, sy + 30, 44, 8, fill=C["crimson"], rx=1.5)

    # Barrier: Fixed Catalog Wall
    s.line(434, 166, 464, 166, stroke=C["slate"], sw=1.6, marker_end="arr-slate")
    s.text(486, 78, "Fixed Catalog", size=10.0, weight="bold", fill=C["crimson"], anchor="middle")
    # Brick wall
    wx, wy, ww, wh = 468, 86, 36, 198
    s.rect(wx, wy, ww, wh, fill=C["crimson"], rx=2)
    for row in range(11):
        ry = wy + row * 18
        s.line(wx, ry, wx + ww, ry, stroke=C["white"], sw=1.2)
        off = 9 if row % 2 else 18
        s.line(wx + off, ry, wx + off, min(wy + wh, ry + 18), stroke=C["white"], sw=1.2)
    # Lock icon above wall
    s.circle(486, 56, 11, fill=C["crimson"])
    s.rect(481, 56, 10, 7, fill=C["white"], rx=1.5)
    s.path("M 483 56 L 483 52 A 3 3 0 0 1 489 52 L 489 56", stroke=C["white"], sw=1.5)

    # Two warning badges beside wall
    s.rect(514, 118, 128, 44, fill=C["crimson_soft"], stroke=C["crimson"], sw=1.1, rx=4)
    s.text(578, 136, "Spurious fragments", size=9.2, weight="bold", fill=C["crimson"], anchor="middle")
    s.text(578, 150, "locked into catalog", size=8.6, fill=C["ink"], anchor="middle")
    s.rect(514, 174, 128, 44, fill=C["crimson_soft"], stroke=C["crimson"], sw=1.1, rx=4)
    s.text(578, 192, "Missed true paths", size=9.2, weight="bold", fill=C["crimson"], anchor="middle")
    s.text(578, 206, "permanently lost", size=8.6, fill=C["ink"], anchor="middle")

    s.line(644, 166, 668, 166, stroke=C["slate"], sw=1.6, marker_end="arr-slate")

    # Box 3: Stage 2 Downstream EM
    s.rect(670, 46, 240, 242, fill=C["white"], stroke=C["stone"], sw=1.2, rx=6)
    s.text(790, 66, "Stage 2: Downstream EM", size=11.0, weight="bold", fill=C["ink"], anchor="middle")
    # Abundance bar chart showing inflated crimson spurious bars
    ax_x, ax_y, ax_w, ax_h = 708, 92, 182, 88
    s.line(ax_x, ax_y, ax_x, ax_y + ax_h, stroke=C["ink"], sw=1.1)
    s.line(ax_x, ax_y + ax_h, ax_x + ax_w, ax_y + ax_h, stroke=C["ink"], sw=1.1)
    s.text(ax_x - 14, ax_y + ax_h / 2, "Abundance", size=9.0, fill=C["slate"], anchor="middle", rotate=-90)
    bars = [
        (12, 42, C["cobalt"]),
        (42, 22, C["graphite"]),
        (72, 34, C["graphite"]),
        (102, 20, C["ochre"]),
        (132, 60, C["crimson"]),
        (158, 70, C["crimson"]),
    ]
    for bx, bh, col in bars:
        s.rect(ax_x + bx, ax_y + ax_h - bh, 18, bh, fill=col, rx=1.2)
    s.text(ax_x + 148, ax_y + 6, "Inflated", size=8.5, weight="bold", fill=C["crimson"], anchor="middle")
    s.text(ax_x + 148, ax_y + 17, "(spurious)", size=8.2, fill=C["crimson"], anchor="middle")

    # Fragmented models underneath
    s.transcript(206, [(696, 730), (748, 782), (804, 834), (852, 888)], h=6.5, color=C["cobalt"], intron_style="line", sw=1.0)
    s.transcript(224, [(696, 730), (748, 782), (852, 888)], h=6.5, color=C["slate"], intron_style="line", sw=1.0)
    s.transcript(242, [(748, 782), (804, 834)], h=6.5, color=C["crimson"], intron_style="line", sw=1.0)
    s.transcript(258, [(804, 834), (852, 888)], h=6.5, color=C["crimson"], intron_style="line", sw=1.0)
    s.text(790, 278, "Spurious fragments steal read mass", size=8.8, fill=C["crimson"], weight="bold", anchor="middle")

    s.write("fig2a_two_stage.svg")


def build_fig2b():
    s = Svg(920, 345)
    # Header bar
    s.pill(0, 0, 920, 32, "Isobath: Direct Sparse Mixture Over the Combinatorial Path Space",
           fill=C["cobalt"], text_color=C["white"], size=13.0, rx=4)

    # Feedback arrow across top from Box 3 -> Box 2
    s.path("M 776 82 L 776 54 Q 776 46 768 46 L 474 46 Q 466 46 466 54 L 466 78",
           stroke=C["cobalt_dark"], sw=2.0, marker_end="arr-cobalt")
    s.rect(544, 36, 160, 20, fill=C["white"], stroke=C["cobalt_mid"], sw=1.0, rx=10)
    s.rich_text(624, 49.5, [("Residual Read Weights (", ""), ("w", "it"), ("c", "sub"), (")", "")],
                size=9.2, weight="bold", fill=C["cobalt_dark"], anchor="middle")

    # Box 1: Combinatorial Phased Path Space (genomic splice DAG, NOT MLP!)
    s.rect(10, 82, 286, 250, fill=C["white"], stroke=C["cobalt_dark"], sw=1.3, rx=6)
    s.text(153, 104, "Combinatorial Phased Path Space", size=11.0, weight="bold", fill=C["ink"], anchor="middle")
    s.text(153, 118, "of Locus Splice Graph", size=10.5, weight="bold", fill=C["slate"], anchor="middle")

    # Genomic splice DAG: ordered segments E1..E6 along genomic axis with rich splice arcs above & below
    xs = [52, 92, 132, 172, 212, 252]
    y_mid = 204
    # Draw multi-exon splice arcs (top and bottom) showing combinatorial branching
    top_arcs = [(0, 1, 24), (0, 2, 46), (0, 3, 62), (1, 2, 22), (1, 3, 44), (2, 4, 44), (3, 5, 44), (4, 5, 24)]
    bot_arcs = [(0, 2, 34), (1, 4, 54), (2, 3, 22), (2, 5, 58), (3, 4, 22)]
    for a, b, lift in top_arcs:
        x1, x2 = xs[a] + 10, xs[b] - 10
        s.path(f"M {x1} {y_mid-9} Q {(x1+x2)/2:.1f} {y_mid-9-lift} {x2} {y_mid-9}", stroke=C["cobalt_mid"], sw=1.2)
    for a, b, drop in bot_arcs:
        x1, x2 = xs[a] + 10, xs[b] - 10
        s.path(f"M {x1} {y_mid+9} Q {(x1+x2)/2:.1f} {y_mid+9+drop} {x2} {y_mid+9}", stroke=C["stone"], sw=1.1, dash="3,2")
    # Source & Sink
    s.circle(24, y_mid, 7, fill=C["white"], stroke=C["slate"], sw=1.4)
    s.circle(282, y_mid, 7, fill=C["white"], stroke=C["slate"], sw=1.4)
    s.line(31, y_mid, xs[0] - 12, y_mid, stroke=C["slate"], sw=1.2)
    s.line(xs[-1] + 12, y_mid, 275, y_mid, stroke=C["slate"], sw=1.2)
    s.text(24, y_mid + 20, "5'", size=8.5, weight="bold", fill=C["slate"], anchor="middle")
    s.text(282, y_mid + 20, "3'", size=8.5, weight="bold", fill=C["slate"], anchor="middle")
    for i, gx in enumerate(xs):
        s.rect(gx - 12, y_mid - 9, 24, 18, fill=C["cobalt_soft"], stroke=C["cobalt"], sw=1.2, rx=3)
        s.text(gx, y_mid + 3.2, f"E{i+1}", size=8.5, weight="bold", fill=C["cobalt_dark"], anchor="middle")

    s.text(153, 294, "10⁴ – 10¹⁸ valid phased paths", size=9.2, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    s.text(153, 309, "(Never enumerated explicitly)", size=8.6, fill=C["graphite"], anchor="middle")

    s.line(298, 206, 322, 206, stroke=C["cobalt_dark"], sw=1.8, marker_end="arr-cobalt")

    # Box 2: Exact Phased DP Pricing
    s.rect(324, 82, 286, 250, fill=C["white"], stroke=C["cobalt_dark"], sw=1.3, rx=6)
    s.text(467, 104, "Exact Phased DP Pricing", size=11.0, weight="bold", fill=C["ink"], anchor="middle")
    s.pill(389, 114, 156, 21, "Finds Steepest-Ascent Path", fill=C["ochre_soft"],
           text_color=C["ochre_dark"], stroke=C["ochre"], sw=1.0, size=9.0, rx=10)

    # Same genomic splice DAG highlighting phased path E1 -> E2 -> E4 -> E6 in ochre!
    xs2 = [366, 406, 446, 486, 526, 566]
    y2 = 198
    for a, b, lift in top_arcs:
        x1, x2 = xs2[a] + 10, xs2[b] - 10
        hl = (a, b) in [(0, 1), (1, 3), (3, 5)]
        s.path(
            f"M {x1} {y2-9} Q {(x1+x2)/2:.1f} {y2-9-lift} {x2} {y2-9}",
            stroke=C["ochre"] if hl else C["grid"],
            sw=2.3 if hl else 1.0,
            marker_end="arr-ochre" if hl else "",
        )
    for a, b, drop in bot_arcs:
        x1, x2 = xs2[a] + 10, xs2[b] - 10
        s.path(f"M {x1} {y2+9} Q {(x1+x2)/2:.1f} {y2+9+drop} {x2} {y2+9}", stroke=C["grid"], sw=0.9)
    s.circle(338, y2, 7, fill=C["ochre"], stroke=C["ochre_dark"], sw=1.3)
    s.circle(596, y2, 7, fill=C["ochre"], stroke=C["ochre_dark"], sw=1.3)
    s.line(345, y2, xs2[0] - 12, y2, stroke=C["ochre"], sw=2.1)
    s.line(xs2[-1] + 12, y2, 589, y2, stroke=C["ochre"], sw=2.1)
    for i, gx in enumerate(xs2):
        hl = i in (0, 1, 3, 5)
        s.rect(gx - 12, y2 - 9, 24, 18,
               fill=C["ochre_soft"] if hl else C["white"],
               stroke=C["ochre"] if hl else C["stone"], sw=1.5 if hl else 1.0, rx=3)
        s.text(gx, y2 + 3.2, f"E{i+1}", size=8.5, weight="bold",
               fill=C["ochre_dark"] if hl else C["graphite"], anchor="middle")

    # Supporting phased reads aligned underneath
    s.text(467, 260, "Phased consecutive junction pairs (Φ)", size=8.4, fill=C["slate"], anchor="middle")
    s.transcript(276, [(354, 378), (394, 418), (474, 498)], h=5.5, color=C["ochre"], intron_style="arc", sw=1.1)
    s.transcript(292, [(394, 418), (474, 498), (554, 578)], h=5.5, color=C["ochre"], intron_style="arc", sw=1.1)
    s.transcript(308, [(354, 378), (394, 418), (474, 498), (554, 578)], h=5.5, color=C["slate"], intron_style="arc", sw=1.0)

    s.line(612, 206, 636, 206, stroke=C["cobalt_dark"], sw=1.8, marker_end="arr-cobalt")

    # Box 3: Sparse Generative Mixture on Simplex
    s.rect(638, 82, 272, 250, fill=C["white"], stroke=C["cobalt_dark"], sw=1.3, rx=6)
    s.text(774, 104, "Sparse Generative Mixture", size=11.0, weight="bold", fill=C["ink"], anchor="middle")
    s.text(774, 118, "on Probability Simplex Δ(S)", size=10.5, weight="bold", fill=C["slate"], anchor="middle")

    # Clean 3D tetrahedron simplex
    v_top = (764, 152)     # Annotated 1 (active)
    v_bot = (786, 276)     # Annotated 2 (active)
    v_right = (846, 222)   # Novel isoform (active, ochre)
    v_left = (690, 232)    # Unselected path (zero weight, open circle)
    # Active face (cobalt soft fill)
    s.polygon([v_top, v_bot, v_right], fill=C["cobalt_soft"], stroke=C["cobalt_dark"], sw=1.6)
    # Inactive dashed edges to unselected vertex
    for v in (v_top, v_bot, v_right):
        s.line(v_left[0], v_left[1], v[0], v[1], stroke=C["graphite"], sw=1.1, dash="4,3")
    # Solution point theta inside active face
    th = (796, 218)
    s.line(v_top[0], v_top[1], th[0], th[1], stroke=C["cobalt"], sw=1.0, dash="2,2")
    s.line(v_bot[0], v_bot[1], th[0], th[1], stroke=C["cobalt"], sw=1.0, dash="2,2")
    s.line(v_right[0], v_right[1], th[0], th[1], stroke=C["ochre"], sw=1.1, dash="2,2")
    s.circle(th[0], th[1], 4.5, fill=C["ink"])
    s.text(th[0] - 12, th[1] - 6, "θ*", size=10.5, weight="bold", fill=C["ink"])

    # Vertices
    s.circle(v_top[0], v_top[1], 6.0, fill=C["cobalt"], stroke=C["white"], sw=1.2)
    s.circle(v_bot[0], v_bot[1], 6.0, fill=C["cobalt_dark"], stroke=C["white"], sw=1.2)
    s.circle(v_right[0], v_right[1], 6.0, fill=C["ochre"], stroke=C["white"], sw=1.2)
    s.circle(v_left[0], v_left[1], 5.5, fill=C["white"], stroke=C["graphite"], sw=1.4, dash="2,2")

    # Clean, non-overlapping labels
    s.text(778, 150, "Annotated Isoform 1", size=8.8, weight="bold", fill=C["cobalt_dark"])
    s.text(798, 282, "Annotated Isoform 2", size=8.8, weight="bold", fill=C["cobalt_dark"])
    s.text(856, 218, "Novel", size=8.8, weight="bold", fill=C["ochre_dark"])
    s.text(856, 229, "Isoform", size=8.8, weight="bold", fill=C["ochre_dark"])
    s.text(690, 254, "Unselected Paths", size=8.4, fill=C["graphite"], anchor="middle")
    s.rich_text(690, 266, [("(θ", ""), ("p", "sub"), (" = 0)", "")], size=8.4, fill=C["graphite"], anchor="middle")

    s.write("fig2b_path_space.svg")


# =============================================================================
# FIGURE 3: Truncation Geometry (fig4a + fig4b, matching exact geometry!)
# =============================================================================
def _truncation_base(s: Svg, title: str):
    s.text(225, 22, title, size=12.5, weight="bold", fill=C["ink"], anchor="middle")


def build_fig4a():
    s = Svg(450, 466)
    _truncation_base(s, "Single Long Isoform With 5' Truncation")

    # Coordinate frame: 5' TSS at x=92, 3' TES at x=382 (width = 290)
    x_tss, x_tes = 92.0, 382.0
    # Top transcript schematic (5 exons)
    exons = [(92, 134), (156, 194), (216, 254), (276, 316), (338, 382)]
    s.text(x_tss, 46, "5' TSS", size=9.2, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    s.text(x_tes, 46, "3' TES", size=9.2, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    s.transcript(62, exons, h=11, color=C["cobalt"], intron_style="arc", sw=1.3)
    for i, (e1, e2) in enumerate(exons):
        s.text((e1 + e2) / 2, 65.5, f"E{i+1}", size=8.2, weight="bold", fill=C["white"], anchor="middle")

    # Dashed guide lines from 5' TSS and 3' TES into plot
    s.line(x_tss, 72, x_tss, 378, stroke=C["cobalt_mid"], sw=1.0, dash="3,3")
    s.line(x_tes, 72, x_tes, 180, stroke=C["cobalt_mid"], sw=1.0, dash="3,3")

    # Staggered 5'-truncated reads
    s.text(78, 108, "Reads", size=9.0, weight="bold", fill=C["slate"], anchor="end")
    s.text(78, 120, "(5' truncated)", size=8.2, fill=C["graphite"], anchor="end")
    read_starts = [92, 95, 118, 162, 218, 280]
    for idx, rs in enumerate(read_starts):
        ry = 86 + idx * 12
        clipped = [(max(rs, e1), e2) for e1, e2 in exons if e2 > rs]
        s.transcript(ry, clipped, h=4.8, color=C["cobalt"] if idx < 2 else C["slate"], intron_style="line", sw=0.85)

    # 2D scatter plot frame: x in [74, 404], y in [168, 392]
    px0, py0, pw, ph = 74.0, 168.0, 330.0, 224.0
    s.rect(px0, py0, pw, ph, fill=C["white"], stroke=C["ink"], sw=1.1)
    # Triangle vertices: TL=(x_tss, y_tes), TR=(x_tes, y_tes), BL=(x_tss, y_tss)
    y_tes, y_tss = 188.0, 374.0
    # Diagonal start = end
    s.line(px0, y_tss + (x_tss - px0) * (y_tss - y_tes) / (x_tes - x_tss),
           px0 + pw, y_tes - (px0 + pw - x_tes) * (y_tss - y_tes) / (x_tes - x_tss),
           stroke=C["graphite"], sw=1.0, dash="4,3")
    # Shaded truncation triangle
    s.polygon([(x_tss, y_tes), (x_tes, y_tes), (x_tss, y_tss)], fill=C["cobalt_soft"], stroke=C["cobalt"], sw=1.8)
    s.text(254, 294, "start = end", size=9.0, fill=C["graphite"], italic=True, anchor="middle", rotate=-32.5)

    # Deterministic realistic scatter:
    # 1. Tight cluster at (5' TSS, 3' TES) + slight jitter outside corner
    import random
    rng = random.Random(42)
    for _ in range(42):
        dx = rng.gauss(0, 6.5)
        dy = rng.gauss(0, 4.5)
        cx = max(px0 + 4, min(x_tes - 4, x_tss + dx))
        cy = max(py0 + 4, min(y_tss - 4, y_tes + dy))
        s.circle(cx, cy, 2.0, fill=C["cobalt_dark"], opacity=0.85)
    # 2. Smooth exponential 5'-truncation band tapering rightward along the top edge!
    for _ in range(75):
        u = rng.expovariate(3.0)
        if u > 0.96:
            continue
        cx = x_tss + u * (x_tes - x_tss - 8)
        # Keep inside triangle (above diagonal)
        max_dy = (x_tes - cx) * (y_tss - y_tes) / (x_tes - x_tss)
        dy = min(max_dy - 4, abs(rng.gauss(0, 4.5)))
        s.circle(cx, y_tes + dy, 2.0, fill=C["cobalt"], opacity=0.78)
    # 3. Sparse 3'+5' interior truncation dots
    for _ in range(18):
        u = rng.uniform(0.04, 0.72)
        v = rng.uniform(0.05, 0.75) * (1.0 - u)
        cx = x_tss + u * (x_tes - x_tss)
        cy = y_tes + v * (y_tss - y_tes)
        s.circle(cx, cy, 1.8, fill=C["cobalt"], opacity=0.55)

    # Jitter kernel dashed ellipse around top-left corner + callout
    s.add(f'<ellipse cx="{x_tss:.1f}" cy="{y_tes:.1f}" rx="18" ry="13" fill="none" stroke="{C["ink"]}" stroke-width="1.2" stroke-dasharray="3,2"/>')
    s.line(184, 159, 112, 178, stroke=C["ink"], sw=1.1, marker_end="arr-ink")
    s.rich_text(188, 162, [("Endpoint Jitter Kernel ", ""), ("H", "it"), ("α", "sub")], size=8.8, weight="bold", fill=C["ink"])

    # Axis ticks & labels
    s.line(x_tss, py0 + ph, x_tss, py0 + ph + 4, stroke=C["ink"], sw=1.0)
    s.line(x_tes, py0 + ph, x_tes, py0 + ph + 4, stroke=C["ink"], sw=1.0)
    s.text(x_tss, py0 + ph + 15, "5' TSS", size=8.8, fill=C["ink"], anchor="middle")
    s.text(x_tes, py0 + ph + 15, "3' TES", size=8.8, fill=C["ink"], anchor="middle")
    s.text(px0 + pw / 2, py0 + ph + 30, "Read 5' Start Position", size=10.0, weight="bold", fill=C["ink"], anchor="middle")

    s.line(px0 - 4, y_tes, px0, y_tes, stroke=C["ink"], sw=1.0)
    s.line(px0 - 4, y_tss, px0, y_tss, stroke=C["ink"], sw=1.0)
    s.text(px0 - 8, y_tes + 3, "3' TES", size=8.8, fill=C["ink"], anchor="end")
    s.text(px0 - 8, y_tss + 3, "5' TSS", size=8.8, fill=C["ink"], anchor="end")
    s.text(22, py0 + ph / 2, "Read 3' End Position", size=10.0, weight="bold", fill=C["ink"], anchor="middle", rotate=-90)

    # Bottom takeaway pill
    s.rect(52, 434, 346, 26, fill=C["cobalt_soft"], stroke=C["cobalt"], sw=1.2, rx=4)
    s.rect(52, 434, 6, 26, fill=C["cobalt"], rx=2)
    s.text(228, 451, "Truncated reads explained by 1 isoform (no false subchain)", size=9.6, weight="bold", fill=C["cobalt_dark"], anchor="middle")

    s.write("fig4a_single_isoform.svg")


def build_fig4b():
    s = Svg(450, 466)
    _truncation_base(s, "True Long + True Shorter Isoform")

    x_tss, x_int, x_tes = 92.0, 216.0, 382.0
    exons_long = [(92, 134), (156, 194), (216, 254), (276, 316), (338, 382)]
    exons_short = [(216, 254), (276, 316), (338, 382)]

    s.text(84, 58, "Long Isoform", size=8.5, weight="bold", fill=C["cobalt_dark"], anchor="end")
    s.text(84, 82, "Shorter Isoform", size=8.5, weight="bold", fill=C["ochre_dark"], anchor="end")
    s.text(x_tss, 43, "5' TSS", size=8.6, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    s.text(x_tes, 43, "3' TES", size=8.6, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    s.text(x_int, 71, "Internal 5' TSS", size=8.4, weight="bold", fill=C["ochre_dark"], anchor="middle")

    s.transcript(55, exons_long, h=10, color=C["cobalt"], intron_style="arc", sw=1.2)
    s.transcript(82, exons_short, h=10, color=C["ochre"], intron_style="arc", sw=1.2)
    for i, (e1, e2) in enumerate(exons_long):
        s.text((e1 + e2) / 2, 58.3, f"E{i+1}", size=7.8, weight="bold", fill=C["white"], anchor="middle")
    for i, (e1, e2) in enumerate(exons_short, start=3):
        s.text((e1 + e2) / 2, 85.3, f"E{i}", size=7.8, weight="bold", fill=C["white"], anchor="middle")

    # Vertical alignment guides into the 2D plot
    s.line(x_tss, 64, x_tss, 378, stroke=C["cobalt_mid"], sw=1.0, dash="3,3")
    s.line(x_int, 90, x_int, 378, stroke=C["ochre_mid"], sw=1.1, dash="3,3")
    s.line(x_tes, 64, x_tes, 180, stroke=C["cobalt_mid"], sw=1.0, dash="3,3")

    # Mixed reads: 2 from long isoform, 3 concentrated at Internal 5' TSS
    s.text(84, 126, "Reads", size=9.0, weight="bold", fill=C["slate"], anchor="end")
    for idx, rs in enumerate([92, 132]):
        clipped = [(max(rs, e1), e2) for e1, e2 in exons_long if e2 > rs]
        s.transcript(104 + idx * 11, clipped, h=4.5, color=C["slate"], intron_style="line", sw=0.8)
    for idx, rs in enumerate([216, 218, 215, 224]):
        clipped = [(max(rs, e1), e2) for e1, e2 in exons_short if e2 > rs]
        s.transcript(126 + idx * 10, clipped, h=4.5, color=C["ochre"], intron_style="line", sw=0.85)

    # 2D scatter plot (identical frame as 4a)
    px0, py0, pw, ph = 74.0, 168.0, 330.0, 224.0
    s.rect(px0, py0, pw, ph, fill=C["white"], stroke=C["ink"], sw=1.1)
    y_tes, y_tss = 188.0, 374.0
    # Nested triangle height at x_int
    y_int_diag = y_tes + (x_tes - x_int) * (y_tss - y_tes) / (x_tes - x_tss)

    s.line(px0, y_tss + (x_tss - px0) * (y_tss - y_tes) / (x_tes - x_tss),
           px0 + pw, y_tes - (px0 + pw - x_tes) * (y_tss - y_tes) / (x_tes - x_tss),
           stroke=C["graphite"], sw=1.0, dash="4,3")
    # Outer cobalt triangle
    s.polygon([(x_tss, y_tes), (x_tes, y_tes), (x_tss, y_tss)], fill=C["cobalt_soft"], stroke=C["cobalt"], sw=1.7)
    # Nested ochre triangle
    s.polygon([(x_int, y_tes), (x_tes, y_tes), (x_int, y_int_diag)], fill=C["ochre_soft"], stroke=C["ochre"], sw=2.0)
    s.text(176, 344, "start = end", size=9.0, fill=C["graphite"], italic=True, anchor="middle", rotate=-32.5)

    import random
    rng = random.Random(101)
    # Long isoform reads (corner + smooth top-edge truncation band)
    for _ in range(28):
        cx = max(px0 + 4, min(x_tes - 4, x_tss + rng.gauss(0, 6.0)))
        cy = max(py0 + 4, min(y_tss - 4, y_tes + rng.gauss(0, 4.2)))
        s.circle(cx, cy, 2.0, fill=C["cobalt_dark"], opacity=0.85)
    for _ in range(42):
        u = rng.expovariate(2.8)
        if u > 0.94:
            continue
        cx = x_tss + u * (x_tes - x_tss - 8)
        max_dy = (x_tes - cx) * (y_tss - y_tes) / (x_tes - x_tss)
        dy = min(max_dy - 4, abs(rng.gauss(0, 5.0)))
        s.circle(cx, y_tes + dy, 2.0, fill=C["cobalt"], opacity=0.72)
    for _ in range(14):
        u = rng.uniform(0.05, 0.55)
        v = rng.uniform(0.08, 0.72) * (1.0 - u)
        s.circle(x_tss + u * (x_tes - x_tss), y_tes + v * (y_tss - y_tes), 1.8, fill=C["cobalt"], opacity=0.55)

    # Shorter isoform reads: SHARP dense ochre pileup in upper-left corner of nested triangle + short tail
    for _ in range(52):
        cx = max(x_int - 4, min(x_tes - 4, x_int + 10 + rng.gauss(0, 5.5)))
        cy = max(y_tes - 2, min(y_int_diag - 6, y_tes + 7 + rng.gauss(0, 4.2)))
        s.circle(cx, cy, 2.1, fill=C["ochre"], opacity=0.92)
    for _ in range(20):
        u = rng.expovariate(3.5)
        if u > 0.9:
            continue
        cx = x_int + 12 + u * (x_tes - x_int - 18)
        max_dy = (x_tes - cx) * (y_tss - y_tes) / (x_tes - x_tss)
        dy = min(max_dy - 4, abs(rng.gauss(0, 4.5)))
        s.circle(cx, y_tes + dy, 1.9, fill=C["ochre_dark"], opacity=0.78)

    # Callout pointing to excess endpoint density
    s.line(292, 270, 236, 208, stroke=C["ochre_dark"], sw=1.3, marker_end="arr-ochre")
    s.text(296, 276, "Excess Endpoint", size=8.8, weight="bold", fill=C["ochre_dark"])
    s.text(296, 288, "Density (2nd isoform)", size=8.4, fill=C["ochre_dark"])

    # Axis ticks & labels
    for tx, lbl, col in [(x_tss, "5' TSS", C["ink"]), (x_int, "Internal 5' TSS", C["ochre_dark"]), (x_tes, "3' TES", C["ink"])]:
        s.line(tx, py0 + ph, tx, py0 + ph + 4, stroke=C["ink"], sw=1.0)
        s.text(tx, py0 + ph + 15, lbl, size=8.4, weight="bold" if col != C["ink"] else "normal", fill=col, anchor="middle")
    s.text(px0 + pw / 2, py0 + ph + 30, "Read 5' Start Position", size=10.0, weight="bold", fill=C["ink"], anchor="middle")

    s.line(px0 - 4, y_tes, px0, y_tes, stroke=C["ink"], sw=1.0)
    s.line(px0 - 4, y_tss, px0, y_tss, stroke=C["ink"], sw=1.0)
    s.text(px0 - 8, y_tes + 3, "3' TES", size=8.8, fill=C["ink"], anchor="end")
    s.text(px0 - 8, y_tss + 3, "5' TSS", size=8.8, fill=C["ink"], anchor="end")
    s.text(22, py0 + ph / 2, "Read 3' End Position", size=10.0, weight="bold", fill=C["ink"], anchor="middle", rotate=-90)

    # Bottom takeaway pill
    s.rect(52, 434, 346, 26, fill=C["ochre_soft"], stroke=C["ochre"], sw=1.2, rx=4)
    s.rect(52, 434, 6, 26, fill=C["ochre"], rx=2)
    s.text(228, 451, "Concentrated start peak requires 2nd isoform", size=9.6, weight="bold", fill=C["ochre_dark"], anchor="middle")

    s.write("fig4b_two_isoforms.svg")


# =============================================================================
# FIGURE 4: Objective & Optimization Loop (fig3a + fig3b; pairs with fig3c SVG)
# =============================================================================
def build_fig3a():
    s = Svg(920, 152)
    s.rect(6, 6, 908, 140, fill=C["paper"], stroke=C["slate"], sw=1.2, rx=7)
    s.text(460, 30, "Penalized Generative Objective Over Splice-Graph Paths", size=13.0, weight="bold", fill=C["ink"], anchor="middle")

    # Left card: Read Mixture Log-Likelihood
    s.rect(24, 46, 374, 86, fill=C["white"], stroke=C["cobalt"], sw=1.4, rx=5)
    s.rect(24, 46, 374, 8, fill=C["cobalt"], rx=2)
    s.text(211, 74, "Read Mixture Log-Likelihood", size=11.5, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    s.rich_text(
        211, 96,
        [("∑", ""), ("c", "sub"), (" ", ""), ("n", "it"), ("c", "sub"), (" log( (1 − ε) ∑", ""), ("p∈S", "sub"),
         (" θ", ""), ("p", "sub"), (" ", ""), ("L", "it"), ("cp", "sub"), ("  +  ε ", ""), ("q", "it"), ("c", "sub"), (" )", "")],
        size=10.5, weight="bold", fill=C["ink"], anchor="middle",
    )
    s.text(211, 118, "Truncation geometry  ·  Endpoint jitter  ·  Multi-junction phasing", size=9.0, fill=C["graphite"], anchor="middle")

    # Minus sign
    s.text(426, 97, "−", size=28.0, weight="bold", fill=C["ink"], anchor="middle")

    # Right card: Prior-Shifted Sparsity Penalty (mathematically accurate: c_p = clip(c_base - l_p))
    s.rect(454, 46, 442, 86, fill=C["white"], stroke=C["slate"], sw=1.4, rx=5)
    s.rect(454, 46, 221, 8, fill=C["slate"], rx=2)
    s.rect(675, 46, 221, 8, fill=C["pine"], rx=2)
    s.rich_text(
        675, 74,
        [("Prior-Shifted Sparsity Penalty   ∑", ""), ("p∈S", "sub"), (" ", ""), ("c", "it"), ("p", "sub")],
        size=11.5, weight="bold", fill=C["ink"], anchor="middle",
    )

    # Two nested sub-pills inside showing exact relationship c_p = clip(c_base - l_p)
    s.rect(468, 86, 186, 36, fill=C["slate_soft"], stroke=C["stone"], sw=0.9, rx=4)
    s.rich_text(561, 101, [("BIC Complexity  ", ""), ("c", "it"), ("base", "sub")], size=9.4, weight="bold", fill=C["slate"], anchor="middle")
    s.text(561, 115, "Depth- & junction-scaled penalty", size=8.2, fill=C["graphite"], anchor="middle")

    s.text(668, 109, "−", size=16.0, weight="bold", fill=C["ink"], anchor="middle")

    s.rect(682, 86, 200, 36, fill=C["pine_soft"], stroke=C["pine"], sw=0.9, rx=4)
    s.rich_text(782, 101, [("Structural Prior  ℓ", ""), ("p", "sub")], size=9.4, weight="bold", fill=C["pine"], anchor="middle")
    s.text(782, 115, "36-feature GBDT (splice & completeness)", size=8.2, fill=C["slate"], anchor="middle")

    s.write("fig3a_objective.svg")


def build_fig3b():
    s = Svg(520, 360)
    s.text(260, 22, "Alternating Active-Set Optimization Loop", size=13.0, weight="bold", fill=C["ink"], anchor="middle")

    # Card 1: Top-left Active-Set EM / Newton
    s.rect(14, 44, 204, 128, fill=C["white"], stroke=C["cobalt"], sw=1.3, rx=6)
    s.pill(14, 44, 204, 24, "1. Active-Set EM / Newton", fill=C["cobalt"], text_color=C["white"], size=10.2, rx=4)
    # Bar chart of weights theta with up/down arrows
    bx0, by0 = 46, 140
    s.line(bx0, 82, bx0, by0, stroke=C["ink"], sw=1.0)
    s.line(bx0, by0, 198, by0, stroke=C["ink"], sw=1.0)
    s.rich_text(32, 112, [("θ", ""), ("p", "sub")], size=9.5, weight="bold", fill=C["slate"], anchor="middle")
    for idx, (bh, up) in enumerate([(32, True), (46, False), (22, True), (36, False)]):
        bx = bx0 + 14 + idx * 34
        s.rect(bx, by0 - bh, 18, bh, fill=C["cobalt"], rx=1.2)
        if up:
            s.line(bx + 9, by0 - bh - 4, bx + 9, by0 - bh - 18, stroke=C["pine"], sw=1.4, marker_end="arr-pine")
        else:
            s.line(bx + 9, by0 - bh - 18, bx + 9, by0 - bh - 4, stroke=C["crimson"], sw=1.4, marker_end="arr-crimson")
    s.text(116, 160, "Re-allocate ambiguous reads", size=9.2, fill=C["slate"], anchor="middle")

    # Card 2: Top-right Phased DP Pricing
    s.rect(302, 44, 204, 128, fill=C["white"], stroke=C["ochre"], sw=1.3, rx=6)
    s.pill(302, 44, 204, 24, "2. Exact Phased DP Pricing", fill=C["ochre"], text_color=C["white"], size=10.2, rx=4)
    # Clean 4-exon splice DAG with ochre novel arc
    ex_xs = [334, 380, 426, 472]
    ey = 118
    s.line(316, ey, 492, ey, stroke=C["stone"], sw=1.2)
    s.path(f"M {ex_xs[0]+12} {ey-8} Q 403 78 {ex_xs[3]-12} {ey-8}", stroke=C["ochre"], sw=2.0, marker_end="arr-ochre")
    s.path(f"M {ex_xs[0]+12} {ey+8} Q 380 144 {ex_xs[2]-12} {ey+8}", stroke=C["cobalt_mid"], sw=1.2)
    s.path(f"M {ex_xs[1]+12} {ey+8} Q 426 144 {ex_xs[3]-12} {ey+8}", stroke=C["cobalt_mid"], sw=1.2)
    s.text(448, 84, "New Path", size=8.8, weight="bold", fill=C["ochre_dark"])
    for i, ex in enumerate(ex_xs):
        hl = i in (0, 3)
        s.rect(ex - 13, ey - 9, 26, 18, fill=C["ochre_soft"] if hl else C["white"],
               stroke=C["ochre"] if hl else C["slate"], sw=1.2, rx=3)
        s.text(ex, ey + 3.2, f"E{i+1}", size=8.6, weight="bold", fill=C["ochre_dark"] if hl else C["ink"], anchor="middle")
    s.text(404, 160, "Add path if gradient > 0", size=9.2, fill=C["ochre_dark"], weight="bold", anchor="middle")

    # Card 3: Bottom-center Backward LLR Pruning
    s.rect(144, 212, 224, 132, fill=C["white"], stroke=C["slate"], sw=1.3, rx=6)
    s.pill(144, 212, 224, 24, "3. Backward LLR Pruning", fill=C["slate"], text_color=C["white"], size=10.2, rx=4)
    # LLR bars vs dashed penalty threshold c_p
    lx0, ly0 = 176, 314
    s.line(lx0, 248, lx0, ly0, stroke=C["ink"], sw=1.0)
    s.line(lx0, ly0, 344, ly0, stroke=C["ink"], sw=1.0)
    # Dashed threshold line
    s.line(lx0, 282, 344, 282, stroke=C["crimson"], sw=1.3, dash="4,3")
    s.rich_text(344, 276, [("Threshold ", ""), ("c", "it"), ("p", "sub")], size=8.2, weight="bold", fill=C["crimson"], anchor="end")
    for idx, (bh, keep) in enumerate([(52, True), (44, True), (38, True), (16, False)]):
        bx = lx0 + 16 + idx * 36
        s.rect(bx, ly0 - bh, 20, bh, fill=C["cobalt"] if keep else C["crimson_soft"],
               stroke=C["cobalt_dark"] if keep else C["crimson"], sw=1.0, rx=1.2)
        if not keep:
            s.line(bx + 4, ly0 - bh + 4, bx + 16, ly0 - 4, stroke=C["crimson"], sw=1.6)
            s.line(bx + 16, ly0 - bh + 4, bx + 4, ly0 - 4, stroke=C["crimson"], sw=1.6)
    s.rich_text(256, 333, [("Drop candidates with ΔLL < ", ""), ("c", "it"), ("p", "sub")], size=9.2, fill=C["slate"], anchor="middle")

    # Crisp cycle arrows
    # 1 -> 2 (top)
    s.path("M 222 92 Q 260 76 296 92", stroke=C["slate"], sw=2.2, marker_end="arr-slate")
    # 2 -> 3 (right)
    s.path("M 424 176 Q 422 232 374 252", stroke=C["slate"], sw=2.2, marker_end="arr-slate")
    # 3 -> 1 (left)
    s.path("M 140 252 Q 88 232 90 178", stroke=C["slate"], sw=2.2, marker_end="arr-slate")

    # Exit arrow: Converged Sparse Support
    s.line(370, 294, 404, 294, stroke=C["pine"], sw=2.2, marker_end="arr-pine")
    s.text(412, 290, "Converged", size=9.4, weight="bold", fill=C["pine"])
    s.rich_text(412, 304, [("Sparse Support ", ""), ("S", "it"), ("*", "sup")], size=9.4, weight="bold", fill=C["pine"])

    s.write("fig3b_optimization_loop.svg")


# =============================================================================
# FIGURE 5: Self-Calibrating Bayesian Endpoint Placement (fig5a + fig5b)
# =============================================================================
def build_fig5a():
    s = Svg(300, 410)
    s.text(150, 22, "Self-Calibration", size=12.5, weight="bold", fill=C["ink"], anchor="middle")
    s.text(150, 46, "Single-isoform reference locus", size=9.5, fill=C["slate"], anchor="middle")

    # Reference transcript (3 exons)
    exons = [(38, 98), (126, 178), (206, 266)]
    s.text(38, 63, "5' TSS", size=8.5, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    s.text(266, 63, "3' TES", size=8.5, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    s.transcript(78, exons, h=11, color=C["cobalt"], intron_style="arc", sw=1.2)
    for i, (e1, e2) in enumerate(exons):
        s.text((e1 + e2) / 2, 81.5, f"Exon {i+1}", size=7.8, weight="bold", fill=C["white"], anchor="middle")

    s.line(38, 86, 38, 178, stroke=C["cobalt_mid"], sw=1.0, dash="3,3")
    s.line(266, 86, 266, 178, stroke=C["cobalt_mid"], sw=1.0, dash="3,3")

    # Aligned reads: top 3 reach 5' TSS (cobalt), bottom 3 truncated (slate)
    starts = [38, 40, 43, 62, 134, 158]
    for idx, rs in enumerate(starts):
        ry = 100 + idx * 13
        clipped = [(max(rs, e1), e2) for e1, e2 in exons if e2 > rs]
        s.transcript(ry, clipped, h=5.5, color=C["cobalt"] if idx < 3 else C["slate"], intron_style="line", sw=0.9)
    s.text(150, 188, "Aligned Reads", size=9.2, weight="bold", fill=C["slate"], anchor="middle")

    # Learned Library Completeness vertical gauge
    s.text(150, 218, "Learned Library Completeness (p̂₅)", size=9.8, weight="bold", fill=C["ink"], anchor="middle")
    gx, gy, gw, gh = 78, 232, 30, 144
    n_seg = 12
    for i in range(n_seg):
        t = i / (n_seg - 1)  # 0 at top (high completeness), 1 at bottom (low)
        # Interpolate cobalt (#1A4B8C) -> slate (#6B7280)
        r = int(0x1A + t * (0x6B - 0x1A))
        g = int(0x4B + t * (0x72 - 0x4B))
        b = int(0x8C + t * (0x80 - 0x8C))
        seg_h = gh / n_seg
        s.rect(gx, gy + i * seg_h, gw, seg_h - 1.5, fill=f"#{r:02x}{g:02x}{b:02x}", rx=1.2)
    s.rect(gx, gy, gw, gh, fill="none", stroke=C["slate"], sw=1.0, rx=2)

    # High completeness callout (85%)
    y_hi = gy + 0.15 * gh
    s.line(gx + gw + 2, y_hi, gx + gw + 18, y_hi, stroke=C["cobalt_dark"], sw=1.4)
    s.text(gx + gw + 22, y_hi - 2, "High (0.80–0.90):", size=8.8, weight="bold", fill=C["cobalt_dark"])
    s.text(gx + gw + 22, y_hi + 10, "PacBio HiFi / ONT R10", size=8.3, fill=C["slate"])

    # Low completeness callout (15%)
    y_lo = gy + 0.85 * gh
    s.line(gx + gw + 2, y_lo, gx + gw + 18, y_lo, stroke=C["slate"], sw=1.4)
    s.text(gx + gw + 22, y_lo - 2, "Low (~0.15):", size=8.8, weight="bold", fill=C["slate"])
    s.text(gx + gw + 22, y_lo + 10, "Truncated ONT", size=8.3, fill=C["graphite"])

    s.text(150, 396, "Estimated directly from single-isoform loci", size=8.6, fill=C["graphite"], italic=True, anchor="middle")

    s.write("fig5a_self_calibration.svg")


def build_fig5b():
    s = Svg(600, 410)
    s.text(322, 22, "Adaptive Posterior End Placement Across Regimes", size=12.5, weight="bold", fill=C["ink"], anchor="middle")

    # Column headers
    s.text(192, 46, "Matches Reference End", size=10.5, weight="bold", fill=C["ink"], anchor="middle")
    s.text(452, 46, "Biologically Shifted End", size=10.5, weight="bold", fill=C["ink"], anchor="middle")

    # Row headers (rotated)
    s.text(24, 144, "High Completeness", size=10.0, weight="bold", fill=C["cobalt_dark"], anchor="middle", rotate=-90)
    s.text(38, 144, "(PacBio / ONT R10)", size=8.8, fill=C["slate"], anchor="middle", rotate=-90)
    s.text(24, 314, "Low Completeness", size=10.0, weight="bold", fill=C["slate"], anchor="middle", rotate=-90)
    s.text(38, 314, "(Truncated ONT)", size=8.8, fill=C["graphite"], anchor="middle", rotate=-90)

    # Outer 2x2 grid frame
    gx, gy, cw, ch = 56.0, 56.0, 266.0, 170.0
    s.rect(gx, gy, cw * 2, ch * 2, fill=C["white"], stroke=C["ink"], sw=1.1)
    s.line(gx + cw, gy, gx + cw, gy + ch * 2, stroke=C["ink"], sw=1.0)
    s.line(gx, gy + ch, gx + cw * 2, gy + ch, stroke=C["ink"], sw=1.0)

    def draw_density_cell(col_i: int, row_i: int, mode: str, pill_text: str, pill_col: str):
        cx0 = gx + col_i * cw
        cy0 = gy + row_i * ch
        ax_l = cx0 + 18
        ax_r = cx0 + cw - 18
        ax_t = cy0 + 26
        ax_b = cy0 + ch - 40
        aw = ax_r - ax_l
        ah = ax_b - ax_t

        # Axes
        s.line(ax_l, ax_t, ax_l, ax_b, stroke=C["slate"], sw=0.9)
        s.line(ax_l, ax_b, ax_r, ax_b, stroke=C["slate"], sw=0.9)

        # Reference 5' TSS line at x = 0.28 along axis (transcript runs 5' -> 3' rightward!)
        x_ref = ax_l + 0.28 * aw
        s.line(x_ref, ax_t - 4, x_ref, ax_b, stroke=C["ink"], sw=1.1, dash="4,3")
        s.text(x_ref, ax_t - 9, "Ref End", size=8.6, weight="bold", fill=C["slate"], anchor="middle")
        # Small 5' -> 3' direction hint at bottom right
        s.text(ax_r, ax_b + 10, "5' → 3' (inward)", size=7.2, fill=C["graphite"], anchor="end")

        pts = []
        n_pts = 80
        if mode == "high_match":
            # Sharp cobalt peak centered at Ref End (u = 0.28)
            for k in range(n_pts + 1):
                u = k / n_pts
                val = math.exp(-0.5 * ((u - 0.28) / 0.042) ** 2)
                pts.append((ax_l + u * aw, ax_b - val * (ah - 6)))
            fill_c, stroke_c = C["cobalt_soft"], C["cobalt"]
        elif mode == "high_shift":
            # Sharp ochre peak cleanly downstream (rightward) at u = 0.68
            for k in range(n_pts + 1):
                u = k / n_pts
                val = math.exp(-0.5 * ((u - 0.68) / 0.048) ** 2)
                pts.append((ax_l + u * aw, ax_b - val * (ah - 6)))
            fill_c, stroke_c = C["ochre_soft"], C["ochre"]
        elif mode == "low_match":
            # CORRECT DIRECTION: ragged 5' truncation tail decaying RIGHTWARD (inward/downstream of Ref End!)
            for k in range(n_pts + 1):
                u = k / n_pts
                if u < 0.26:
                    val = 0.0
                else:
                    d = u - 0.28
                    # Small rise at Ref End + broad exponential inward truncation tail to the right
                    ramp = 1.0 / (1.0 + math.exp(-(u - 0.28) / 0.015))
                    val = ramp * (0.72 * math.exp(-max(0.0, d) * 3.4) + 0.06 * math.exp(-0.5 * ((u - 0.45) / 0.14) ** 2))
                pts.append((ax_l + u * aw, ax_b - val * (ah - 6)))
            fill_c, stroke_c = C["slate_soft"], C["slate"]
            s.text(ax_l + 0.68 * aw, ax_t + 34, "Inward 5' truncation", size=8.0, fill=C["graphite"], anchor="middle", italic=True)
        else:
            # Low completeness + genuine shifted end: concentrated ochre peak at u = 0.68 + small inward tail
            for k in range(n_pts + 1):
                u = k / n_pts
                peak = 0.94 * math.exp(-0.5 * ((u - 0.68) / 0.045) ** 2)
                tail = (0.20 * math.exp(-max(0.0, u - 0.68) * 5.0)) if u >= 0.68 else 0.0
                val = min(1.0, max(peak, tail))
                pts.append((ax_l + u * aw, ax_b - val * (ah - 6)))
            fill_c, stroke_c = C["ochre_soft"], C["ochre"]

        d_fill = f"M {ax_l:.2f} {ax_b:.2f} " + " ".join(f"L {px:.2f} {py:.2f}" for px, py in pts) + f" L {ax_r:.2f} {ax_b:.2f} Z"
        d_line = f"M {pts[0][0]:.2f} {pts[0][1]:.2f} " + " ".join(f"L {px:.2f} {py:.2f}" for px, py in pts[1:])
        s.path(d_fill, fill=fill_c)
        s.path(d_line, stroke=stroke_c, sw=1.8)

        # Action pill at bottom of cell
        s.pill(cx0 + 16, cy0 + ch - 26, cw - 32, 20, pill_text, fill=pill_col, text_color=C["white"], size=9.2, rx=3)

    draw_density_cell(0, 0, "high_match", "Keep Reference End", C["cobalt"])
    draw_density_cell(1, 0, "high_shift", "Accept Read-Anchored End", C["ochre"])
    draw_density_cell(0, 1, "low_match", "Retain Reference Anchor", C["pine"])
    draw_density_cell(1, 1, "low_shift", "Promote Supported Shift", C["ochre"])

    s.write("fig5b_posterior_matrix.svg")


# =============================================================================
# FIGURE 6: Multi-Sample & Cross-Platform Cohorts (fig6a + fig6b + fig6c)
# Exact identical 310x430 dimensions for uniform 3-column Typst grid alignment!
# =============================================================================
def build_fig6a():
    s = Svg(310, 430)
    s.rect(4, 4, 302, 422, fill=C["white"], stroke=C["slate"], sw=1.3, rx=7)
    s.text(155, 28, "Call & Join (Independent)", size=12.0, weight="bold", fill=C["ink"], anchor="middle")
    s.text(155, 43, "Independent assembly per sample", size=9.0, fill=C["graphite"], anchor="middle")

    samples = [
        ("ONT cDNA", C["cobalt"], 58),
        ("ONT Direct RNA", C["pine"], 144),
        ("PacBio Kinnex", C["crimson"], 230),
    ]
    for label, col, sy in samples:
        s.rect(18, sy, 274, 74, fill=C["paper"], stroke=C["stone"], sw=1.0, rx=5)
        s.pill(26, sy + 6, 98, 17, label, fill=col, text_color=C["white"], size=8.4, rx=8)
        # Main expressed isoform (3 exons) + missed rare skipped isoform (dashed ochre below)
        ex = [(34, 62), (96, 126), (174, 206), (242, 274)]
        s.transcript(sy + 40, ex, h=7.5, color=C["slate"], intron_style="arc", intron_color=col, sw=1.4)
        # Dashed missed rare junction arc below
        s.path(f"M 62 {sy+44} Q 152 {sy+66} 242 {sy+44}", stroke=C["ochre"], sw=1.3, dash="4,3")
        s.text(152, sy + 66, "× Missed (below threshold)", size=8.2, weight="bold", fill=C["crimson"], anchor="middle")

    # Converging arrows down to Post-hoc GTF Merge
    s.line(96, 308, 135, 330, stroke=C["slate"], sw=1.3, marker_end="arr-slate")
    s.line(155, 308, 155, 329, stroke=C["slate"], sw=1.3, marker_end="arr-slate")
    s.line(214, 308, 175, 330, stroke=C["slate"], sw=1.3, marker_end="arr-slate")

    s.rect(42, 334, 226, 44, fill=C["white"], stroke=C["stone"], sw=1.1, rx=5)
    s.text(155, 353, "Post-hoc GTF Merge", size=10.2, weight="bold", fill=C["ink"], anchor="middle")
    s.text(155, 368, "Union of disjoint per-sample calls", size=8.5, fill=C["graphite"], anchor="middle")

    s.pill(14, 392, 282, 24, "Misses shared rare isoforms", fill=C["crimson"], text_color=C["white"], size=9.6, rx=4)
    s.write("fig6a_call_join.svg")


def build_fig6b():
    s = Svg(310, 430)
    s.rect(4, 4, 302, 422, fill=C["white"], stroke=C["slate"], sw=1.3, rx=7)
    s.text(155, 28, "Join & Call (Read Pooling)", size=12.0, weight="bold", fill=C["ink"], anchor="middle")
    s.text(155, 43, "Pool all reads into single assembly", size=9.0, fill=C["graphite"], anchor="middle")

    # 3 colored read stacks at top
    stacks = [
        ("ONT cDNA", 24, [C["cobalt"], C["cobalt"], C["ochre"], C["cobalt"], C["cobalt"]]),
        ("ONT dRNA", 118, [C["pine"], C["pine"], C["pine"], C["ochre"], C["pine"]]),
        ("PB Kinnex", 212, [C["crimson"], C["crimson"], C["crimson"], C["ochre"], C["crimson"]]),
    ]
    for label, sx, cols_r in stacks:
        s.text(sx + 37, 68, label, size=8.8, weight="bold", fill=cols_r[0], anchor="middle")
        for i, rc in enumerate(cols_r):
            off = (i % 3) * 6
            s.rect(sx + off, 76 + i * 11, 74 - off, 6, fill=rc, rx=1.2)

    # Arrows converging to Merged Read Pool
    s.line(61, 136, 126, 162, stroke=C["cobalt"], sw=1.4, marker_end="arr-cobalt")
    s.line(155, 136, 155, 160, stroke=C["pine"], sw=1.4, marker_end="arr-pine")
    s.line(249, 136, 184, 162, stroke=C["crimson"], sw=1.4, marker_end="arr-crimson")

    # Merged Read Pool box (homogenized gray reads)
    s.rect(52, 164, 206, 86, fill=C["paper"], stroke=C["slate"], sw=1.1, rx=5)
    s.text(155, 182, "Merged Read Pool", size=10.2, weight="bold", fill=C["ink"], anchor="middle")
    for i in range(6):
        off = (i * 11) % 34
        s.rect(68 + off, 191 + i * 9, 174 - off - (i % 2) * 14, 5.2, fill=C["slate"] if i % 2 == 0 else C["graphite"], rx=1.0)

    s.line(155, 252, 155, 274, stroke=C["slate"], sw=1.6, marker_end="arr-slate")

    # Single Joint Assembly histogram (mixed gray distribution)
    s.rect(52, 276, 206, 102, fill=C["white"], stroke=C["stone"], sw=1.1, rx=5)
    hx, hy = 82, 336
    s.line(hx, hy, hx + 146, hy, stroke=C["ink"], sw=1.0)
    heights = [8, 15, 24, 34, 44, 52, 42, 31, 22, 14, 9]
    for i, hh in enumerate(heights):
        s.rect(hx + 8 + i * 12, hy - hh, 9, hh, fill=C["slate"], rx=1.0)
    s.text(155, 353, "Single Joint Assembly", size=10.0, weight="bold", fill=C["ink"], anchor="middle")
    s.text(155, 368, "Averaged abundances & error profile", size=8.4, fill=C["graphite"], anchor="middle")

    s.pill(14, 392, 282, 24, "Erases sample abundances & error models", fill=C["crimson"], text_color=C["white"], size=9.2, rx=4)
    s.write("fig6b_join_call.svg")


def build_fig6c():
    s = Svg(310, 430)
    s.rect(4, 4, 302, 422, fill=C["white"], stroke=C["cobalt"], sw=1.8, rx=7)
    s.text(155, 28, "Isobath Cohort Mixture (Joint)", size=12.0, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    s.text(155, 43, "Joint support · independent per-sample θ⁽ᵏ⁾", size=9.0, fill=C["slate"], anchor="middle")

    # Top card: Shared Union Splice Graph recovering rare ochre isoform
    s.rect(18, 56, 274, 88, fill=C["cobalt_soft"], stroke=C["cobalt"], sw=1.2, rx=5)
    s.text(155, 74, "Shared Union Splice Graph", size=10.2, weight="bold", fill=C["cobalt_dark"], anchor="middle")
    ex = [(30, 68), (94, 132), (160, 198), (226, 276)]
    # Annotated splice arcs above
    for (x1, x2), (nx1, nx2) in zip(ex, ex[1:]):
        s.path(f"M {x2} 96 Q {(x2+nx1)/2:.1f} 80 {nx1} 96", stroke=C["cobalt_dark"], sw=1.4)
    s.path("M 68 96 Q 147 72 226 96", stroke=C["cobalt"], sw=1.2)
    # Recovered shared rare ochre arc below!
    s.path("M 68 108 Q 147 130 226 108", stroke=C["ochre"], sw=2.2)
    for i, (e1, e2) in enumerate(ex):
        s.rect(e1, 95, e2 - e1, 13, fill=C["cobalt_dark"], rx=2)
        s.text((e1 + e2) / 2, 104.5, f"E{i+1}", size=8.0, weight="bold", fill=C["white"], anchor="middle")
    s.text(155, 136, "Shared Rare Isoform (Recovered)", size=8.4, weight="bold", fill=C["ochre_dark"], anchor="middle")

    # Clean upward pooling arrow into Shared Union Splice Graph
    s.line(74, 177, 74, 148, stroke=C["cobalt_dark"], sw=1.8, marker_end="arr-cobalt")
    s.pill(86, 152, 160, 18, "Pooled Structural & End Odds", fill=C["white"],
           text_color=C["cobalt_dark"], stroke=C["cobalt_mid"], sw=0.9, size=8.0, rx=9)

    # Three independent per-sample cards below (each with distinct abundances & error model)
    sample_cards = [
        ("ONT cDNA", C["cobalt"], [24, 34, 14], "θ⁽¹⁾, p̂⁽¹⁾, ε₁", 178),
        ("ONT Direct RNA", C["pine"], [36, 22, 18], "θ⁽²⁾, p̂⁽²⁾, ε₂", 248),
        ("PacBio Kinnex", C["crimson"], [18, 32, 26], "θ⁽³⁾, p̂⁽³⁾, ε₃", 318),
    ]
    for label, col, heights, sym, sy in sample_cards:
        s.rect(18, sy, 274, 60, fill=C["paper"], stroke=col, sw=1.1, rx=5)
        s.rect(18, sy, 5, 60, fill=col, rx=2)
        s.text(32, sy + 24, label, size=9.6, weight="bold", fill=col)
        s.text(32, sy + 42, sym, size=8.6, fill=C["slate"])
        # Distinct per-sample mini bar chart (including ochre bar for recovered rare isoform!)
        bx0, by0 = 132, sy + 48
        s.line(bx0, by0, bx0 + 62, by0, stroke=C["ink"], sw=0.9)
        bar_cols = [col, C["ochre"], C["slate"]]
        for i, (bh, bc) in enumerate(zip(heights, bar_cols)):
            s.rect(bx0 + 6 + i * 18, by0 - bh, 12, bh, fill=bc, rx=1.2)
        s.text(204, sy + 26, "Independent", size=8.2, weight="bold", fill=C["ink"])
        s.text(204, sy + 38, "simplex &", size=8.0, fill=C["graphite"])
        s.text(204, sy + 49, "error model", size=8.0, fill=C["graphite"])

    s.pill(14, 392, 282, 24, "Full cohort power + cross-platform heterogeneity",
           fill=C["cobalt"], text_color=C["white"], size=9.0, rx=4)
    s.write("fig6c_isobath_cohort.svg")


def main():
    build_fig1()
    build_fig2a()
    build_fig2b()
    build_fig4a()
    build_fig4b()
    build_fig3a()
    build_fig3b()
    build_fig5a()
    build_fig5b()
    build_fig6a()
    build_fig6b()
    build_fig6c()
    print("All 12 vector schematic SVGs built cleanly.")


if __name__ == "__main__":
    main()
