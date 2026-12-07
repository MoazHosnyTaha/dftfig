"""Label placement for scatter plots: no label over a marker, another label or a fixed note.

Fixed offsets (every label 9 points to the right or left of its point) work for two or three
well-separated points and fail as soon as two neighbours sit close together, which the
four-compound figures of a case study do all the time. This module measures instead: for each
label it tries a ring of candidate positions around the point, scores each against what is
already there (markers, labels placed so far, fixed text, the axes edge, leader lines), keeps
the cheapest and then refines. Everything is computed in points, so the result does not
depend on the figure's dpi.

The search is deterministic - no random restarts - so a figure redrawn from the same results
looks the same.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

#: Directions tried around a point (degrees, 0 = right, 90 = up) and distances (points) from
#: the marker edge to the nearest edge of the label.
ANGLES = tuple(range(0, 360, 20))
RADII = (3.0, 9.0, 16.0, 26.0, 40.0, 58.0)

#: Gap kept around markers and between labels, points.
PAD = 2.0

#: A leader line is drawn only when the label is further than this from the marker edge.
LEADER_FROM = 8.0


@dataclass
class Box:
    x0: float
    y0: float
    x1: float
    y1: float

    @property
    def w(self) -> float:
        return self.x1 - self.x0

    @property
    def h(self) -> float:
        return self.y1 - self.y0

    def inflated(self, d: float) -> Box:
        return Box(self.x0 - d, self.y0 - d, self.x1 + d, self.y1 + d)

    def overlap_area(self, o: Box) -> float:
        dx = min(self.x1, o.x1) - max(self.x0, o.x0)
        dy = min(self.y1, o.y1) - max(self.y0, o.y0)
        return dx * dy if dx > 0 and dy > 0 else 0.0

    def nearest_point(self, px: float, py: float) -> tuple[float, float]:
        return (min(max(px, self.x0), self.x1), min(max(py, self.y0), self.y1))


@dataclass
class Placement:
    """Where one label went: its box (axes-pixel-free, in points relative to the point), the
    offset of the text anchor from the marker, and whether a leader line is worthwhile."""
    dx: float            # text centre minus marker centre, points
    dy: float
    radius: float        # marker edge to nearest label edge, points
    angle: float         # degrees
    leader: bool
    cost: float


def _seg_hits_box(p0, p1, b: Box) -> bool:
    """Does the segment p0-p1 pass through the box (slab method)?"""
    (x0, y0), (x1, y1) = p0, p1
    dx, dy = x1 - x0, y1 - y0
    t0, t1 = 0.0, 1.0
    for p, q in ((-dx, x0 - b.x0), (dx, b.x1 - x0), (-dy, y0 - b.y0), (dy, b.y1 - y0)):
        if p == 0:
            if q < 0:
                return False
        else:
            t = q / p
            if p < 0:
                t0 = max(t0, t)
            else:
                t1 = min(t1, t)
            if t0 > t1:
                return False
    return True


def _seg_circle_dist(p0, p1, c) -> float:
    (x0, y0), (x1, y1) = p0, p1
    dx, dy = x1 - x0, y1 - y0
    L2 = dx * dx + dy * dy
    if L2 == 0:
        return math.hypot(c[0] - x0, c[1] - y0)
    t = max(0.0, min(1.0, ((c[0] - x0) * dx + (c[1] - y0) * dy) / L2))
    return math.hypot(c[0] - (x0 + t * dx), c[1] - (y0 + t * dy))


def _candidate(px, py, r_marker, w, h, ang, rad):
    """Label box whose nearest edge lies ``rad`` points beyond the marker edge at angle ``ang``."""
    ca, sa = math.cos(math.radians(ang)), math.sin(math.radians(ang))
    d = r_marker + rad
    cx = px + d * ca + (w / 2) * ca
    cy = py + d * sa + (h / 2) * sa
    return Box(cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2), (cx, cy)


def place(points_pt: np.ndarray, sizes_pt: list[tuple[float, float]], marker_radius_pt: list[float],
          axes_box: Box, fixed: list[Box] | None = None, vlines_pt: list[float] | None = None,
          passes: int = 3) -> list[Placement]:
    """Choose a position for every label.

    ``points_pt``: (n, 2) marker centres in points, origin anywhere (use display points).
    ``sizes_pt``: label (width, height) in points. ``marker_radius_pt``: marker radii.
    ``axes_box``: the plotting area; labels must stay inside it. ``fixed``: boxes of text that
    is already on the axes. ``vlines_pt``: x positions of vertical lines a label should avoid
    straddling (weak preference).
    """
    n = len(points_pt)
    # Keep fixed/marker boxes un-inflated here because hit() inflates `box` by PAD once;
    # inflating both sides doubled the exclusion zone to 2*PAD (4 pt) and made RADII[0]=3 pt unreachable.
    fixed = list(fixed or [])
    vlines = vlines_pt or []
    pts = [(float(x), float(y)) for x, y in points_pt]
    markers = [Box(x - r, y - r, x + r, y + r) for (x, y), r in zip(pts, marker_radius_pt)]

    # Most crowded first: the points with the fewest free directions choose before the rest.
    def crowd(i):
        return -sum(1 for j in range(n) if j != i and math.hypot(pts[i][0] - pts[j][0],
                                                                 pts[i][1] - pts[j][1]) < 90.0)
    order = sorted(range(n), key=lambda i: (crowd(i), i))

    chosen: dict[int, tuple[Box, Placement]] = {}

    #: Any overlap costs this much before its size is counted, so a label never trades a
    #: collision for a shorter leader line.
    HIT = 400.0

    def cost_of(i, box, centre, rad, ang):
        w, h = sizes_pt[i]
        area = max(w * h, 1.0)
        c = 0.0

        def hit(other):
            ov = box.inflated(PAD).overlap_area(other)
            return (HIT + 200.0 * ov / area) if ov > 0 else 0.0

        for mk in markers:
            c += hit(mk)
        for j, (ob, _) in chosen.items():
            if j != i:
                c += hit(ob)
        for fb in fixed:
            c += hit(fb)
        inside = box.overlap_area(axes_box)
        if inside < area - 1e-6:
            c += HIT + 200.0 * (area - inside) / area
        for vx in vlines:
            if box.x0 < vx < box.x1:
                c += 6.0
        # leader line from the marker centre to the nearest point of the label box
        lx, ly = box.nearest_point(*pts[i])
        seg = (pts[i], (lx, ly))
        if rad > LEADER_FROM:
            for j, (ob, _) in chosen.items():
                if j != i and _seg_hits_box(seg[0], seg[1], ob.inflated(1.0)):
                    c += 60.0
            for j, mk_r in enumerate(marker_radius_pt):
                if j != i and _seg_circle_dist(seg[0], seg[1], pts[j]) < mk_r + 1.0:
                    c += 60.0
        c += 0.10 * rad
        c += 0.8 * (1 - math.cos(math.radians(ang - 35))) / 2   # a mild preference for upper right
        return c

    def best_for(i):
        w, h = sizes_pt[i]
        best = None
        for rad in RADII:
            for ang in ANGLES:
                box, centre = _candidate(*pts[i], marker_radius_pt[i], w, h, ang, rad)
                c = cost_of(i, box, centre, rad, ang)
                if best is None or c < best[0] - 1e-9:
                    best = (c, box, centre, rad, ang)
        c, box, centre, rad, ang = best
        pl = Placement(dx=centre[0] - pts[i][0], dy=centre[1] - pts[i][1], radius=rad, angle=ang,
                       leader=rad > LEADER_FROM, cost=c)
        return box, pl

    for i in order:
        chosen[i] = best_for(i)
    for _ in range(max(passes - 1, 0)):
        changed = False
        for i in order:
            old = chosen[i]
            chosen.pop(i)
            new = best_for(i)
            chosen[i] = new
            changed |= abs(new[1].dx - old[1].dx) + abs(new[1].dy - old[1].dy) > 1e-6
        if not changed:
            break
    return [chosen[i][1] for i in range(n)]
