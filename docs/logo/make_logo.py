import math, sys
# Usage: python3 docs/logo/make_logo.py docs/logo/logo.svg
out = sys.argv[1]
TEAL, CORAL, LINE, BG = "#7d8799", "#d9a441", "#efe6d2", "#0b0a09"  # Obsidian & Gold: steel, gold, ivory, obsidian
cx, cy, R = 64.0, 128.0, 19.0
# point vortices of the street: (x, y, circulation, colour, glow radius)
street = [(108, 116, -260, CORAL, 15), (142, 141, 300, TEAL, 18), (178, 113, -340, CORAL, 21), (216, 144, 380, TEAL, 24)]
U = 1.0

def vel(x, y):
    dx, dy = x - cx, y - cy
    r2 = dx * dx + dy * dy
    # uniform flow + doublet (cylinder)
    u = U * (1 - R * R * (dx * dx - dy * dy) / (r2 * r2))
    v = -U * R * R * 2 * dx * dy / (r2 * r2)
    for (vx, vy, g, _, core) in street:
        ex, ey = x - vx, y - vy
        q = ex * ex + ey * ey + (0.85 * core) ** 2
        u += -g / (2 * math.pi) * ey / q * 0.30
        v += g / (2 * math.pi) * ex / q * 0.30
    return u, v

def trace(y0):
    x, y = -10.0, y0
    pts = [(x, y)]
    for _ in range(4000):
        u, v = vel(x, y)
        s = math.hypot(u, v) + 1e-9
        h = 1.0
        # midpoint step along the unit tangent
        mx, my = x + 0.5 * h * u / s, y + 0.5 * h * v / s
        u2, v2 = vel(mx, my); s2 = math.hypot(u2, v2) + 1e-9
        x, y = x + h * u2 / s2, y + h * v2 / s2
        if (x - cx) ** 2 + (y - cy) ** 2 < (R + 2) ** 2: return None
        pts.append((x, y))
        if x > 270 or y < -20 or y > 276: break
    return pts[::3]

def path(pts):
    return "M" + " L".join(f"{x:.1f} {y:.1f}" for x, y in pts)

parts = []
for vx, vy, g, c, r in street:
    parts.append(f'<circle cx="{vx}" cy="{vy}" r="{r}" fill="url(#g{c[1:]})"/>')
ys = [22 + 15 * i for i in range(15)]
for y0 in ys:
    p = trace(y0)
    if p is None: continue
    op = 0.55 + 0.4 * math.exp(-abs(y0 - cy) / 50)
    parts.append(f'<path d="{path(p)}" stroke="{LINE}" stroke-opacity="{op:.2f}" stroke-width="3.2" fill="none" stroke-linecap="round" stroke-linejoin="round"/>')

grads = "".join(
    f'<radialGradient id="g{c[1:]}"><stop offset="0" stop-color="{c}" stop-opacity="0.95"/><stop offset="0.55" stop-color="{c}" stop-opacity="0.55"/><stop offset="1" stop-color="{c}" stop-opacity="0"/></radialGradient>'
    for c in (TEAL, CORAL))
svg = f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 256 256" width="256" height="256">
  <title>navier-stokes</title>
  <defs>
    <clipPath id="tile"><rect width="256" height="256" rx="56"/></clipPath>
    <radialGradient id="body" cx="0.36" cy="0.32" r="0.75"><stop offset="0" stop-color="#ffffff"/><stop offset="1" stop-color="#8a9ba1"/></radialGradient>
    {grads}
  </defs>
  <rect width="256" height="256" rx="56" fill="{BG}"/>
  <g clip-path="url(#tile)">
    {(chr(10) + "    ").join(parts)}
    <circle cx="{cx}" cy="{cy}" r="{R}" fill="url(#body)"/>
  </g>
</svg>
'''
open(out, "w").write(svg)
