"""Season-to-date snowfall map layers for WSI Max from an IEM CLI-map CSV (mesonet.agron.iastate.edu/nws/climap.php -> CSV).
Writes four KMZ files (Max doesn't toggle KML folders, so each layer is its own file):
  <pre>_MAP.kmz            contours + totals 0.1" or more  (the on-air layer)
  <pre>_ALL.kmz            contours + every total (incl. 0.0" and T)
  <pre>_contours.kmz       contours only
  <pre>_totals.kmz         totals 0.1" or more
  <pre>_zeros.kmz          0.0" and T sites only
Usage: python3 snowmap.py cli.csv out_prefix [--font-size 34]
       python3 snowmap.py --fetch out_prefix   (downloads the latest CLI data from IEM itself)
"""
import csv, sys, io, zipfile, numpy as np
from xml.sax.saxutils import escape
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from PIL import Image, ImageDraw, ImageFont
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path

import os, datetime, urllib.request
def fetch():
    # CLI reports for a day come out the next morning; take the newest day with a decent number of snowfall reports
    today = datetime.date.today()
    for back in range(1, 5):
        dt = (today - datetime.timedelta(days=back)).isoformat()
        url = f'https://mesonet.agron.iastate.edu/geojson/cli.py?dt={dt}&fmt=csv'
        txt = urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'FOX4-season-snow-map'}), timeout=60).read().decode()
        n = sum(1 for r in csv.DictReader(io.StringIO(txt)) if r.get('snow_jul1') not in (None, '', 'M'))
        print(f'{dt}: {n} stations with season snowfall')
        if n >= 150:
            return io.StringIO(txt)
    raise SystemExit('No complete CLI day found in the last 4 days')

if sys.argv[1] == '--fetch':
    srcf, pre = fetch(), sys.argv[2]
else:
    srcf, pre = open(sys.argv[1]), sys.argv[2]
src = None
FS = int(sys.argv[sys.argv.index('--font-size') + 1]) if '--font-size' in sys.argv else 34
_here = os.path.dirname(os.path.abspath(__file__))
FONT = next((f for f in [os.path.join(_here, 'Poppins-Bold.ttf'), os.path.join(_here, 'fonts', 'Poppins-Bold.ttf'),
             '/usr/share/fonts/truetype/google-fonts/Poppins-Bold.ttf'] if os.path.exists(f)), None)
if FONT is None: raise SystemExit('Poppins-Bold.ttf not found next to snowmap.py')
W, E, S, N = -125.5, -66.0, 24.0, 50.0
# Matches the FOX4 'Total Snow So Far This Season' legend (colors sampled from the on-air graphic)
LEVELS = [0.1, 1, 3, 6, 12, 18, 24, 36, 48, 60, 72, 84, 999]
BANDS = ['0.1-1"', '1-3"', '3-6"', '6-12"', '12-18"', '18-24"', '24-36"', '36-48"', '48-60"', '60-72"', '72-84"', '84"+']
RGB = [(178,246,255),(130,195,255),(10,125,209),(10,68,162),(141,11,255),(204,11,255),
       (241,129,255),(255,197,255),(255,241,255),(255,255,255),(233,233,233),(193,193,193)]
ALPHA = 0xFF                                      # fully opaque
TAPER_START, TAPER_END = 60, 180                  # km from nearest site: full value -> fades to zero
COSLAT = np.cos(np.radians(38))

rows = list(csv.DictReader(srcf)); date = rows[0]['valid']
pts = []
for r in rows:
    s = r['snow_jul1']
    if s == 'T': v = 0.0
    else:
        try: v = float(s)
        except ValueError: continue
    lon, lat = float(r['lon']), float(r['lat'])
    if W <= lon <= E and S <= lat <= N:
        pts.append(dict(lon=lon, lat=lat, v=v, raw=s, st=r['station'], nm=r['name'].title(), state=r['state']))
for p in pts: p['lab'] = 'T' if p['raw'] == 'T' else f'{p["v"]:.1f}"'

# ---------- contours ----------
lon = np.array([p['lon'] for p in pts]); lat = np.array([p['lat'] for p in pts]); val = np.array([p['v'] for p in pts])
gx = np.arange(W, E + 0.01, 0.1); gy = np.arange(S, N + 0.01, 0.1); GX, GY = np.meshgrid(gx, gy)
P = np.c_[lon * COSLAT, lat]; G = np.c_[GX.ravel() * COSLAT, GY.ravel()]
Z = griddata(P, val, G, method='linear').reshape(GX.shape)
Z = np.where(np.isnan(Z), griddata(P, val, G, method='nearest').reshape(GX.shape), Z)
d = cKDTree(P).query(G)[0].reshape(GX.shape) * 111.0
Z = gaussian_filter(Z * np.clip((TAPER_END - d) / (TAPER_END - TAPER_START), 0, 1), sigma=1.5)
cs = plt.contourf(GX, GY, Z, levels=LEVELS)

def rings(path):
    out, cur = [], []
    for (x, y), c in path.iter_segments(simplify=False):
        if c == 1 and cur: out.append(cur); cur = []
        if c != 79: cur.append((x, y))
    if cur: out.append(cur)
    return [r for r in out if len(r) >= 3]
def area(r):
    a = np.array(r); return 0.5 * (np.dot(a[:,0], np.roll(a[:,1], -1)) - np.dot(a[:,1], np.roll(a[:,0], -1)))
def coords(r): return ' '.join(f'{x:.3f},{y:.3f},0' for x, y in list(r) + [r[0]])

poly_styles = [f'<Style id="f{i}"><LineStyle><color>00000000</color><width>0</width></LineStyle><PolyStyle><color>{ALPHA:02x}{b:02x}{g:02x}{r:02x}</color><outline>0</outline></PolyStyle></Style>' for i, (r, g, b) in enumerate(RGB)]
polys = []
for i, path in enumerate(cs.get_paths()):
    rs = rings(path); outers = [r for r in rs if area(r) > 0]; holes = [r for r in rs if area(r) <= 0]
    if not outers: outers, holes = holes, outers
    own = {j: [] for j in range(len(outers))}
    for h in holes:
        for j, o in enumerate(outers):
            if Path(o).contains_point(h[0]): own[j].append(h); break
    for j, o in enumerate(outers):
        if abs(area(o)) < 0.1: continue
        hx = ''.join(f'<innerBoundaryIs><LinearRing><coordinates>{coords(h)}</coordinates></LinearRing></innerBoundaryIs>' for h in own[j] if abs(area(h)) >= 0.1)
        polys.append(f'<Placemark><name>{escape(BANDS[i])}</name><styleUrl>#f{i}</styleUrl><Polygon><tessellate>1</tessellate>'
                     f'<outerBoundaryIs><LinearRing><coordinates>{coords(o)}</coordinates></LinearRing></outerBoundaryIs>{hx}</Polygon></Placemark>')

# ---------- text icons ----------
font = ImageFont.truetype(FONT, FS); icons = {}
def icon(lab):
    fn = 'icons/' + lab.replace('"', 'in').replace('.', 'p') + '.png'
    if fn not in icons:
        sw = max(2, FS // 11); bb = font.getbbox(lab, stroke_width=sw)
        im = Image.new('RGBA', (bb[2] - bb[0] + 2*sw, bb[3] - bb[1] + 2*sw), (0, 0, 0, 0))
        ImageDraw.Draw(im).text((sw - bb[0], sw - bb[1]), lab, font=font, fill='white', stroke_width=sw, stroke_fill='black')
        b = io.BytesIO(); im.save(b, 'PNG'); icons[fn] = b.getvalue()
    return fn
def label_pm(p):
    fn = icon(p['lab']); sid = 'i_' + fn[6:-4]
    return sid, (f'<Placemark><name>{escape(p["nm"])} {p["state"]}</name><styleUrl>#{sid}</styleUrl>'
                 f'<Point><coordinates>{p["lon"]},{p["lat"]},0</coordinates></Point></Placemark>')

def write(fname, title, with_polys, label_pts):
    used, pms = {}, []
    for p in label_pts:
        sid, pm = label_pm(p); used[sid] = icon(p['lab']); pms.append(pm)
    styles = (poly_styles if with_polys else []) + [
        f'<Style id="{sid}"><IconStyle><scale>1</scale><Icon><href>{fn}</href></Icon><hotSpot x="0.5" y="0.5" xunits="fraction" yunits="fraction"/></IconStyle><LabelStyle><scale>0</scale></LabelStyle></Style>'
        for sid, fn in used.items()]
    doc = ['<?xml version="1.0" encoding="UTF-8"?>', '<kml xmlns="http://www.opengis.net/kml/2.2"><Document>',
           f'<name>{escape(title)} - {date}</name>'] + styles + (polys if with_polys else []) + pms + ['</Document></kml>']
    with zipfile.ZipFile(fname, 'w', zipfile.ZIP_DEFLATED) as z:
        z.writestr('doc.kml', '\n'.join(doc))
        for fn in set(used.values()): z.writestr(fn, icons[fn])

big = [p for p in pts if p['v'] >= 0.1]; zero = [p for p in pts if p['v'] < 0.1]
write(pre + '_MAP.kmz', 'Season snowfall - contours + totals', True, big)
write(pre + '_ALL.kmz', 'Season snowfall - contours + all totals', True, big + zero)
write(pre + '_contours.kmz', 'Season snowfall - contours', True, [])
write(pre + '_totals.kmz', 'Season snowfall - totals 0.1in+', False, big)
write(pre + '_zeros.kmz', 'Season snowfall - 0.0in/T sites', False, zero)
print(f'{len(pts)} sites ({len(big)} >=0.1", {len(zero)} zero/T), {len(polys)} contour polygons, {len(icons)} label images')
