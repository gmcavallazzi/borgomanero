#!/usr/bin/env python3
"""Turn the OpenStreetMap extracts in ../data into one compact binary blob for the page."""
import json, math, zlib, base64, collections, sys, os, sqlite3
import numpy as np
from shapely.geometry import Polygon, LineString, MultiPolygon, Point, box
from shapely.geometry.polygon import orient
from shapely.ops import polygonize, unary_union
import shapely
import shapely.ops
import mapbox_earcut as earcut
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter, minimum_filter, zoom

LON0, LAT0 = 8.4623673, 45.6989107          # Piazza Martiri
KY = 111195.0
KX = KY * math.cos(math.radians(LAT0))
def P(lon, lat): return ((lon - LON0) * KX, -(lat - LAT0) * KY)   # x east, z south

LX0, LX1, LZ0, LZ1 = -2500, 2750, -3250, 3000   # detailed area, aligned to the terrain grid
CELL = 250
GX0, GX1, GZ0, GZ1 = -79000, 46000, -65000, 36000
LOCAL = box(LX0, LZ0, LX1, LZ1)

def h32(n):
    n = (n ^ 61) ^ (n >> 16); n = (n + (n << 3)) & 0xffffffff; n ^= n >> 4
    n = (n * 0x27d4eb2d) & 0xffffffff; n ^= n >> 15
    return n
def rnd(i, salt=0): return h32(h32(i & 0xffffffff) + salt * 7919) / 4294967296

raw = json.load(open('../data/osm_raw.json'))['elements']
nodes = {e['id']: P(e['lon'], e['lat']) for e in raw if e['type'] == 'node'}
ways = {}
for e in raw:
    if e['type'] == 'way' and (e['id'] not in ways or 'tags' in e): ways[e['id']] = e
rels = [e for e in raw if e['type'] == 'relation' and e.get('tags', {}).get('type') == 'multipolygon']
tagged_nodes = [e for e in raw if e['type'] == 'node' and 'tags' in e]
def coords(w): return [nodes[n] for n in w['nodes'] if n in nodes]

def rel_polys(r):
    def ls(role_inner):
        return [LineString(coords(ways[m['ref']])) for m in r['members'] if m['type'] == 'way' and (m['role'] == 'inner') == role_inner
                and m['ref'] in ways and len(coords(ways[m['ref']])) > 1]
    outer, inner = ls(False), ls(True)
    if not outer: return []
    po = list(polygonize(unary_union(outer)))
    pi = list(polygonize(unary_union(inner))) if inner else []
    out = []
    for p in po:
        for q in pi:
            if p.intersects(q): p = p.difference(q)
        out.append(p)
    return out

def polys_of(g):
    if g.is_empty: return []
    if g.geom_type == 'Polygon': return [g]
    if g.geom_type in ('MultiPolygon', 'GeometryCollection'): return [p for q in g.geoms for p in polys_of(q)]
    return []

# ------------------------------------------------------------------ landuse (also used to classify buildings)
LU = {'forest': 1, 'wood': 1, 'farmland': 2, 'meadow': 3, 'grass': 4, 'grassland': 4, 'vineyard': 5, 'orchard': 5, 'plant_nursery': 5,
      'residential': 6, 'industrial': 7, 'commercial': 7, 'retail': 7, 'cemetery': 8, 'railway': 9, 'park': 10, 'garden': 10,
      'recreation_ground': 10, 'playground': 10, 'pitch': 11, 'stadium': 10, 'sports_centre': 10, 'quarry': 12, 'construction': 12,
      'brownfield': 12, 'scrub': 13, 'heath': 13, 'water': 14, 'swimming_pool': 15, 'farmyard': 6, 'education': 6, 'wetland': 13, 'mud': 12}
def lu_class(t):
    for k in ('landuse', 'natural', 'leisure'):
        if t.get(k) in LU: return LU[t[k]]
    if t.get('highway') == 'pedestrian' and t.get('area') == 'yes': return 17
    return 0
landuse = []          # (class, polygon)
member_ways = set()
for r in rels:
    c = lu_class(r['tags'])
    if 'building' in r['tags'] or c:
        for m in r['members']:
            if m['type'] == 'way': member_ways.add(m['ref'])
    if c and 'building' not in r['tags']:
        for p in rel_polys(r): landuse.append((c, p))
for w in ways.values():
    t = w.get('tags')
    if not t or 'building' in t: continue
    c = lu_class(t)
    if c and len(w['nodes']) >= 4 and w['nodes'][0] == w['nodes'][-1]:
        try: landuse.append((c, Polygon(coords(w))))
        except Exception: pass
lu_clean = []
for c, p in landuse:
    if not p.is_valid: p = p.buffer(0)
    p = p.intersection(LOCAL)
    for q in polys_of(p):
        if q.area > (8 if c == 15 else 40): lu_clean.append((c, q))
landuse = lu_clean
ind_polys = [p for c, p in landuse if c == 7]
ind_tree = shapely.STRtree(ind_polys)
def in_industrial(pt):
    return any(ind_polys[i].contains(pt) for i in ind_tree.query(pt))

# ------------------------------------------------------------------ buildings
B = []
def add_building(poly, t, oid):
    if t.get('location') == 'underground' or t.get('building') in ('no', 'ruins'): return
    if not poly.is_valid: poly = poly.buffer(0)
    for p in polys_of(poly):
        p = p.simplify(0.12)
        if p.area < 7 or not p.is_valid: continue
        if not LOCAL.contains(p.centroid): continue
        B.append(dict(poly=orient(p, 1.0), t=t, id=oid))
for w in ways.values():
    t = w.get('tags')
    if t and 'building' in t and w['id'] not in member_ways and len(w['nodes']) >= 4 and w['nodes'][0] == w['nodes'][-1]:
        try: add_building(Polygon(coords(w)), t, w['id'])
        except Exception: pass
for r in rels:
    if 'building' in r['tags']:
        for p in rel_polys(r): add_building(p, r['tags'], r['id'])

FLOOR = 3.05
towers = []
def classify(b):
    t, p, i = b['t'], b['poly'], b['id']
    a = p.area; c = p.centroid; kind = t.get('building'); am = t.get('amenity', '')
    old = abs(c.x) < 270 and abs(c.y) < 340
    r1, r2 = rnd(i, 1), rnd(i, 2)
    typ, flat, h = 0, False, 2 * FLOOR + .6
    if t.get('man_made') == 'tower' or kind in ('tower', 'bell_tower'):
        towers.append(b); return None
    if kind in ('church', 'chapel', 'cathedral', 'baptistery') or (am == 'place_of_worship' and 'Chiesa' in t.get('name', '')):
        typ, h = 4, min(19, max(5.5, 4.5 + .46 * math.sqrt(a)))
    elif kind in ('industrial', 'warehouse', 'retail', 'commercial', 'supermarket', 'hangar', 'manufacture'):
        typ, flat, h = 3, True, 6.5 + 3.5 * r1
    elif kind in ('garage', 'garages', 'shed', 'roof', 'carport', 'service', 'farm_auxiliary', 'hut', 'greenhouse', 'kiosk', 'grandstand'):
        typ, flat, h = 6, kind in ('roof', 'carport', 'service', 'greenhouse', 'kiosk'), 2.7 + .6 * r1
    elif kind in ('hospital', 'school', 'university', 'college', 'train_station', 'civic', 'public', 'government', 'kindergarten') or am in ('townhall', 'theatre', 'hospital', 'school', 'police', 'cinema'):
        typ, h = 5, (4 if kind == 'hospital' else 3 if a > 500 else 2) * 3.5 + 1
        flat = kind == 'hospital' or (a > 1500 and r1 < .6)
    elif kind == 'apartments':
        typ, h = 2, (3 + int(r1 * 3.4)) * FLOOR + .8
        flat = r2 < .35
    elif kind in ('house', 'detached', 'residential', 'semidetached_house', 'terrace', 'farm', 'bungalow', 'hotel'):
        typ, h = (1 if old else 0), (3 if (old or r1 < .18) else 2) * FLOOR + .6 + .5 * r2
    else:
        if old:
            typ = 1; h = (2 + int(r1 * 2.3) + (a > 220)) * FLOOR + .6 + .6 * r2
            if a < 45: h = FLOOR + .5
        elif a < 42: typ, h, flat = 6, 2.7 + .6 * r1, r2 < .4
        elif a > 650 and (in_industrial(c) or a > 1400): typ, flat, h = 3, True, 6.5 + 3.5 * r1
        elif in_industrial(c) and a > 260: typ, flat, h = 3, True, 5.5 + 3 * r1
        else:
            fl = 2 + (r1 < .22) + (a > 420 and r1 < .6)
            typ, h = (2 if a > 420 else 0), fl * FLOOR + .6 + .5 * r2
            if typ == 2: flat = r2 < .2
    if 'building:levels' in t:
        try: h = float(t['building:levels']) * FLOOR + .6
        except ValueError: pass
    if 'height' in t:
        try: h = float(t['height'].split()[0])
        except ValueError: pass
    style = 0
    name = t.get('name', '')
    if 'Palazzo Tornielli' in name: style, h, typ, flat = 1, 12.5, 5, False          # the town hall, pink with cream quoins
    elif name == 'Intesa Sanpaolo' and abs(c.x) < 80 and abs(c.y) < 80: style, h, typ, flat = 2, 17.5, 2, False   # granite block on the piazza
    elif kind == 'train_station': style, typ, flat = 3, 5, False
    b.update(typ=typ, flat=flat, h=h, old=old, style=style)
    return b
B = [b for b in (classify(b) for b in B) if b]
osmB = B

# ------------------------------------------------------------------ BDTRE: the region's surveyed building volumes, each with its height
# Inside the comune these replace the OpenStreetMap footprints and the estimated heights. OpenStreetMap still supplies
# names, kinds of building and everything outside the comune boundary.
BD = '../data/bdtre/bdtre.gpkg'
con = sqlite3.connect(BD) if os.path.exists(BD) else None
comune = None
if con:
    import pyproj
    utm = pyproj.Transformer.from_crs(32632, 4326, always_xy=True)
    def local(g):
        def f(xy):
            lon, lat = utm.transform(xy[:, 0], xy[:, 1])
            return np.c_[(lon - LON0) * KX, -(lat - LAT0) * KY]
        return shapely.transform(shapely.force_2d(g), f)
    def read(table, cols=''):
        out = []
        for row in con.execute(f'select geometria{"," + cols if cols else ""} from "{table}"'):
            b = row[0]; n = {0: 0, 1: 32, 2: 48, 3: 48, 4: 64}[(b[3] >> 1) & 7]
            g = shapely.from_wkb(bytes(b[8 + n:]))
            if g is not None and not g.is_empty: out.append((local(g),) + tuple(row[1:]))
        return out
    comune = unary_union([r[0] for r in read('v_limi_comuni_piem')])
    otree = shapely.STRtree([b['poly'] for b in osmB])
    edi = read('v_edifc', 'edifc_ty,edifc_uso')
    etree = shapely.STRtree([e[0] for e in edi])
    twr = [b['poly'] for b in towers]
    units, unknown = [], 0
    for g, h in read('v_un_vol', 'un_vol_av'):
        for p in polys_of(g if g.is_valid else g.buffer(0)):
            if p.area < 6 or not LOCAL.contains(p.centroid): continue
            ti = next((k for k, t in enumerate(twr) if t.intersects(p) and t.intersection(p).area > .5 * p.area), None)
            if ti is not None:
                if h: towers[ti]['bd_h'] = max(towers[ti].get('bd_h', 0), h)
                continue
            c = p.representative_point()
            best, ba = None, 0
            for k in otree.query(p):
                a = osmB[k]['poly'].intersection(p).area
                if a > ba: best, ba = osmB[k], a
            o = best if ba > .3 * p.area else None
            ek = [k for k in etree.query(c) if edi[k][0].contains(c)]
            ty, uso = (edi[ek[0]][1] or '', edi[ek[0]][2] or '') if ek else ('', '')
            old = abs(c.x) < 270 and abs(c.y) < 340
            est = h is None
            if est: h = o['h'] if o else 6.0; unknown += 1
            key = h32(int(c.x * 10) * 73856093 ^ int(c.y * 10) * 19349663)
            if o and o['typ'] in (3, 4, 5): typ = o['typ']
            elif ty == 'chiesa' or uso == 'luogo di culto': typ = 4
            elif ty == 'capannone' or uso in ('industriale', 'commerciale'): typ = 3 if p.area > 150 else 6
            elif h <= 3.5 and p.area < 70: typ = 6
            elif old: typ = 1
            elif (o and o['typ'] == 2) or (h >= 11 and p.area > 200): typ = 2
            else: typ = 0
            flat = typ == 3 or (o['flat'] if (o and o['typ'] == typ) else (typ == 6 and rnd(key, 2) < .4))
            style = o['style'] if o else 0
            for k in otree.query(p):                      # a landmark's look carries over to every volume that shares its footprint
                q = osmB[k]
                if q['style'] and q['poly'].intersection(p).area > .3 * min(p.area, q['poly'].area): style = q['style']
            units.append(dict(poly=p, h=float(h), typ=typ, flat=bool(flat), old=old, style=style, t=o['t'] if o else {}))
    groups = collections.defaultdict(list)
    for u in units: groups[(u['h'], u['typ'], u['flat'], u['old'], u['style'])].append(u)
    newB = []
    for (h, typ, flat, old, style), us in groups.items():
        # neighbours of equal height share one roof
        merged = unary_union([u['poly'].buffer(.04, join_style=2) for u in us]).buffer(-.04, join_style=2)
        named = [u for u in us if u['t'].get('name')]
        for p in polys_of(merged):
            p = p.simplify(.12)
            if p.area < 6 or not p.is_valid: continue
            c = p.representative_point()
            t = next((u['t'] for u in named if u['poly'].representative_point().within(p)), {})
            newB.append(dict(poly=orient(p, 1.0), t=t, id=h32(int(c.x * 10) * 73856093 ^ int(c.y * 10) * 19349663), typ=typ, flat=flat, h=h, old=old, style=style))
    minor = 0
    for g, ty in read('v_edi_min', 'edi_min_ty'):
        for p in polys_of(g if g.is_valid else g.buffer(0)):
            p = p.simplify(.12)
            if p.area < 6 or not p.is_valid or not LOCAL.contains(p.centroid): continue
            c = p.representative_point(); key = h32(int(c.x * 10) * 73856093 ^ int(c.y * 10) * 19349663)
            newB.append(dict(poly=orient(p, 1.0), t={}, id=key, typ=6, flat=rnd(key, 2) < .5, h=2.7, old=False, style=0)); minor += 1
    outside = [b for b in osmB if not comune.contains(b['poly'].centroid)]
    hs = sorted(u['h'] for u in units)
    print(f'BDTRE: {len(units)} volumes ({unknown} without a height) -> {len(newB) - minor} buildings, {minor} sheds and garages; {len(outside)} OpenStreetMap buildings kept outside the comune')
    # The survey's "minor buildings" layer repeats some footprints that are already volumes, and overlaps itself; two
    # copies of the same walls shimmer against each other, so keep one.
    solid = [b for b in newB if b['typ'] != 6]; sheds = [b for b in newB if b['typ'] == 6]
    stree = shapely.STRtree([b['poly'] for b in solid]) if solid else None
    def shared(p, q):
        try: return p.intersection(q).area
        except Exception: return 0.
    keep = []
    for b in sheds:
        p = b['poly']
        if stree is not None and any(shared(p, solid[k]['poly']) > .35 * p.area for k in stree.query(p)): continue
        keep.append(b)
    keep.sort(key=lambda b: -b['poly'].area); kept = []
    for b in keep:
        p = b['poly']
        if any(shared(p, q['poly']) > .35 * p.area for q in kept if q['poly'].intersects(p)): continue
        kept.append(b)
    print('duplicate sheds dropped', len(sheds) - len(kept))
    newB = solid + kept
    print('  heights: median', hs[len(hs) // 2], 'p90', hs[int(len(hs) * .9)], 'max', hs[-1], '| towers with a surveyed height:', sum('bd_h' in b for b in towers))
    B = newB + outside
# Hotel Ramoverde is mapped as a point only: give the building it stands in the look and height seen in photographs.
HOTEL = P(8.4589777, 45.6971472) if False else (-263.2, 196.1)
hb = min(B, key=lambda b: b['poly'].distance(shapely.Point(HOTEL)))
hotel = None
if hb['poly'].distance(shapely.Point(HOTEL)) < 25:
    hb.update(style=4, typ=2, flat=False)
    if not con: hb['h'] = 16.5
    xy = list(hb['poly'].minimum_rotated_rectangle.exterior.coords)
    e1 = math.dist(xy[0], xy[1]); e2 = math.dist(xy[1], xy[2])
    a = math.atan2(xy[1][1] - xy[0][1], xy[1][0] - xy[0][0])
    if e2 > e1: e1, e2, a = e2, e1, a + math.pi / 2
    c = hb['poly'].minimum_rotated_rectangle.centroid
    hotel = dict(x=round(c.x, 1), z=round(c.y, 1), l=round(e1 / 2, 1), w=round(e2 / 2, 1), a=round(a, 3), h=hb['h'])
print('hotel', hotel, round(hb['poly'].area))
def box_of(p, h):
    xy = list(p.minimum_rotated_rectangle.exterior.coords)
    e1 = math.dist(xy[0], xy[1]); e2 = math.dist(xy[1], xy[2]); a = math.atan2(xy[1][1] - xy[0][1], xy[1][0] - xy[0][0])
    if e2 > e1: e1, e2, a = e2, e1, a + math.pi / 2
    c = p.minimum_rotated_rectangle.centroid
    return dict(x=round(c.x, 1), z=round(c.y, 1), l=round(e1 / 2, 1), w=round(e2 / 2, 1), a=round(a, 3), h=h)
# Station house and the war memorial in the round flower bed of its forecourt.
sb = max([b for b in B if b['style'] == 3], key=lambda b: b['poly'].area, default=None)
station_house = box_of(sb['poly'], sb['h']) if sb else None
memorial = None
if con and sb:
    c = sb['poly'].centroid
    beds = [g for g, ty, v in read('v_man_tr', 'man_tr_ty,man_tr_vrd') if ty == 'rotatoria' and g.centroid.distance(c) < 80]
    if beds:
        g = min(beds, key=lambda g: g.centroid.distance(c)); memorial = [round(g.centroid.x, 1), round(g.centroid.y, 1), round(math.sqrt(g.area / math.pi), 1)]
# Villa Marazza: the courtyard building at the south end of the park, where OpenStreetMap places the Marazza library.
for b in B:
    c = b['poly'].centroid
    if math.hypot(c.x - 164, c.y + 233) < 40 and b['poly'].area > 120 and b['typ'] != 6: b.update(style=5, flat=False)
print('station house', station_house, 'memorial', memorial, 'villa parts', sum(b['style'] == 5 for b in B))
# Landmarks dressed from the owner's Maps screenshots (data/<name>/): the footprints and heights stay the surveyed ones.
def dress(x, z, r, **kw):
    hit = [b for b in B if math.hypot(b['poly'].centroid.x - x, b['poly'].centroid.y - z) < r and b['poly'].area > 100 and b['typ'] != 6]
    for b in hit: b.update(**kw)
    return hit
dress(-354, -14, 12, style=6, typ=5)                       # Oratorio: the church along Via Zanetti
dress(-328, 2, 12, style=7)                                # its striped wing on Viale Dante
dress(-330, 190, 15, style=8, typ=5, flat=True)            # Palazzo ex GIL
# Scuola Dante: the survey gives the new building 3 m, which is its ground floor only; the screenshots show two storeys,
# level with the ex GIL next door (surveyed at 8 m).
dress(-372.7, 138.9, 15, style=9, typ=5, flat=True, h=8.0)
dress(-476.8, -217.4, 15, style=11, typ=5, flat=False)                 # Collegio Don Bosco
if con:
    lic = [g for g, ty, nm in read('v_pe_uins', 'pe_uins_ty,pe_uins_nm') if nm and 'Galilei' in nm]
    for b in B:
        if lic and lic[0].contains(b['poly'].centroid) and b['poly'].area > 150 and b['typ'] != 6: b.update(style=10, typ=5, flat=True)
print('dressed', collections.Counter(b['style'] for b in B if b['style'] > 5))
# Oratorio front (east end of the surveyed footprint) and its bell tower (the square bump on the south side of that end).
oratorio = dict(p=[-337.7, -32.2, -331.8, -21.7], tower=[-335.05, -17.3, 2.1], h=15.0)
gil = dict(x=-313.6, z=189.8, r=4.75, h=8.0)                  # the round stair tower at the east tip of the footprint
bosco = box_of(dress(-476.8, -217.4, 15)[0]['poly'], 16.0) if dress(-476.8, -217.4, 15) else None

# Corrections from the owner, who knows the town: records of buildings that no longer stand.
GONE = [(-186.0, 212.0, 'Viale Marconi: an open car park; the survey still lists a long minor building here')]
for gx, gz, why in GONE:
    n = len(B); B = [b for b in B if not b['poly'].contains(Point(gx, gz))]
    print('removed', n - len(B), 'building at', gx, gz, '-', why)

def roof_mesh(p, flat, typ):
    """Stacked insets of the footprint approximate the straight-skeleton (hip) roof."""
    levels = []
    if not flat:
        try: r = shapely.maximum_inscribed_circle(p, tolerance=.15).length
        except Exception: r = 0
        cap = 6.5 if typ == 4 else 5.2
        prev = 0
        for v in (1.4, 2.8, 4.2, cap):
            d = min(r * .96, v)
            if d - prev > .45 and d > .6: levels.append(d); prev = d
    shapes = [p]
    for d in levels:
        q = p.buffer(-d, join_style=2, mitre_limit=2.2)
        q = MultiPolygon(polys_of(q)).simplify(.04)
        if q.is_empty or q.area < .05: break
        shapes.append(q)
    levels = levels[:len(shapes) - 1]
    verts, index, tris = [], {}, []
    def vid(x, z, l):
        k = (round(x * 8), round(z * 8), l)
        if k not in index: index[k] = len(verts); verts.append(k)
        return index[k]
    rings = [list(p.exterior.coords)[:-1]] + [list(r.coords)[:-1] for r in p.interiors]
    ring_ids = [[vid(x, z, 0) for x, z in r] for r in rings]
    def tri(poly, la, lb, lower):
        low = None
        if lower is not None:
            low = set()
            for q in polys_of(lower):
                for r in [q.exterior] + list(q.interiors):
                    for x, z in r.coords: low.add((round(x * 8), round(z * 8)))
        for q in polys_of(poly):
            q = orient(q, 1.0)
            rs = [np.array(q.exterior.coords)[:-1]] + [np.array(r.coords)[:-1] for r in q.interiors]
            rs = [r for r in rs if len(r) >= 3]
            if not rs: continue
            pts = np.vstack(rs); ends = np.cumsum([len(r) for r in rs]).astype(np.uint32)
            ix = earcut.triangulate_float64(pts, ends)
            ids = [vid(x, z, la if (low is not None and (round(x * 8), round(z * 8)) in low) else lb) for x, z in pts]
            for a in range(0, len(ix), 3):
                t3 = (ids[ix[a]], ids[ix[a + 1]], ids[ix[a + 2]])
                if len(set(t3)) == 3: tris.append(t3)
    for k in range(1, len(shapes)):
        tri(shapes[k - 1].difference(shapes[k]), k - 1, k, shapes[k - 1])
    tri(shapes[-1], len(shapes) - 1, len(shapes) - 1, None)
    return levels, verts, ring_ids, tris

def roofable(b):
    """The footprint with its roof mesh. A footprint that touches itself (two corners on the same spot) cannot be meshed
    as it is: open it by a few centimetres, which may split it into pieces, rather than lose the building."""
    p = b['poly']
    for fix in (0, .13, .3, .6):
        parts = [p] if not fix else [orient(q.simplify(.05), 1.0) for q in polys_of(p.buffer(-fix, join_style=2, mitre_limit=2.2).buffer(fix, join_style=2, mitre_limit=2.2)) if q.area > 6]
        out = []
        for q in parts:
            try: m = roof_mesh(q, b['flat'], b['typ'])
            except Exception: out = None; break
            if not m[3] or [i for r in m[2] for i in r] != list(range(sum(len(r) for r in m[2]))): out = None; break
            out.append((q, m))
        if out: return out
    # a courtyard that touches the outer wall at one corner: notch that corner so the two rings no longer meet
    seen, dup = set(), []
    for r in [p.exterior] + list(p.interiors):
        for x, z in list(r.coords)[:-1]:
            k = (round(x * 8), round(z * 8))
            if k in seen: dup.append(Point(x, z).buffer(.35, cap_style=3))
            seen.add(k)
    if dup:
        out = []
        for q in polys_of(p.difference(unary_union(dup))):
            if q.area < 6: continue
            q = orient(q.simplify(.2), 1.0)
            try: m = roof_mesh(q, b['flat'], b['typ'])
            except Exception: return []
            if not m[3] or [i for r in m[2] for i in r] != list(range(sum(len(r) for r in m[2]))): return []
            out.append((q, m))
        return out
    return []

bH, bV, bL, bT, bT2 = [], [], [], [], []
nb = ntri = lost = 0
for b in B:
  made = roofable(b)
  if not made: lost += 1
  for p, (levels, verts, ring_ids, tris) in made:
      x0, z0 = verts[0][0], verts[0][1]
      big = len(verts) > 255
      pitch = 0 if b['flat'] else (.52 if b['typ'] == 4 else .34 + .1 * rnd(b['id'], 3))
      bH += [x0, z0, b['typ'] | (8 if b['old'] else 0) | (16 if big else 0) | (32 if b['style'] else 0), int(b['h'] * 10), int(pitch * 100), b['style'] or (h32(b['id']) & 0x7fff),
             len(levels)] + [int(d * 100) for d in levels] + [len(ring_ids)] + [len(r) for r in ring_ids] + [len(verts), len(tris)]
      for x, z, l in verts: bV += [x - x0, z - z0]; bL.append(l)
      (bT2 if big else bT).extend(i for t3 in tris for i in t3)
      nb += 1; ntri += len(tris)
print('buildings', nb, 'of', len(B), 'lost', lost, 'roof verts', len(bL), 'roof tris', ntri, 'big', len(bT2) // 3)

tw = []
for b in towers:
    p = b['poly']; t = b['t']; c = p.centroid
    if not LOCAL.contains(c): continue
    xy = list(p.minimum_rotated_rectangle.exterior.coords)
    e1 = math.dist(xy[0], xy[1]); e2 = math.dist(xy[1], xy[2])
    ang = math.atan2(xy[1][1] - xy[0][1], xy[1][0] - xy[0][0])
    bell = t.get('tower:type') == 'bell_tower'
    side = math.sqrt(e1 * e2)
    h = 9 + 3.4 * side if bell else 8 + 1.5 * side
    if 'height' in t: h = float(t['height'])
    if 'bd_h' in b: h = b['bd_h']
    main = bell and math.hypot(c.x - 44, c.y + 28) < 70      # the Collegiata's Romanesque campanile
    if main: h = 38
    tw.append(dict(x=round(c.x, 1), z=round(c.y, 1), w=round(e1 / 2, 2), d=round(e2 / 2, 2), a=round(ang, 3), h=round(min(h, 44), 1), bell=int(bell), main=int(main), name=t.get('name', '')))
print('towers', len(tw), [(q['name'], q['h'], q['x'], q['z'], q['w'], q['bell'], q['main']) for q in tw])

# ------------------------------------------------------------------ lines
def stream(items, unit=4):
    """items: (class, [(x,z)...]) -> int16 [class, n, x0, z0, dx, dz, ...]"""
    out = []
    for c, pts in items:
        q = [(round(x * unit), round(z * unit)) for x, z in pts]
        q = [q[0]] + [q[i] for i in range(1, len(q)) if q[i] != q[i - 1]]
        if len(q) < 2: continue
        out += [c, len(q), q[0][0], q[0][1]]
        for i in range(1, len(q)):
            dx, dz = q[i][0] - q[i - 1][0], q[i][1] - q[i - 1][1]
            assert abs(dx) < 32768 and abs(dz) < 32768
            out += [dx, dz]
    return out
def lines_of(g):
    if g.is_empty: return []
    if g.geom_type == 'LineString': return [g]
    if hasattr(g, 'geoms'): return [l for q in g.geoms for l in lines_of(q)]
    return []
def clip_line(pts, tol):
    if len(pts) < 2: return []
    g = LineString(pts).simplify(tol).intersection(LOCAL)
    return [list(l.coords) for l in lines_of(g) if l.length > 1]

RC = {'trunk': 0, 'trunk_link': 0, 'primary': 0, 'primary_link': 0, 'secondary': 1, 'secondary_link': 1, 'tertiary': 1, 'tertiary_link': 1,
      'residential': 2, 'unclassified': 2, 'living_street': 2, 'service': 3, 'pedestrian': 4, 'footway': 5, 'path': 5, 'cycleway': 5, 'steps': 5, 'track': 6}
roads, rail, water, rows = [], [], [], []
road_ways = []
for w in ways.values():
    t = w.get('tags')
    if not t: continue
    pts = coords(w)
    hw = t.get('highway')
    if hw in RC and t.get('area') != 'yes' and t.get('tunnel') not in ('yes', 'building_passage') and t.get('indoor') != 'yes':
        c = RC[hw]
        if c == 5 and t.get('footway') in ('sidewalk', 'crossing'): continue
        for l in clip_line(pts, .5): roads.append((c, l))
        if c <= 1: road_ways.append((c, w))
    rw = t.get('railway')
    if rw == 'rail':
        for l in clip_line(pts, .4): rail.append((0 if t.get('usage') == 'main' else 1, l))
    elif rw == 'disused':
        for l in clip_line(pts, .6): rail.append((2, l))
    ww = t.get('waterway')
    if ww in ('river', 'stream', 'ditch', 'drain') and t.get('tunnel') is None:
        for l in clip_line(pts, .6): water.append(({'river': 0, 'stream': 1}.get(ww, 2), l))
    if t.get('natural') == 'tree_row':
        for l in clip_line(pts, .5): rows.append((0, l))
print('roads', len(roads), 'rail', len(rail), 'water', len(water))

def chains(wlist, min_len):
    """Join ways end to end, always continuing along the straightest unused neighbour."""
    ends = collections.defaultdict(list)
    for k, (c, w) in enumerate(wlist):
        ends[w['nodes'][0]].append(k); ends[w['nodes'][-1]].append(k)
    used, out = set(), []
    def heading(ns, at_end):
        a, b = (nodes[ns[-2]], nodes[ns[-1]]) if at_end else (nodes[ns[1]], nodes[ns[0]])
        return math.atan2(b[1] - a[1], b[0] - a[0])
    for k in range(len(wlist)):
        if k in used: continue
        used.add(k); ns = list(wlist[k][1]['nodes'])
        for side in (1, 0):
            while True:
                tip = ns[-1] if side else ns[0]
                hd = heading(ns, side)
                best, bd, bm = None, .9, None
                for j in ends[tip]:
                    if j in used: continue
                    m = wlist[j][1]['nodes']
                    m2 = m if m[0] == tip else m[::-1]
                    if m2[0] != tip or len(m2) < 2: continue
                    a, b2 = nodes[m2[0]], nodes[m2[1]]
                    d = abs((math.atan2(b2[1] - a[1], b2[0] - a[0]) - hd + math.pi) % (2 * math.pi) - math.pi)
                    if d < bd: best, bd, bm = j, d, m2
                if best is None: break
                used.add(best)
                ns = ns + bm[1:] if side else bm[::-1][:-1] + ns
        pts = [nodes[n] for n in ns if n in nodes]
        for l in clip_line(pts, .6):
            if LineString(l).length > min_len: out.append(l)
    return out
oneway = lambda w: w['tags'].get('oneway') == 'yes' or w['tags'].get('junction') == 'roundabout'
routes = [(0, l) for l in chains([x for x in road_ways if x[0] == 0 and not oneway(x[1])], 500)] + \
         [(1, l) for l in chains([x for x in road_ways if x[0] == 1 and not oneway(x[1])], 500)]
print('routes', len(routes), 'km', round(sum(LineString(l).length for c, l in routes) / 1000, 1))

mains = [(0, w) for w in ways.values() if w.get('tags', {}).get('railway') == 'rail' and w['tags'].get('usage') == 'main']
station = next((P(e['lon'], e['lat']) for e in tagged_nodes if e['tags'].get('railway') == 'station'), (450, -220))
tr = sorted(chains(mains, 300), key=lambda l: -LineString(l).length)
train = [(0, l) for l in tr if LineString(l).distance(shapely.Point(station)) < 60][:2] or [(0, tr[0])]
print('train paths', [round(LineString(l).length) for c, l in train], 'all', [round(LineString(l).length) for l in tr], 'station', [round(v) for v in station])

# ------------------------------------------------------------------ shop signs: a name board on the street wall of each mapped business
CAT = {'bar': 1, 'cafe': 1, 'pub': 1, 'ice_cream': 1, 'restaurant': 2, 'fast_food': 2, 'clothes': 3, 'fashion_accessories': 3, 'shoes': 3, 'jewelry': 3,
       'optician': 3, 'cosmetics': 3, 'beauty': 3, 'hairdresser': 3, 'pharmacy': 4, 'bank': 5, 'post_office': 5, 'bakery': 6, 'pastry': 6, 'deli': 6,
       'convenience': 6, 'supermarket': 6, 'wine': 6, 'butcher': 6, 'greengrocer': 6, 'townhall': 7, 'library': 7, 'theatre': 7, 'cinema': 7, 'hotel': 7, 'museum': 7}
SKIP = {'fuel', 'car', 'car_repair', 'tyres', 'motorcycle', 'hospital'}
street = unary_union([LineString(l) for c, l in roads if c <= 4])
bpolys = [b['poly'] for b in B]
btree = shapely.STRtree(bpolys)
signs = []
# The owner's friends' places. Two are mapped in OpenStreetMap; the other two are placed from published coordinates
# (JacoVino: trova-aperto.it listing for Viale Marazza 7; Martini: the bar's own site, Corso Roma 104/106).
EXTRA = [dict(type='way', center=dict(lon=8.4614556, lat=45.6982467), tags=dict(name='The Brews.', amenity='bar')),   # Corso Mazzini 31, position from its Google Maps entry
         dict(type='way', center=dict(lon=8.465957, lat=45.700315), tags=dict(name='JacoVino', amenity='bar')),
         dict(type='way', center=dict(lon=8.4638568, lat=45.6967571), toward=(123.7, 233.8), tags=dict(name='Martini', amenity='bar'))]   # faces Corso Roma
VENUE = {'The Brews.': ('brews', 13), 'JacoVino': ('jacovino', 9), 'Martini': ('martini', 10), "Durty Nelly's Irish Pub": ('durty', 11), 'Alì Babà e i 40 panini': ('alibaba', 12)}
for e in EXTRA + json.load(open('../data/osm_shops.json'))['elements']:
    t = e.get('tags', {}); name = t.get('name', '').strip()
    kind = t.get('shop') or t.get('amenity') or t.get('tourism') or 'office'
    if not name or kind in SKIP or len(name) > 34: continue
    lon, lat = (e['lon'], e['lat']) if e['type'] == 'node' else (e['center']['lon'], e['center']['lat'])
    p = shapely.Point(P(lon, lat))
    if math.hypot(p.x, p.y) > 1500: continue
    near = btree.query(p.buffer(14))
    if len(near) == 0: continue
    poly = bpolys[min(near, key=lambda i: bpolys[i].distance(p))]
    ring = poly.exterior
    target = shapely.Point(e['toward']) if 'toward' in e else p if (e['type'] == 'node' and ring.distance(p) < 3.5) else shapely.ops.nearest_points(street, p)[0]
    d = ring.project(target)
    cs = list(ring.coords); acc = 0
    for i in range(len(cs) - 1):
        seg = math.dist(cs[i], cs[i + 1])
        if acc + seg >= d or i == len(cs) - 2:
            if seg < 2.2: break
            w = min(.34 * len(name) + .9, seg - .5, 6.5)
            along = min(max(d - acc, w / 2 + .25), seg - w / 2 - .25)
            ux, uz = (cs[i + 1][0] - cs[i][0]) / seg, (cs[i + 1][1] - cs[i][1]) / seg
            x, z = cs[i][0] + ux * along, cs[i][1] + uz * along
            if all(math.hypot(x - q[0], z - q[1]) > 2.6 for q in signs):
                signs.append([round(x, 2), round(z, 2), round(uz, 3), round(-ux, 3), round(w, 2), name, CAT.get(kind, 0)])
            break
        acc += seg
venues = []
for q in signs:
    if q[5] in VENUE:
        k, cat = VENUE[q[5]]; q[6] = cat; q[4] = max(q[4], 4.2)
        if k == 'durty': q[5] = "Durty Nelly's"
        venues.append(dict(k=k, x=q[0], z=q[1], nx=q[2], nz=q[3]))
print('venues', venues)
print('signs', len(signs), [q[5] for q in signs[:8]])

# ------------------------------------------------------------------ polygons
polyS = []
for c, p in sorted(landuse, key=lambda cp: (cp[0] in (14, 15, 11, 17), cp[0] == 1, -cp[1].area)):
    q = p.simplify(1.2 if c not in (11, 15) else .3)
    for g in polys_of(q):
        polyS.append((c, list(g.exterior.coords)))
print('landuse polys', len(polyS), collections.Counter(c for c, p in polyS).most_common())
# Land cover inside the comune from the regional survey: road surfaces, yards, gardens, fields and woods as mapped
# polygons, so the ground between the houses is no longer guessed. Rings after the first of a polygon are holes (class + 100).
cover = []
if con:
    def add(c, g, tol=.4, least=12):
        g = g if g.is_valid else g.buffer(0)
        for p in polys_of(g.intersection(LOCAL)):
            p = p.simplify(tol)
            if p.area < least or not p.is_valid: continue
            for q in polys_of(p):
                cover.append((c, list(q.exterior.coords)))
                cover.extend((c + 100, list(r.coords)) for r in q.interiors if Polygon(r).area > 6)
    add(42, comune, 2)
    AG = {'seminativi': 29, 'prati, erbai in genere e le marcite': 30, 'vigneti': 31, 'frutteti': 31, 'orti': 31, 'vivai': 31}
    for g, ty in read('v_cl_agr', 'cl_agr_ty'): add(AG.get(ty, 30), g, 1.5, 40)
    for g, ty in read('v_ps_inc', 'ps_inc_ty'): add(33, g, 1.5, 40)
    for g, ty in read('v_bosco', 'bosco_ty'): add(32, g, 1.5, 30)
    YARD = {'resede, spazio esterno generico pavimentato': 25, 'resede, spazio esterno generico con presenza di vegetazione': 27, 'area di inumazione': 41}
    for g, ty in read('v_aatt', 'aatt_ty'): add(YARD.get(ty, 26), g)
    for g, ty in read('v_ar_vrd', 'ar_vrd_ty'): add(28, g)
    for g, in read('v_sd_fer'): add(34, g)
    for g, in read('v_ab_cda_vert'): add(35, g, 1)
    for g, in read('v_ar_vms'): add(24, g)
    for g, zon, fon in read('v_ac_vei', 'ac_vei_zon,ac_vei_fon'): add(21 if fon == 'non pavimentato' else 22 if zon == 'parcheggio' else 20, g, .3, 6)
    for g, in read('v_ac_ped'): add(23, g, .3, 6)
    for g, vrd in read('v_man_tr', 'man_tr_vrd'): add(36 if vrd == 'verde' else 37, g, .25, 3)
    SPORT = {'piscina ad uso residenziale': 40, 'vasca, piscina scoperta': 40, 'campo tennis': 39, 'campo basket, volley': 39, 'pista': 39, 'gradinata': 37}
    for g, ty in read('v_attr_sp', 'attr_sp_ty'): add(SPORT.get(ty, 38), g, .25, 6)
    print('land cover rings', len(cover), collections.Counter(c for c, p in cover if c < 100).most_common(8))
trees = [P(e['lon'], e['lat']) for e in tagged_nodes if e['tags'].get('natural') == 'tree']
trees = [p for p in trees if LX0 < p[0] < LX1 and LZ0 < p[1] < LZ1]
for c, l in rows:
    ls = LineString(l)
    for s in np.arange(2, ls.length, 7.5):
        q = ls.interpolate(s); trees.append((q.x, q.y))
# Parco della Resistenza is thickly wooded in the owner's screenshots but has few mapped trees: fill it, clear of the paths.
pk10 = [Polygon(p) for c, p in polyS if c == 10 and len(p) > 3]
if pk10:
    park = min(pk10, key=lambda g: g.distance(shapely.Point(-312, -211)))
    if park.distance(shapely.Point(-312, -211)) < 30:
        paths = unary_union([LineString(l).buffer(3.2) for c, l in roads if len(l) > 1 and LineString(l).intersects(park)] or [shapely.Point(1e6, 1e6)])
        have = cKDTree(np.array(trees)) if trees else None
        rr = np.random.default_rng(11); x0, z0, x1, z1 = park.bounds; added = 0
        for gx_ in np.arange(x0, x1, 8.5):
            for gz_ in np.arange(z0, z1, 8.5):
                q = shapely.Point(gx_ + rr.uniform(-3, 3), gz_ + rr.uniform(-3, 3))
                if rr.random() < .7 and park.buffer(-3).contains(q) and not paths.contains(q) and (have is None or have.query([q.x, q.y])[0] > 6):
                    trees.append((q.x, q.y)); added += 1
        print('Parco della Resistenza', round(park.area), 'm2, trees added', added)
treeS = [v for x, z in trees for v in (round(x * 4), round(z * 4))]

# ------------------------------------------------------------------ region: terrain from surveyed points, lakes, rivers, towns
reg = json.load(open('../data/osm_region.json'))['elements']
def num(s):
    s = s.replace(',', '.').replace('m', '').strip().split()
    try: return float(s[0]) if s else None
    except ValueError: return None
pts, kinds, places = [], [], []
for e in reg:
    if e['type'] != 'node': continue
    t = e['tags']; v = num(t.get('ele', ''))
    x, z = P(e['lon'], e['lat'])
    if t.get('place') in ('city', 'town', 'village', 'hamlet'):
        places.append((x, z, {'city': 3, 'town': 2, 'village': 1, 'hamlet': 0}[t['place']]))
    if v is None or not 90 < v < 4700: continue
    pts.append((x, z, v)); kinds.append(1 if t.get('natural') == 'peak' else 0)
pts = np.array(pts); kinds = np.array(kinds)
low = pts[kinds == 0]
d, ix = cKDTree(low[:, :2]).query(low[:, :2], k=9)
med = np.median(low[ix[:, 1:], 2], axis=1)
keep = np.abs(low[:, 2] - med) < 500 + .25 * med          # feet, typos
print('elevation points', len(pts), 'dropped', int((~keep).sum()))
low = low[keep]
pk = pts[kinds == 1]
d2, i2 = cKDTree(low[:, :2]).query(pk[:, :2], k=6)
pk = pk[pk[:, 2] > np.min(low[i2, 2], axis=1) - 150]
allp = np.vstack([low, pk])
# OpenStreetMap has no spot heights inside the town: anchor it with the published comune elevations
# and a gently falling Agogna valley floor.
ANCH = [(8.4623673, 45.6989107, 307), (8.459727, 45.674869, 289), (8.4514, 45.7306, 345), (8.4336, 45.7461, 367), (8.4797, 45.6436, 260),
        (8.4225, 45.6892, 397), (8.5089, 45.6486, 267), (8.5197, 45.7075, 376), (8.5347, 45.6636, 280), (8.4954, 45.6884, 330),
        (8.4435, 45.7047, 334), (8.4644, 45.7195, 326), (8.470, 45.700, 308), (8.455, 45.699, 309), (8.462, 45.706, 312), (8.463, 45.692, 302)]
anch = [P(lo, la) + (v,) for lo, la, v in ANCH]
survey = []
if con:
    for g, q in read('v_cv_liv_class', 'cv_liv_q'):
        for l in lines_of(g): survey += [(x, z, q) for x, z in l.segmentize(40).coords]
    for g, q in read('v_pt_quo', 'pt_quo_q'):
        if q: survey += [(pt.x, pt.y, q) for pt in (g.geoms if hasattr(g, 'geoms') else [g])]
    inner = comune.buffer(-150)
    anch = [a for a in anch if not inner.contains(shapely.Point(a[0], a[1]))]
    print('surveyed elevation points', len(survey))
for e in reg:
    if e['type'] == 'way' and 'Agogna' in e.get('tags', {}).get('name', ''):
        for q in e['geometry'][::6]:
            x, z = P(q['lon'], q['lat'])
            if abs(z) < 6500 and abs(x) < 4000 and not (con and comune.buffer(-150).contains(shapely.Point(x, z))):
                anch.append((x, z, float(np.interp(z, [-5300, -3500, 0, 2700, 6200], [364, 343, 303, 286, 257]))))
allp = np.vstack([allp, np.array(anch)] + ([np.array(survey)] if survey else []))

KNOWN = {'Lago di Mergozzo': 194, 'Lago di Viverone': 230, 'Lago di Candia': 226, 'Lago Sirio': 271, 'Lago di Biandronno': 239, 'Lago Delio': 930}
lakes = []
for e in reg:
    t = e.get('tags', {})
    if t.get('natural') != 'water' or e['type'] == 'node': continue
    if e['type'] == 'way':
        g = [P(q['lon'], q['lat']) for q in e['geometry']]
        polys = [Polygon(g)] if len(g) >= 4 else []
    else:
        outer = [LineString([P(q['lon'], q['lat']) for q in m['geometry']]) for m in e['members'] if m['type'] == 'way' and m['role'] != 'inner' and 'geometry' in m]
        polys = list(polygonize(unary_union(outer))) if outer else []
    for p in polys:
        if not p.is_valid: p = p.buffer(0)
        if p.area < 2.5e5: continue
        ele = num(t.get('ele', '')) or KNOWN.get(t.get('name'))
        for q in polys_of(p.simplify(35)):
            if q.area > 2.5e5: lakes.append((q, ele, t.get('name')))
print('lakes', [(n, e, round(p.area / 1e6, 1)) for p, e, n in lakes if p.area > 3e6])
shore = [(x, z, e) for p, e, n in lakes if e for x, z in p.exterior.segmentize(400).coords]
allp = np.vstack([allp, np.array(shore)])

gx = np.arange(GX0, GX1 + 1, CELL); gz = np.arange(GZ0, GZ1 + 1, CELL)
XX, ZZ = np.meshgrid(gx, gz)
Hh = LinearNDInterpolator(allp[:, :2], allp[:, 2])(XX, ZZ)
_, j = cKDTree(allp[:, :2]).query(np.c_[XX.ravel(), ZZ.ravel()])
Hh = np.where(np.isnan(Hh), allp[j, 2].reshape(XX.shape), Hh)
base = gaussian_filter(minimum_filter(Hh, size=25), 8)
relief = np.clip(Hh - base, 0, None)
rng = np.random.default_rng(7)
def fbm(shape, octaves, ridged):
    out = np.zeros(shape); amp = 1; tot = 0
    for o in range(octaves):
        n = 5 * 2 ** o
        g = rng.random((int(n * shape[0] / shape[1]) + 3, n + 3))
        f = zoom(g, (shape[0] / (g.shape[0] - 2), shape[1] / (g.shape[1] - 2)), order=3)[:shape[0], :shape[1]]
        f = 1 - np.abs(2 * f - 1) if ridged else f
        out += amp * f; tot += amp; amp *= .55
    return out / tot
soft = gaussian_filter(Hh, 1.1)
Hs = np.where(relief > 60, .5 * Hh + .5 * soft, soft)            # keep summits sharp, soften the facets
detail = (fbm(Hh.shape, 6, True) - .62) * np.clip(relief, 0, 1500) * .34
Hs = Hs + detail * np.clip((relief - 40) / 300, 0, 1)
Hs = np.maximum(Hs, base - 5)
for x, z, v in pk:                                                # exact heights at the surveyed summits
    i = int(round((z - GZ0) / CELL)); k = int(round((x - GX0) / CELL))
    if 0 <= i < Hs.shape[0] and 0 <= k < Hs.shape[1] and v > 1500: Hs[i, k] = max(Hs[i, k], v)
calm = np.clip((np.hypot(XX, ZZ) - 2500) / 4000, 0, 1)            # no invented detail where the ground was surveyed
if survey: Hs = soft * (1 - calm) + Hs * calm
else: Hs = gaussian_filter(Hs, 1.2) * (1 - calm) + Hs * calm
# Real relief where the elevation tiles are present: 3 arc-second tiles (Viewfinder Panoramas, zone L32),
# read straight from the zip. Inside the comune the regional survey stays, blended into the tiles over 1.5 km.
DEMZIP = '../data/L32.zip'
if os.path.exists(DEMZIP):
    import zipfile
    from scipy.ndimage import map_coordinates, distance_transform_edt
    zf = zipfile.ZipFile(DEMZIP)
    lonG = LON0 + XX / KX; latG = LAT0 - ZZ / KY
    la0, la1 = int(math.floor(latG.min())), int(math.floor(latG.max()))
    lo0, lo1 = int(math.floor(lonG.min())), int(math.floor(lonG.max()))
    mos = np.full(((la1 - la0 + 1) * 1200 + 1, (lo1 - lo0 + 1) * 1200 + 1), np.nan, np.float32)
    names = {os.path.basename(n).upper(): n for n in zf.namelist()}
    used = []
    for la in range(la0, la1 + 1):
        for lo in range(lo0, lo1 + 1):
            n = names.get('N%02dE%03d.HGT' % (la, lo))
            if not n or zf.getinfo(n).file_size != 1201 * 1201 * 2: continue
            t = np.frombuffer(zf.read(n), '>i2').reshape(1201, 1201).astype(np.float32)
            t[t < -500] = np.nan
            r = (la1 - la) * 1200; c = (lo - lo0) * 1200
            mos[r:r + 1201, c:c + 1201] = t; used.append(os.path.basename(n))
    gaps = np.isnan(mos)
    if gaps.any():
        ix = distance_transform_edt(gaps, return_distances=False, return_indices=True)
        mos = mos[tuple(ix)]
    Hd = map_coordinates(gaussian_filter(mos, .9), [(la1 + 1 - latG) * 1200, (lonG - lo0) * 1200], order=1, mode='nearest')
    if survey:
        far_from = shapely.distance(comune, shapely.points(XX, ZZ))
        w = np.clip(1 - far_from / 1500, 0, 1); w = w * w * (3 - 2 * w)
        print('survey against tiles inside the comune: median difference', round(float(np.median((soft - Hd)[w == 1])), 1), 'm')
        Hs = Hd + w * (soft - Hd)
    else: Hs = Hd.astype(np.float64)
    fixed = 0
    for x, z, v in pk:                                            # mapped summit heights, where the 250 m grid shaves the top off
        i = int(round((z - GZ0) / CELL)); k = int(round((x - GX0) / CELL))
        if 0 <= i < Hs.shape[0] and 0 <= k < Hs.shape[1] and v > 1500 and 0 < v - Hs[i, k] < 250: Hs[i, k] = v; fixed += 1
    print('elevation tiles', used, 'gaps filled', int(gaps.sum()), 'summits restored', fixed)
for p, e, n in lakes:
    if e: Hs[shapely.contains_xy(p, XX, ZZ)] = e
i0 = int(round((0 - GZ0) / CELL)); k0 = int(round((0 - GX0) / CELL))
print('terrain', Hs.shape, 'origin h', round(Hs[i0, k0]), 'max', round(Hs.max()), 'min', round(Hs.min()))
dm = np.clip(np.round(Hs * 10), 0, 65535).astype(np.int64)
dem = np.diff(np.c_[np.zeros(len(gz), np.int64), dm], axis=1)
dem16 = (dem & 0xffff).astype(np.uint16).ravel()

far = lambda items: stream(items, unit=1 / 8)
lakeS = far([(1 if e else 0, list(p.exterior.coords)) for p, e, n in lakes])
rivers = []
for e in reg:
    if e['type'] == 'way' and e.get('tags', {}).get('waterway') == 'river':
        l = LineString([P(q['lon'], q['lat']) for q in e['geometry']]).simplify(40)
        rivers.append((2 if 'Agogna' in e['tags'].get('name', '') else 4, list(l.coords)))
riverS = far(rivers)
placeS = [v for x, z, k in places if GX0 < x < GX1 and GZ0 < z < GZ1 for v in (round(x / 8), round(z / 8), k)]
print('places', len(placeS) // 3, 'rivers', len(rivers))
named = sorted([(e['tags']['name'], num(e['tags']['ele'])) + P(e['lon'], e['lat']) for e in reg if e['type'] == 'node' and e['tags'].get('natural') == 'peak'
                and e['tags'].get('name') and num(e['tags'].get('ele', ''))], key=lambda q: -q[1])

# ------------------------------------------------------------------ pack
churches = []
for b in osmB:
    if b['typ'] == 4 and b['poly'].area > 90:
        xy = list(b['poly'].minimum_rotated_rectangle.exterior.coords)
        e1 = math.dist(xy[0], xy[1]); e2 = math.dist(xy[1], xy[2])
        a = math.atan2(xy[1][1] - xy[0][1], xy[1][0] - xy[0][0])
        if e2 > e1: e1, e2, a = e2, e1, a + math.pi / 2
        c = b['poly'].minimum_rotated_rectangle.centroid
        churches.append(dict(n=b['t'].get('name', ''), x=round(c.x, 1), z=round(c.y, 1), l=round(e1 / 2, 1), w=round(e2 / 2, 1), a=round(a, 3), h=round(b['h'], 1)))
landmarks = {}
for b in B:
    n = b['t'].get('name')
    if n and (b['typ'] in (4, 5) or 'Palazzo' in n or 'Teatro' in n):
        c = b['poly'].centroid; landmarks[n] = [round(c.x, 1), round(c.y, 1), round(b['h'], 1)]
sections = dict(
    dem=dem16, bH=np.array(bH, np.int16), bV=np.array(bV, np.int16), bL=np.array(bL, np.uint8), bT=np.array(bT, np.uint8), bT2=np.array(bT2, np.uint16),
    roads=np.array(stream(roads), np.int16), rail=np.array(stream(rail), np.int16), water=np.array(stream(water), np.int16),
    cover=np.array(stream(cover), np.int16), routes=np.array(stream(routes), np.int16), train=np.array(stream(train), np.int16), polys=np.array(stream(polyS), np.int16),
    trees=np.array(treeS, np.int16), lakes=np.array(lakeS, np.int16), rivers=np.array(riverS, np.int16), places=np.array(placeS, np.int16))
head = dict(venues=venues, hotel=hotel, stationHouse=station_house, memorial=memorial, oratorio=oratorio, gil=gil, bosco=bosco, signs=signs, churches=churches, grid=[GX0, GZ0, CELL, len(gx), len(gz)], local=[LX0, LZ0, LX1, LZ1], station=[round(v, 1) for v in station], towers=tw,
            landmarks=landmarks, peaks=[[n, v, round(x), round(z)] for n, v, x, z in named[:40]], sections={})
body = b''
for k, a in sections.items():
    head['sections'][k] = [a.dtype.name, len(body), len(a)]
    body += a.tobytes()
    print(f'  {k:8s}{a.dtype.name:8s}{len(a):9d}{a.nbytes / 1024:9.0f} KB')
hj = json.dumps(head, separators=(',', ':'), ensure_ascii=False).encode()
blob = len(hj).to_bytes(4, 'little') + hj + body
z = zlib.compress(blob, 9)
open('data.b64', 'w').write(base64.b64encode(z).decode())
json.dump(head, open('head.json', 'w'), ensure_ascii=False, indent=1)
print('raw', len(blob) // 1024, 'KB  deflated', len(z) // 1024, 'KB  base64', len(z) * 4 // 3 // 1024, 'KB')
