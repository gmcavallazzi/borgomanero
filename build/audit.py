# Cell-by-cell comparison of the raw records with the buildings that end up in the model.
# Run from build/:  python3 audit.py [half-size m] [cell m] [centre x] [centre z]   -> audit.json
import sys, json, math, io, contextlib, collections
HALF = float(sys.argv[1]) if len(sys.argv) > 1 else 100.
CELL = float(sys.argv[2]) if len(sys.argv) > 2 else 5.
CX = float(sys.argv[3]) if len(sys.argv) > 3 else 0.
CZ = float(sys.argv[4]) if len(sys.argv) > 4 else 0.
src = open('prep.py').read()
head = src[:src.index('bH, bV, bL, bT, bT2 = [], [], [], [], []')]
ns = {'__name__': 'prep'}
buf = io.StringIO()
with contextlib.redirect_stdout(buf): exec(compile(head, 'prep.py', 'exec'), ns)
import shapely
from shapely.geometry import box
from shapely.ops import unary_union
B, towers, osmB, read, polys_of, roof_mesh, rnd, con = (ns[k] for k in ('B', 'towers', 'osmB', 'read', 'polys_of', 'roof_mesh', 'rnd', 'con'))
win = box(CX - HALF - 30, CZ - HALF - 30, CX + HALF + 30, CZ + HALF + 30)

# ---- raw records
vols = []
for g, av, por, qe, acq, agg, modo, sc in read('v_un_vol', 'un_vol_av,un_vol_por,un_vol_qe,data_acq,data_agg,modo_prod,sc_acq'):
    g = g if g.is_valid else g.buffer(0)
    if g.intersects(win): vols.append(dict(poly=g, av=av, por=por, qe=qe, acq=(acq or '')[:10], agg=(agg or '')[:10], modo=modo, sc=sc))
mins = []
for g, ty in read('v_edi_min', 'edi_min_ty'):
    g = g if g.is_valid else g.buffer(0)
    if g.intersects(win): mins.append(dict(poly=g, ty=ty))
edis = []
for g, ty, uso, st in read('v_edifc', 'edifc_ty,edifc_uso,edifc_stat'):
    g = g if g.is_valid else g.buffer(0)
    if g.intersects(win): edis.append(dict(poly=g, ty=ty, uso=uso, st=st))
osm = [b for b in osmB if b['poly'].intersects(win)]

# ---- the model: what the page really draws
model, dropped = [], []
roofable = ns['roofable']
for b in B:
    if not b['poly'].intersects(win): continue
    made = roofable(b)
    if not made: dropped.append(dict(poly=b['poly'], why='no roof mesh', h=b['h'])); continue
    for p, (levels, verts, ring_ids, tris) in made:
        pitch = 0 if b['flat'] else (.52 if b['typ'] == 4 else .34 + .1 * rnd(b['id'], 3))
        model.append(dict(poly=p, h=b['h'], typ=b['typ'], ridge=b['h'] + pitch * max(levels or [0]), style=b['style']))
tw = [dict(poly=t['poly'], h=t.get('bd_h')) for t in towers if t['poly'].intersects(win)]

def tree(items): return shapely.STRtree([i['poly'] for i in items]) if items else None
T = {k: tree(v) for k, v in dict(vols=vols, mins=mins, osm=osm, model=model, tw=tw, dropped=dropped, edis=edis).items()}
def cover(items, t, c):
    if t is None: return 0., None
    hit = [(items[k], items[k]['poly'].intersection(c).area) for k in t.query(c)]
    hit = [(i, a) for i, a in hit if a > 0]
    if not hit: return 0., None
    u = unary_union([i['poly'] for i, a in hit]).intersection(c).area
    return u / c.area, max(hit, key=lambda q: q[1])[0]

n = int(round(2 * HALF / CELL)); cells = []
for j in range(n):
    for i in range(n):
        x0, z0 = CX - HALF + i * CELL, CZ - HALF + j * CELL
        c = box(x0, z0, x0 + CELL, z0 + CELL)
        fv, v = cover(vols, T['vols'], c); fm, m = cover(mins, T['mins'], c); fo, o = cover(osm, T['osm'], c)
        fM, M = cover(model, T['model'], c); ft, t = cover(tw, T['tw'], c); fd, d = cover(dropped, T['dropped'], c)
        rec = [q['poly'] for q, tr in ((vols, T['vols']), (mins, T['mins'])) if tr is not None for q in [q[k] for k in tr.query(c)]]
        frec = unary_union(rec).intersection(c).area / c.area if rec else 0.
        mod = [q['poly'] for q, tr in ((model, T['model']), (tw, T['tw'])) if tr is not None for q in [q[k] for k in tr.query(c)]]
        fmod = unary_union(mod).intersection(c).area / c.area if mod else 0.
        cells.append(dict(i=i, j=j, x=x0 + CELL / 2, z=z0 + CELL / 2,
            rec=round(frec, 2), vol=round(fv, 2), minor=round(fm, 2), osm=round(fo, 2), model=round(fmod, 2), tower=round(ft, 2), drop=round(fd, 2),
            av=v and v['av'], qe=v and v['qe'], por=v and v['por'], acq=v and v['acq'], modo=v and v['modo'],
            mh=M and round(M['h'], 1), ridge=M and round(M['ridge'], 1), typ=M and M['typ'], style=M and M['style'],
            oh=o and round(o['h'], 1), otag=o and {k: o['t'][k] for k in ('height', 'building:levels', 'name', 'building') if k in o['t']},
            why=d and d['why']))
inwin = box(CX - HALF, CZ - HALF, CX + HALF, CZ + HALF)
def ring(p): return [[round(x, 2), round(z, 2)] for x, z in p.exterior.coords]
out = dict(half=HALF, cell=CELL, cx=CX, cz=CZ, n=n, cells=cells,
    vols=[dict(r=[ring(q) for q in polys_of(v['poly'])], av=v['av'], qe=v['qe'], por=v['por'], acq=v['acq'], agg=v['agg'], modo=v['modo'], sc=v['sc']) for v in vols],
    mins=[dict(r=[ring(q) for q in polys_of(v['poly'])], ty=v['ty']) for v in mins],
    osm=[dict(r=ring(v['poly']), h=v['h'], t=v['t']) for v in osm],
    model=[dict(r=ring(v['poly']), h=v['h'], ridge=round(v['ridge'], 1), typ=v['typ'], style=v['style']) for v in model],
    towers=[dict(r=ring(v['poly']), h=v['h']) for v in tw],
    dropped=[dict(r=ring(v['poly']), why=v['why'], h=v['h']) for v in dropped],
    edis=[dict(ty=v['ty'], uso=v['uso'], st=v['st'], a=round(v['poly'].area)) for v in edis if v['poly'].intersects(inwin)])
json.dump(out, open('audit.json', 'w'))
iv = [v for v in vols if v['poly'].intersects(inwin)]
print('volumes in square', len(iv), 'without height', sum(v['av'] is None for v in iv), '| minor', sum(m['poly'].intersects(inwin) for m in mins),
      '| osm', sum(o['poly'].intersects(inwin) for o in osm), '| model', sum(m['poly'].intersects(inwin) for m in model), '| dropped', [(d['why'], round(d['poly'].area)) for d in dropped if d['poly'].intersects(inwin)])
for k in ('por', 'acq', 'agg', 'modo', 'sc'): print(k, collections.Counter(v[k] for v in iv).most_common(6))
print('heights', sorted(v['av'] for v in iv if v['av'] is not None))
print('qe', sorted(v['qe'] for v in iv if v['qe'] is not None)[:10], sum(v['qe'] is not None for v in iv))
