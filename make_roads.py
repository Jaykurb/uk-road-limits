"""Packs every UK road and speed camera from an OpenStreetMap extract into roads.bin.

File: "NAG1", date u32 (yyyymmdd), tile count u32, then per tile row i32, col i32, offset u32, length u32,
then raw-deflate blobs. Coordinates are 1e-5 degree integers. """
import datetime, math, re, struct, sys, zlib
from collections import defaultdict

LAT, LON = 0.04, 0.06
KINDS = ["road", "motorway", "trunk", "primary", "secondary", "tertiary", "unclassified", "residential",
         "living_street", "motorway_link", "trunk_link", "primary_link", "secondary_link", "tertiary_link"]
CODE = {k: i for i, k in enumerate(KINDS)}
NAMED = {"motorway": 70, "nsl_dual": 70, "nsl_single": 60, "nsl_restricted": 30, "urban": 30}


def mph(raw):
    """OpenStreetMap maxspeed value to mph, or 0 when it can't be trusted."""
    s = (raw or "").strip().lower()
    if s == "gb-wls:nsl_restricted":
        return 20
    m = re.fullmatch(r"(?:gb|uk)(?:-[a-z]+)?:(\w+)", s)
    if m:
        return NAMED.get(m[1], 0)
    m = re.fullmatch(r"(\d+)\s*(mph)?", s)
    if not m:
        return 0
    v = int(m[1])
    # UK signs are in mph, so a bare 50 is far more likely a missing unit than 50 km/h.
    if not m[2] and v not in (20, 30, 40, 50, 60, 70):
        v = round(v / 1.609344)
    return v if 5 <= v <= 70 else 0


def varint(out, n):
    while n > 127:
        out.append(n & 127 | 128)
        n >>= 7
    out.append(n)


def signed(out, n):
    varint(out, n << 1 if n >= 0 else (-n << 1) - 1)


def text(out, s):
    b = (s or "").encode()[:120].decode(errors="ignore").encode()
    varint(out, len(b))
    out += b


def thin(p):
    """Drops points that sit within about a metre of a straight line. Ends always stay."""
    if len(p) < 3:
        return p
    k = math.cos(math.radians(p[0][0] / 1e5))
    out = [p[0]]
    for i in range(1, len(p) - 1):
        (ay, ax), (by, bx), (cy, cx) = out[-1], p[i], p[i + 1]
        dx, dy = (cx - ax) * k, cy - ay
        n = math.hypot(dx, dy)
        if n == 0 or abs(dx * (by - ay) - dy * (bx - ax) * k) / n > 0.9:
            out.append(p[i])
    out.append(p[-1])
    return out


def tile(lat, lon):
    return math.floor(lat / 1e5 / LAT), math.floor(lon / 1e5 / LON)


def tiles_of(p):
    seen = set()
    for a, b in zip(p, p[1:]):
        (r1, c1), (r2, c2) = tile(*a), tile(*b)
        for r in range(min(r1, r2), max(r1, r2) + 1):
            for c in range(min(c1, c2), max(c1, c2) + 1):
                seen.add((r, c))
    return seen


def encode_way(wid, t, pts):
    kind = t["highway"]
    base = mph(t.get("maxspeed")) or mph(t.get("maxspeed:type")) or mph(t.get("source:maxspeed"))
    fwd = mph(t.get("maxspeed:forward")) or base
    back = mph(t.get("maxspeed:backward")) or base
    one = t.get("oneway", "")
    if one in ("yes", "true", "1"): d = 1
    elif one in ("-1", "reverse"): d = 2
    elif one == "no": d = 0
    else: d = 1 if kind == "motorway" or t.get("junction") == "roundabout" else 0
    var = t.get("maxspeed:variable", "no") != "no" or t.get("maxspeed") == "signals"
    o = bytearray()
    varint(o, wid)
    o += bytes([CODE[kind], d | (4 if var else 0), fwd, back])
    text(o, t.get("name")); text(o, t.get("ref"))
    varint(o, len(pts))
    y = x = 0
    for a, b in pts:
        signed(o, a - y); signed(o, b - x)
        y, x = a, b
    return o


def pack(ways, cams, path, date):
    keys = sorted(set(ways) | set(cams))
    at, index, blobs = 12 + 16 * len(keys), bytearray(), []
    for k in keys:
        n, body = ways.get(k, (0, b""))
        raw = bytearray()
        varint(raw, n); raw += body
        cs = cams.get(k, [])
        varint(raw, len(cs))
        for cid, la, lo, lim in cs:
            varint(raw, cid); signed(raw, la); signed(raw, lo); raw.append(lim)
        z = zlib.compressobj(9, zlib.DEFLATED, -15)
        blob = z.compress(bytes(raw)) + z.flush()
        index += struct.pack("<iiII", k[0], k[1], at, len(blob))
        at += len(blob); blobs.append(blob)
    with open(path, "wb") as f:
        f.write(b"NAG1" + struct.pack("<II", date, len(keys)) + index)
        for b in blobs: f.write(b)
    return len(keys), at


def main(src, dst):
    import osmium
    ways, cams = defaultdict(lambda: [0, bytearray()]), defaultdict(list)
    known, total = defaultdict(float), defaultdict(float)
    for o in osmium.FileProcessor(src).with_locations():
        if o.is_node():
            if o.tags.get("highway") == "speed_camera":
                la, lo = round(o.location.lat * 1e5), round(o.location.lon * 1e5)
                cams[tile(la, lo)].append((o.id, la, lo, mph(o.tags.get("maxspeed"))))
        elif o.is_way() and o.tags.get("highway") in CODE:
            p = []
            for n in o.nodes:
                if n.location.valid():
                    q = (round(n.location.lat * 1e5), round(n.location.lon * 1e5))
                    if not p or p[-1] != q: p.append(q)
            if len(p) < 2: continue
            t = {x.k: x.v for x in o.tags}
            q = thin(p)
            e = encode_way(o.id, t, q)
            for k in tiles_of(q):
                ways[k][0] += 1; ways[k][1].extend(e)
            km = sum(math.hypot(b[0] - a[0], (b[1] - a[1]) * 0.6) for a, b in zip(q, q[1:])) * 0.00111
            total[t["highway"]] += km
            if mph(t.get("maxspeed")) or mph(t.get("maxspeed:type")): known[t["highway"]] += km
    for k in sorted(total, key=total.get, reverse=True):
        print(f"ROADS {k}: {total[k]:.0f} km, limit known on {100 * known[k] / total[k]:.0f}%")
    n, size = pack(ways, cams, dst, int(datetime.date.today().strftime("%Y%m%d")))
    print(f"ROADS {n} tiles, {sum(len(c) for c in cams.values())} cameras, {size / 1e6:.1f} MB")
    assert n > 12000, "far too few tiles, refusing to publish"
    assert sum(total.values()) > 400_000, "far too little road, refusing to publish"
    assert known["motorway"] > 6000, "motorway limits are missing, refusing to publish"


assert [mph(x) for x in ("50 mph", "50mph", "50", "80", "GB:nsl_single", "GB:motorway", "signals", "none", None, "500 mph", "GB-WLS:nsl_restricted")] \
    == [50, 50, 50, 50, 60, 70, 0, 0, 0, 0, 20]
if __name__ == "__main__":
    main(*sys.argv[1:])
