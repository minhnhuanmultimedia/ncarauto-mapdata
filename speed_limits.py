"""Builds app/src/main/assets/speedlimits.bin from an OpenStreetMap extract.

Usage: python3 speed_limits.py vietnam-latest.osm.pbf speedlimits.bin [--signs-only]   (needs: pip install osmium)
--signs-only leaves out the guessed limits: the small file the APK carries.
Data (c) OpenStreetMap contributors, ODbL 1.0.

Format, big-endian: int count, then per cell (0.01 degrees, sorted by key) int key (y * 100000 + x),
int offset, int length, then the cells' zlib blocks, which the app inflates one at a time. A block
holds per segment short lat, short lon (of the start, from the cell's corner, 1e-5 degrees),
short dlat, short dlon (to the end), byte forward limit, byte backward limit (km/h, 0: none;
+128: not from a sign but guessed from the road's class).

Where a way has no number: "VN:urban" gives the built-up area limit, and a residential or living
street is guessed at 50.
"""
import collections, math, struct, sys, zlib

ROADS = {"motorway", "trunk", "primary", "secondary", "tertiary", "unclassified", "residential",
         "living_street", "road", "service"}

ESTIMATED = 128
CELL = 1000  # 0.01 degrees; CELL and MARGIN as in SpeedLimits.kt
MARGIN = 30
URBAN_TAGS = ("maxspeed", "maxspeed:type", "source:maxspeed", "zone:traffic")


def number(value):
    """A plain km/h number, else 0."""
    return int(value) if value and value.isdigit() and 5 <= int(value) <= 120 else 0


def fallback(tags):
    """The limit of a way with no number, 0 where unknown."""
    if any(tags.get(key) == "VN:urban" for key in URBAN_TAGS):
        # 60 on a one-way road of two lanes or more (each half of a divided road is one), else 50.
        lanes = tags.get("lanes", "")
        return 60 if tags.get("oneway") in ("yes", "-1") and lanes.isdigit() and int(lanes) >= 2 else 50
    if tags.get("highway") in ("residential", "living_street"):
        return 50 | ESTIMATED
    return 0


def limits(tags):
    """(forward, backward) bytes of a way as in the file, 0 where unknown."""
    both = number(tags.get("maxspeed"))
    forward = number(tags.get("maxspeed:forward")) or both
    backward = number(tags.get("maxspeed:backward")) or both
    guess = fallback(tags)
    forward, backward = forward or guess, backward or guess
    oneway = tags.get("oneway")
    if oneway == "yes":
        backward = 0
    elif oneway == "-1":
        forward = 0
    return forward, backward


def simplify(points, tolerance=5e-5):
    """Douglas-Peucker: drops points less than about 5 m off the line."""
    if len(points) < 3:
        return points
    (ax, ay), (bx, by) = points[0], points[-1]
    length = math.hypot(bx - ax, by - ay)
    def off(p):
        if not length:
            return math.hypot(p[0] - ax, p[1] - ay)
        return abs((bx - ax) * (ay - p[1]) - (ax - p[0]) * (by - ay)) / length
    index = max(range(1, len(points) - 1), key=lambda i: off(points[i]))
    if off(points[index]) <= tolerance:
        return [points[0], points[-1]]
    return simplify(points[: index + 1], tolerance)[:-1] + simplify(points[index:], tolerance)


def pack(records):
    """The file for segments packed as >iihhBB (lat, lon, dlat, dlon, forward, backward)."""
    cells = collections.defaultdict(bytearray)

    def span(a, b):
        return range((min(a, b) - MARGIN) // CELL, (max(a, b) + MARGIN) // CELL + 1)

    for record in records:
        lat, lon, dlat, dlon, forward, backward = struct.unpack(">iihhBB", record)
        # A long segment is cut up, or it would be stored in every cell of its bounding box.
        parts = max(1, math.ceil(max(abs(dlat), abs(dlon)) / CELL))
        for i in range(parts):
            y0, x0 = lat + dlat * i // parts, lon + dlon * i // parts
            y1, x1 = lat + dlat * (i + 1) // parts, lon + dlon * (i + 1) // parts
            for y in span(y0, y1):
                for x in span(x0, x1):
                    cells[y * 100000 + x] += struct.pack(
                        ">hhhhBB", y0 - y * CELL, x0 - x * CELL, y1 - y0, x1 - x0, forward, backward)
    index, blocks = bytearray(struct.pack(">i", len(cells))), bytearray()
    start = 4 + 12 * len(cells)
    for key in sorted(cells):
        block = zlib.compress(bytes(cells[key]), 9)
        index += struct.pack(">iii", key, start + len(blocks), len(block))
        blocks += block
    return bytes(index + blocks)


def main(source, target, flag=None):
    if flag not in (None, "--signs-only"):
        sys.exit(f"unknown option {flag}")
    import osmium

    records = []
    sources = collections.Counter()

    class Ways(osmium.SimpleHandler):
        def way(self, way):
            if way.tags.get("highway", "").removesuffix("_link") not in ROADS:
                return
            forward, backward = limits(way.tags)
            if flag:
                forward, backward = (0 if v & ESTIMATED else v for v in (forward, backward))
            if not forward and not backward:
                return
            try:
                points = simplify([(n.lat, n.lon) for n in way.nodes])
            except osmium.InvalidLocationError:
                return
            fixed = [(round(lat * 1e5), round(lon * 1e5)) for lat, lon in points]
            value = forward or backward
            source = "guessed" if value & ESTIMATED else "sign" if any(
                number(way.tags.get(k)) for k in ("maxspeed", "maxspeed:forward", "maxspeed:backward")) else "VN:urban"
            before = len(records)
            for (lat, lon), (end_lat, end_lon) in zip(fixed, fixed[1:]):
                dlat, dlon = end_lat - lat, end_lon - lon
                parts = max(1, math.ceil(max(abs(dlat), abs(dlon)) / 30000))
                for i in range(parts):
                    a = (lat + dlat * i // parts, lon + dlon * i // parts)
                    b = (lat + dlat * (i + 1) // parts, lon + dlon * (i + 1) // parts)
                    records.append(struct.pack(">iihhBB", *a, b[0] - a[0], b[1] - a[1], forward, backward))
            sources[source] += len(records) - before

    Ways().apply_file(source, locations=True)
    if not records:
        sys.exit("no speed limits found")
    data = pack(records)
    with open(target, "wb") as out:
        out.write(data)
    print(f"RESULT segments: {len(records)}, bytes: {len(data)}, by source: {dict(sources)}")


if __name__ == "__main__":
    main(*sys.argv[1:])
