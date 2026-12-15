"""Independent Sky Patrol membership, frame matching and crowding checks."""
import argparse
import csv
from decimal import Decimal
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1] / "data"
RELEASE = "tess-t472-b7df7b3e69fb"
SECTORS = (46, 91)
MISSING = {(1, 91), (5, 91), (7, 46)}
# Sky Patrol /v3/tess/sources/<id>?release=... values in percent, rounded.
FOOTPRINTS = [(7.86305, 10.60401), (1.06918, 1.04364), (.43172, .59662),
              (12.22164, 11.35774), (2.49860, 2.71660), (.98026, 1.01266),
              (.56400, .49472), (6.94210, 7.44571), (4.43026, 4.49181)]


def distance(a, b):
    x, y, u, v = [math.radians(float(r[key])) for r in (a, b) for key in ("ra", "dec")]
    h = math.sin((y-v)/2)**2 + math.cos(y)*math.cos(v)*math.sin((x-u)/2)**2
    return 7200 * math.degrees(math.asin(math.sqrt(h)))


def catalogue(stars):
    cone = json.loads((DATA / "controls-cone.json").read_text())
    rows = cone["sources"]
    assert len(rows) == 28 and not cone["truncated"] and cone["release_id"] == RELEASE
    target = min(rows, key=lambda x: distance(x, cone["query"]))
    assert target["source_id"] == "4021762621188215918"
    selected = []
    for q in rows:
        d = distance(q, cone["query"])
        assert abs(q["sep_arcsec"] - d) < .003 and d <= 600
        if (120 <= d and abs(q["mags"]["T_est"] - target["mags"]["T_est"]) <= 1.5
                and q["crowding"]["contam_fraction"] <= .20 and q["aperture_radius_pix"] == 1.5
                and set(SECTORS) <= set(q["indexed_sectors"])):
            selected.append(q)
    selected.sort(key=lambda x: distance(x, cone["query"]))
    assert len(stars) == len(selected)+1 == 9
    for idx, (star, src) in enumerate(zip(stars, [target]+selected)):
        assert int(star["idx"]) == idx and star["source_id"] == src["source_id"]
        assert distance(star, src) < 1.e-8 and float(star["sep"]) == src["sep_arcsec"]
        assert src["mags"]["T_est_method"] == "G_BP_RP_colour"
        for col in ("G", "g", "r", "i", "T"):
            assert float(star[col]) == src["mags"]["T_est" if col == "T" else col]
        assert float(star["contam"]) == src["crowding"]["contam_fraction"]
        assert all(int(star[f"bad{s}"]) == ((idx, s) in MISSING) for s in SECTORS)
        if idx:
            assert float(star["g"]) - float(star["r"]) > target["mags"]["g"] - target["mags"]["r"]
        nearest = min(distance(star, other) for other in rows if other != src)
        assert (nearest < 31.5) == (idx == 7)
        assert min(distance(star, other) for other in stars if star != other) > 82.67
    print("Catalogue: 8 controls, 5 with both sectors. Target bluer in g-r than all 8.")


def fields(folder, stars):
    for i, star in enumerate(stars):
        record = json.loads((folder / (star["source_id"] + ".json")).read_text())
        assert record["release_id"] == RELEASE and record["source"]["source_id"] == star["source_id"]
        by_sector = {p["sector"]: p for p in record["source"]["footprints"]}
        for s, expected in zip(SECTORS, FOOTPRINTS[i]):
            p = by_sector[s]
            assert (p["camera"], p["ccd"]) == {46: (4, 1), 91: (1, 3)}[s]
            f = p["crowding"]
            assert f["kind"] == "footprint" and f["band"] == "T"
            ratio = f["contam_ratio"]
            assert abs(ratio/(1+ratio) - f["contam_fraction"]) < 1.e-7
            assert abs(100*f["contam_fraction"] - expected) < .000005
    print("Footprint estimates: 18 matches.")


def raw(folder, stars, records, ref):
    for i, star in enumerate(stars):
        body = (folder / (star["source_id"] + ".csv")).read_bytes()
        lines = body.splitlines(keepends=True)
        text = b"".join(line for line in lines if not line.startswith(b"#"))
        assert sha256(text).hexdigest() == star["sha256"]
        header = [line.decode().strip() for line in lines if line.startswith(b"#")]
        assert "# release_id: " + RELEASE in header and "# source_id: " + star["source_id"] in header
        missing = [int(h.split()[2]) for h in header if h.startswith("# unreadable_sectors:")]
        assert missing == [s for s in SECTORS if (i, s) in MISSING]
        seen = set()
        for item in csv.DictReader(text.decode().splitlines()):
            key = (i, item["image_id"])
            assert key not in seen and key in records
            seen.add(key)
            row = records[key]
            assert ref[int(row["j"])]["sector"] == item["sector"]
            assert (row["q"], row["bjd"], row["flux"], row["err"]) == (
                item["quality"], item["bjd"], item["flux"], item["flux_err"])
            assert item["valid"] == item["detected"] == "1" and item["mag_is_limit"] == "0"
            assert float(item["aperture_radius"]) == 1.5
        assert len(seen) == sum(int(star[f"n{s}"]) for s in SECTORS)
    print("Original CSVs: body digests, header flags and all images match.")


def check(source=None, metadata=None):
    with (DATA / "controls-stars.csv").open() as f:
        stars = list(csv.DictReader(f))
    catalogue(stars)
    with (DATA / "tess.csv").open() as f:
        ref = list(csv.DictReader(f))
    records, samples = {}, {}
    maxshift = 0
    with gzip.open(DATA / "controls-flux.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            i, j = int(r["idx"]), int(r["j"])
            assert 0 <= i <= 8 and 0 <= j < len(ref)
            s = int(ref[j]["sector"])
            key = (i, ref[j]["image_id"])
            assert key not in records and (i, s) not in MISSING
            records[key] = r
            assert r["q"] == ref[j]["quality"] and int(r["q"]) & 49335 == 0
            assert float(r["flux"]) > 0 and float(r["err"]) > 0
            maxshift = max(maxshift, abs(Decimal(r["bjd"])-Decimal(ref[j]["bjd"]))*86400)
            if not i:
                assert (r["flux"], r["err"], r["bjd"]) == (ref[j]["flux"], ref[j]["flux_err"], ref[j]["bjd"])
            samples.setdefault((i, s), []).append((int(r["q"]), float(r["flux"])))
    assert Decimal(".819") < maxshift < Decimal(".821")
    for i, star in enumerate(stars):
        for s, count, clean in ((46, 3264, 2589), (91, 6824, 5648)):
            rows = samples.get((i, s), [])
            assert len(rows) == int(star[f"n{s}"]) == (0 if (i, s) in MISSING else count)
            if rows:
                flux = [v for q, v in rows if q == 0]
                assert len(flux) == clean
                m = median(flux)
                mad = 100*median(abs(v-m) for v in flux)/m
                print(i, s, "MAD %", f"{mad:.3f}")
    if source:
        raw(source, stars, records, ref)
    if metadata:
        fields(metadata, stars)
    print("OK:", len(records), "measurements. Max absolute BJD shift in seconds:", maxshift)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--source", type=Path, help="Original light-curve CSV folder")
    p.add_argument("--fields", type=Path, help="Source metadata folder with <id>.json")
    args = p.parse_args()
    check(args.source, args.fields)
