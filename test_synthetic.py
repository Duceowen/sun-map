"""End-to-end test of build_map.py on made-up SDO images.

Renders a known Sun (spots and bright regions turning with differential
rotation) as SDO would have seen it each day for 28 days, laid out like
SDO's browse archive, runs build_map.py on it, and compares the map with
the truth. Writes testout/compare_<product>.png: truth above, map below.

  python test_synthetic.py
"""

import datetime as dt
import math
import os
import shutil
import subprocess
import sys

import numpy as np
from PIL import Image, ImageDraw

import build_map as bm

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "testdata")
OUT = os.path.join(HERE, "testout")
CACHE = os.path.join(HERE, "testcache")
NOW = dt.datetime(2026, 12, 13, 12, 0, tzinfo=dt.timezone.utc)
SIZE = 2048
WIDTH = 2048

rng = np.random.default_rng(7)
# Features at NOW: (lat, Stonyhurst lon, radius deg, strength)
FEATS = []
for _ in range(36):
    lat = rng.choice([-1, 1]) * rng.uniform(5, 35)
    FEATS.append((lat, rng.uniform(-180, 180), rng.uniform(1.5, 4.0), rng.uniform(0.5, 0.9)))
# A marker strip along the central meridian of the far side, to see the
# reconstruction is not shifted.
for la in range(-40, 41, 8):
    FEATS.append((la, 180.0 - 1e-3, 1.2, 0.8))


def truth(lat, lon_now, product):
    """Brightness relative to the quiet Sun at Stonyhurst lat/lon at NOW."""
    la = np.radians(lat)
    v = np.ones(lat.shape, np.float32)
    for fl, fo, r, s in FEATS:
        a, b = math.radians(fl), math.radians(fo)
        c = np.sin(la) * math.sin(a) + np.cos(la) * math.cos(a) * np.cos(np.radians(lon_now) - b)
        d = np.degrees(np.arccos(np.clip(c, -1, 1)))
        if product == "HMIIF":
            v *= 1 - s * np.exp(-(d / r) ** 2)
        else:
            v += 1.6 * s * np.exp(-(d / (2.5 * r)) ** 2)
    return v


def render(t, product):
    B0, dist = bm.sun_geometry(t)
    R = 959.63 / dist / (bm.PRODUCTS[product]["scale"] * 4096 / SIZE)
    cx, cy = (SIZE - 1) / 2 + 3.0, (SIZE - 1) / 2 - 2.0
    yy, xx = np.mgrid[0:SIZE, 0:SIZE].astype(np.float32)
    X = (xx - cx) / R
    Y = (cy - yy) / R
    r2 = X * X + Y * Y
    on = r2 < 1
    Z = np.sqrt(np.clip(1 - r2, 0, 1))
    b = math.radians(B0)
    lat = np.degrees(np.arcsin(np.clip(Y * math.cos(b) + Z * math.sin(b), -1, 1)))
    lon_t = np.degrees(np.arctan2(X, Z * math.cos(b) - Y * math.sin(b)))
    days = (NOW - t).total_seconds() / 86400
    lon_now = lon_t + bm.synodic_rate(lat) * days
    img = np.zeros((SIZE, SIZE), np.float32)
    v = truth(lat[on], lon_now[on], product)
    mu = Z[on]
    if product == "HMIIF":
        img[on] = 0.75 * v
    else:
        img[on] = 0.35 * v * (1 + 0.3 * (1 - mu))
        rr = np.sqrt(r2[~on])
        img[~on] = 0.45 * np.exp(-(rr - 1) / 0.06)
    img *= rng.uniform(0.9, 1.1)  # exposure varies from day to day
    g = np.clip(img * 255, 0, 255).astype(np.uint8)
    if product == "HMIIF":
        rgb = np.stack([g, g, g], -1)
    else:
        rgb = np.stack([g, (g * 0.8).astype(np.uint8), (g * 0.3).astype(np.uint8)], -1)
    im = Image.fromarray(rgb, "RGB")
    ImageDraw.Draw(im).text((20, SIZE - 40), f"SDO/AIA {product} {t:%Y-%m-%d %H:%M:%S}", fill=(255, 255, 255))
    return im


def main():
    for d in (SRC, OUT, CACHE):
        shutil.rmtree(d, ignore_errors=True)
    products = ["HMIIF", "0171"]
    for k in range(27, -1, -1):
        if k == 9:
            continue  # a missing day
        t = NOW - dt.timedelta(days=k)
        folder = os.path.join(SRC, t.strftime("%Y/%m/%d"))
        os.makedirs(folder, exist_ok=True)
        for p in products:
            render(t, p).save(os.path.join(folder, f"{t:%Y%m%d_%H%M%S}_{SIZE}_{p}.jpg"), quality=92)
    print("test images written", flush=True)
    state = os.path.join(HERE, "teststate")
    shutil.rmtree(state, ignore_errors=True)

    def build(when, label):
        import time
        t0 = time.time()
        r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "build_map.py"), "--source", SRC, "--cache", CACHE,
                            "--state", state, "--out", OUT, "--products", ",".join(products), "--width", str(WIDTH),
                            "--now", when.isoformat()], cwd=HERE, capture_output=True, text=True)
        print(f"--- {label}: {time.time() - t0:.1f} s")
        print("\n".join(l for l in r.stdout.splitlines() if "B0" not in l and "downloaded" not in l))
        if r.returncode:
            print(r.stderr)
            sys.exit("build failed")

    # First run (no saved map): the whole month, as of a day earlier. Then
    # a daily run, which should add only today's image.
    build(NOW - dt.timedelta(days=1), "first run")
    build(NOW, "daily run")
    H = WIDTH // 2
    lat = (90.0 - (np.arange(H) + 0.5) * 180.0 / H)[:, None] * np.ones((1, WIDTH))
    lon = (-180.0 + (np.arange(WIDTH) + 0.5) * 360.0 / WIDTH)[None, :] * np.ones((H, 1))
    ok = True
    for p in products:
        q = bm.PRODUCTS[p]["quiet"]
        m = np.asarray(Image.open(os.path.join(OUT, "maps", f"{p}.jpg")), np.float32) / q
        tr = truth(lat, lon, p)
        band = np.abs(lat) < 50
        res = {}
        for name, sel in (("front", band & (np.abs(lon) < 60)), ("limbs", band & (np.abs(lon) >= 60) & (np.abs(lon) < 110)),
                          ("back", band & (np.abs(lon) >= 110))):
            c = np.corrcoef(m[sel], tr[sel])[0, 1]
            res[name] = round(float(c), 3)
            ok &= c > 0.85
        # Shift check: where the far-side marker strip is darkest/brightest.
        strip = (np.abs(lat) < 40)
        prof = (m * strip).sum(0) / strip.sum(0)
        tp = (tr * strip).sum(0) / strip.sum(0)
        seg = np.abs(lon[0]) > 150
        f = lambda a: lon[0][seg][np.argmin(a[seg]) if p == "HMIIF" else np.argmax(a[seg])]
        print(f"{p}: correlation {res}; far-side marker at lon {f(prof):.1f} (truth {f(tp):.1f})")
        both = np.vstack([np.clip(tr * q, 0, 255), np.clip(m * q, 0, 255)]).astype(np.uint8)
        Image.fromarray(both, "L").resize((1024, 1024)).save(os.path.join(OUT, f"compare_{p}.png"))
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
