"""Build a 360-degree map of the Sun from NASA SDO images.

The side of the Sun that faces Earth comes from the newest SDO image. The far
side, which nothing photographs now, is built from the last 27 days of SDO
images: each was taken when that part of the Sun last faced Earth, and is
turned forward to now with the Sun's differential rotation.

Output (in --out):
  maps/<product>.jpg       equirectangular map, greyscale, 2:1
  maps/<product>_1024.jpg  small preview
  meta.json                map time, frame, levels and the images used
  index.html               preview page (copied from site/)

Map frame: Stonyhurst heliographic coordinates at the map time. Longitude 0
is the centre of the disc as seen from Earth, positive to the west (the
right of an SDO image, the way the Sun turns), -180 at the left edge of the
map. Latitude +90 is the top row. To place the map at a later time t, a
feature at Stonyhurst longitude L now was at L - w(lat) * (t - map time)
in the map, with w the synodic rate below (degrees per day).

Daily runs add only the newest image to running maps kept in --state (see
State below); without them, the last 27 days are stitched afresh.

Usage:
  python build_map.py --state state --cache archive --out site
  python build_map.py --source testdata --now 2026-12-13T12:00:00Z ...
"""

import argparse
import datetime as dt
import html.parser
import io
import json
import math
import os
import re
import shutil
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from PIL import Image, ImageFilter

SDO_BROWSE = "https://sdo.gsfc.nasa.gov/assets/img/browse/"
USER_AGENT = "sun-map-builder/1.0"
# Requests to SDO at once. It can take 10-20 s to answer each one.
WORKERS = 6

# Products: SDO browse code -> settings.
#   scale: arcsec per pixel of the full 4096 px image (AIA 0.6, HMI 0.504)
#   quiet: grey level (0-255) the quiet Sun is written at in the map; the
#          rest of the range is for brighter areas (and spots, below it).
PRODUCTS = {
    "HMIIF": {"label": "HMI intensitygram (visible light)", "scale": 0.504, "quiet": 170},
    "0304": {"label": "AIA 304 A", "scale": 0.6, "quiet": 90},
    "0171": {"label": "AIA 171 A", "scale": 0.6, "quiet": 90},
    "0131": {"label": "AIA 131 A", "scale": 0.6, "quiet": 60},
}

# Inside this fraction of the solar radius only: strips the limb and corona.
DISC_MASK = 0.992
# Live (front) image: used fully to this longitude from disc centre, eased
# out by the limb.
FRONT_FULL = 70.0
FRONT_END = 90.0
# Archive images: Gaussian weight in longitude from each image's own centre,
# so the map is built from the sharp, face-on middle of each day's image.
ARCHIVE_SIGMA = 12.0


def log(*a):
    print(*a, flush=True)


# ---------------------------------------------------------------- ephemeris


def synodic_rate(lat_deg):
    """Solar differential rotation as seen from Earth, degrees per day."""
    s2 = np.sin(np.radians(lat_deg)) ** 2
    return (14.713 - 2.396 * s2 - 1.787 * s2 * s2) - 0.9856


def sun_geometry(t):
    """B0 (degrees: heliographic latitude of the disc centre) and the Sun's
    distance (AU) at datetime t. Meeus, Astronomical Algorithms ch. 25/29."""
    jd = t.timestamp() / 86400.0 + 2440587.5
    T = (jd - 2451545.0) / 36525.0
    L0 = 280.46646 + 36000.76983 * T + 0.0003032 * T * T
    M = math.radians(357.52911 + 35999.05029 * T - 0.0001537 * T * T)
    e = 0.016708634 - 0.000042037 * T
    C = ((1.914602 - 0.004817 * T) * math.sin(M) + (0.019993 - 0.000101 * T) * math.sin(2 * M)
         + 0.000289 * math.sin(3 * M))
    theta = L0 + C
    nu = math.degrees(M) + C
    R = 1.000001018 * (1 - e * e) / (1 + e * math.cos(math.radians(nu)))
    omega = math.radians(125.04 - 1934.136 * T)
    lam = theta - 0.00569 - 0.00478 * math.sin(omega)
    K = 73.6667 + 1.3958333 * (jd - 2396758.0) / 36525.0
    B0 = math.degrees(math.asin(math.sin(math.radians(lam - K)) * math.sin(math.radians(7.25))))
    return B0, R


# ------------------------------------------------------------------ sources


class Listing(html.parser.HTMLParser):
    def __init__(self):
        super().__init__()
        self.names = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            for k, v in attrs:
                if k == "href" and v:
                    self.names.append(v)


NAME_RE = re.compile(r"^(\d{8})_(\d{6})_(\d+)_([A-Za-z0-9]+)\.jpg$")


def parse_name(name):
    m = NAME_RE.match(name)
    if not m:
        return None
    t = dt.datetime.strptime(m.group(1) + m.group(2), "%Y%m%d%H%M%S").replace(tzinfo=dt.timezone.utc)
    return t, int(m.group(3)), m.group(4)


class Source:
    """SDO's browse archive, or a local folder laid out the same way
    (YYYY/MM/DD/<files>), for tests."""

    def __init__(self, base, deadline=None):
        self.base = base
        self.local = not re.match(r"^https?://", base)
        self._lists = {}
        # Past this time (time.time()) nothing more is fetched: the maps are
        # built from what has arrived, and the next run picks up from there.
        self.deadline = deadline

    def late(self):
        return self.deadline is not None and time.time() > self.deadline

    def _get(self, url, tries=4):
        last = None
        for i in range(tries):
            if self.late():
                log(f"  out of time; not fetching {url}")
                return None
            try:
                req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
                with urllib.request.urlopen(req, timeout=60) as r:
                    return r.read()
            except urllib.error.HTTPError as err:
                if err.code == 404:
                    return None
                last = err
            except Exception as err:  # network hiccup: wait and retry
                last = err
            time.sleep(3 * (i + 1))
        log(f"  could not get {url}: {last}")
        return None

    def day(self, d):
        """File names for one UTC day, or [] when the day is missing."""
        if d in self._lists:
            return self._lists[d]
        rel = d.strftime("%Y/%m/%d/")
        names = []
        if self.local:
            path = os.path.join(self.base, rel)
            if os.path.isdir(path):
                names = sorted(os.listdir(path))
        else:
            body = self._get(self.base + rel)
            if body:
                p = Listing()
                p.feed(body.decode("utf-8", "replace"))
                names = sorted(set(n for n in p.names if NAME_RE.match(n)))
        self._lists[d] = names
        return names

    def prefetch(self, days):
        """Fetch several day listings at once (SDO can be slow to answer
        each request, so in parallel)."""
        todo = [d for d in days if d not in self._lists]
        if todo:
            with ThreadPoolExecutor(WORKERS) as ex:
                list(ex.map(self.day, todo))

    def fetch(self, name):
        t, _, _ = parse_name(name)
        rel = t.strftime("%Y/%m/%d/") + name
        if self.local:
            with open(os.path.join(self.base, rel), "rb") as f:
                return f.read()
        return self._get(self.base + rel)


# ------------------------------------------------------------------ archive


def pick(names, product, size, target, newest=False):
    """The frame of this product nearest the target time (or the newest)."""
    best = None
    for n in names:
        p = parse_name(n)
        if not p or p[1] != size or p[2] != product:
            continue
        key = -p[0].timestamp() if newest else abs((p[0] - target).total_seconds())
        if best is None or key < best[0]:
            best = (key, n)
    return best and best[1]


def valid_jpeg(data):
    try:
        im = Image.open(io.BytesIO(data))
        im.verify()
        return im.size[0] >= 256
    except Exception:
        return False


def gather(src, cache, product, size, now, days):
    """One frame per day for the last `days` days plus the newest frame,
    downloading only what the cache lacks. Returns [(time, path)], newest
    last."""
    folder = os.path.join(cache, product)
    os.makedirs(folder, exist_ok=True)
    have = {}
    for f in os.listdir(folder):
        p = parse_name(f)
        if p:
            have.setdefault(p[0].strftime("%Y%m%d"), []).append(f)
    today = now.date()
    # The day listings needed: those not already in the folder, plus today
    # and yesterday (for the newest image).
    need = [today - dt.timedelta(days=k) for k in range(days, -1, -1)]
    src.prefetch([d for d in need if not have.get(d.strftime("%Y%m%d"))] + [today, today - dt.timedelta(days=1)])
    names = []
    for d in need:
        key = d.strftime("%Y%m%d")
        noon = dt.datetime(d.year, d.month, d.day, 12, tzinfo=dt.timezone.utc)
        name = None
        if d == today:
            # Today: always the newest frame there is (yesterday's if today
            # has none yet), replacing any older one kept for today.
            name = pick(src.day(d), product, size, now, newest=True)
            if not name:
                name = pick(src.day(d - dt.timedelta(days=1)), product, size, now, newest=True)
            if name and name not in have.get(key, []) and name not in names:
                for old in have.get(key, []):
                    os.remove(os.path.join(folder, old))
                have[key] = []
        elif have.get(key):
            name = min(have[key], key=lambda f: abs((parse_name(f)[0] - noon).total_seconds()))
        else:
            name = pick(src.day(d), product, size, noon)
        if not name:
            log(f"  {product} {key}: no image; neighbouring days fill in")
            continue
        if parse_name(name)[0] <= now and name not in names:
            names.append(name)

    def download(name):
        path = os.path.join(folder, name)
        if os.path.exists(path):
            return path
        data = src.fetch(name)
        if not data or not valid_jpeg(data):
            log(f"  {product} {name}: download failed; skipped")
            return None
        with open(path, "wb") as f:
            f.write(data)
        log(f"  {product} {name}: downloaded ({len(data) // 1024} KB)")
        return path

    with ThreadPoolExecutor(WORKERS) as ex:
        paths = list(ex.map(download, names))
    frames = []
    for name, path in zip(names, paths):
        t = parse_name(name)[0]
        if path and not any(abs((t - u).total_seconds()) < 600 for u, _ in frames):
            frames.append((t, path))
    # Forget what has rotated out of the window.
    oldest = today - dt.timedelta(days=days + 2)
    for f in os.listdir(folder):
        p = parse_name(f)
        if p and p[0].date() < oldest:
            os.remove(os.path.join(folder, f))
    frames.sort()
    return frames


# ------------------------------------------------------------------ images


def bilinear(img, x, y):
    H, W = img.shape
    x = np.clip(x, 0, W - 1.001)
    y = np.clip(y, 0, H - 1.001)
    x0 = x.astype(np.int32)
    y0 = y.astype(np.int32)
    fx = x - x0
    fy = y - y0
    a = img[y0, x0]
    b = img[y0, x0 + 1]
    c = img[y0 + 1, x0]
    d = img[y0 + 1, x0 + 1]
    return (a * (1 - fx) + b * fx) * (1 - fy) + (c * (1 - fx) + d * fx) * fy


def smooth1d(a, n):
    """Box smoothing along the last axis, padded with the end values (zero
    padding would make a false edge at the end of a ray)."""
    k = np.ones(n, np.float32) / n
    h = n // 2
    p = np.pad(a, [(0, 0)] * (a.ndim - 1) + [(h, n - 1 - h)], mode="edge")
    return np.apply_along_axis(lambda r: np.convolve(r, k, mode="valid"), -1, p)


def fit_circle(x, y):
    A = np.stack([2 * x, 2 * y, np.ones_like(x)], 1)
    b = x * x + y * y
    (cx, cy, c), *_ = np.linalg.lstsq(A, b, rcond=None)
    return cx, cy, math.sqrt(max(c + cx * cx + cy * cy, 1.0))


def find_disc(L, expected_r):
    """The solar disc in an image: centre (x, y) and radius in pixels.

    Finds the limb as the steepest fall in brightness along 360 rays from
    the image centre, then fits a circle to those points, dropping strays
    (bright active regions, the corona). The radius predicted from the
    date and the instrument's plate scale is used when the measurement
    agrees with it, since the limb of the ultraviolet images is soft."""
    H, W = L.shape
    cx0, cy0 = (W - 1) / 2, (H - 1) / 2
    th = np.linspace(0, 2 * np.pi, 360, endpoint=False)

    def measure(r0, r1):
        r = np.arange(r0, r1, 0.5, dtype=np.float32)
        X = cx0 + r[None, :] * np.cos(th)[:, None]
        Y = cy0 + r[None, :] * np.sin(th)[:, None]
        P = smooth1d(bilinear(L, X, Y), 7)
        D = P[:, 8:] - P[:, :-8]
        re = r[np.argmin(D, axis=1) + 4]
        ex = cx0 + re * np.cos(th)
        ey = cy0 + re * np.sin(th)
        keep = np.ones(len(ex), bool)
        for _ in range(4):
            cx, cy, R = fit_circle(ex[keep], ey[keep])
            res = np.abs(np.hypot(ex - cx, ey - cy) - R)
            keep = res < 2.5 * np.median(res[keep]) + 1.0
        centred = math.hypot(cx - cx0, cy - cy0) < 0.02 * W
        return cx, cy, R, keep.mean() > 0.6 and centred

    # Near the predicted limb first: bright regions further in cannot be
    # mistaken for it. Then anywhere, in case the plate scale is off.
    lo, hi = 0.9 * expected_r, min(1.1 * expected_r, 0.499 * W)
    if lo < hi:
        cx, cy, R, good = measure(lo, hi)
        if good and abs(R / expected_r - 1) < 0.05:
            return cx, cy, expected_r, R, "measured centre, predicted radius"
    cx, cy, R, good = measure(0.25 * W, 0.499 * W)
    if good and 0.3 * W < R < 0.5 * W:
        return cx, cy, R, R, "measured (did not match the predicted radius)"
    return cx0, cy0, expected_r, R, "predicted (measurement failed)"


def prepare(path, product, t):
    """An image as brightness relative to the quiet Sun: limb darkening (or
    brightening) divided out, the median of the inner disc at 1.0, and
    nothing outside DISC_MASK of the radius."""
    im = Image.open(path).convert("RGB")
    L = np.asarray(im, np.float32) @ np.array([0.299, 0.587, 0.114], np.float32)
    H, W = L.shape
    B0, dist = sun_geometry(t)
    expected = 959.63 / dist / (PRODUCTS[product]["scale"] * 4096 / W)
    cx, cy, R, measured, how = find_disc(L, expected)
    log(f"    {os.path.basename(path)}: B0 {B0:+.2f}, disc ({cx:.1f}, {cy:.1f}) r {R:.1f} px "
        f"(measured {measured:.1f}, predicted {expected:.1f}; {how})")
    yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
    rr = np.hypot(xx - cx, yy - cy) / R
    inside = rr < DISC_MASK
    # Centre-to-limb profile: the median brightness in rings (so spots and
    # bright regions do not shift it), smoothed by fitting a quadratic in
    # mu, the usual form of limb darkening, so it leaves no rings.
    nb = 48
    ring = np.minimum((rr * nb).astype(np.int32), nb)
    sel = np.nonzero(inside.ravel())[0][:: 7]
    rv = ring.ravel()[sel]
    lv = L.ravel()[sel]
    order = np.argsort(rv, kind="stable")
    rv, lv = rv[order], lv[order]
    cuts = np.searchsorted(rv, np.arange(nb + 1))
    rc, med = [], []
    for i in range(nb):
        seg = lv[cuts[i]:cuts[i + 1]]
        if len(seg) > 50:
            rc.append((i + 0.5) / nb)
            med.append(np.median(seg))
    rc = np.array(rc)
    mu_c = np.sqrt(np.clip(1 - rc * rc, 0, 1))
    coef = np.polyfit(mu_c, np.array(med), 2)
    mu = np.sqrt(np.clip(1 - rr * rr, 0, 1))
    prof = np.maximum(np.polyval(coef, mu) / np.polyval(coef, 1.0), 0.05)
    flat = L / prof
    flat /= np.median(flat[rr < 0.8]) or 1.0
    flat[~inside] = np.nan
    return {"img": flat.astype(np.float32), "cx": cx, "cy": cy, "R": R, "B0": B0, "t": t}


def project(frame, lat, lon_i):
    """Where points at Stonyhurst lat/lon_i (at the image's own time) are in
    the image: mu (cosine of the angle from the disc centre) and the image
    brightness there (NaN where the image does not see them)."""
    lat, lon_i = np.broadcast_arrays(lat, lon_i)
    la = np.radians(lat)
    lo = np.radians(lon_i)
    b = math.radians(frame["B0"])
    cl = np.cos(la)
    X = cl * np.sin(lo)
    Y = np.sin(la) * math.cos(b) - cl * np.cos(lo) * math.sin(b)
    Z = np.sin(la) * math.sin(b) + cl * np.cos(lo) * math.cos(b)
    zmin = math.sqrt(1 - DISC_MASK ** 2)
    ok = Z > zmin
    val = np.full(lat.shape, np.nan, np.float32)
    val[ok] = bilinear(frame["img"], frame["cx"] + frame["R"] * X[ok], frame["cy"] - frame["R"] * Y[ok])
    return Z, val


def smoothstep(a, b, x):
    t = np.clip((x - a) / (b - a), 0, 1)
    return t * t * (3 - 2 * t)


def wrap180(x):
    return (x + 180.0) % 360.0 - 180.0


def days_between(a, b):
    return (b - a).total_seconds() / 86400.0


def grid(width):
    """Latitude (column vector) and longitude (row vector) of map pixels."""
    H = width // 2
    lat = (90.0 - (np.arange(H, dtype=np.float32) + 0.5) * 180.0 / H)[:, None]
    lon = (-180.0 + (np.arange(width, dtype=np.float32) + 0.5) * 360.0 / width)[None, :]
    return lat, lon


# ------------------------------------------------------------------- state
#
# The running map is kept in a frame that turns with the Sun: longitude L in
# it is Stonyhurst longitude L + w(lat) * (t - EPOCH) at time t. A feature
# stays put in this frame as the Sun turns, so the stored sums never need
# shifting (and never blur from being resampled day after day). Each image
# is projected into it once; each published map is resampled from it once.
#
# It holds the weighted sums of the images (num) and of their weights (den).
# Each day older data counts exp(-1/DECAY_DAYS) less, so the result is the
# same as stitching the whole month of images afresh with those weights.

EPOCH = dt.datetime(2026, 1, 1, tzinfo=dt.timezone.utc)
DECAY_DAYS = 7.0


class State:
    def __init__(self, width):
        self.width = width
        self.num = np.zeros((width // 2, width), np.float32)
        self.den = np.zeros((width // 2, width), np.float32)
        self.last = None  # time of the newest image added
        self.times = []  # times of the images added, newest last

    @staticmethod
    def load(path, width):
        if not os.path.exists(path):
            return None
        try:
            z = np.load(path)
            if int(z["width"]) != width:
                return None
            s = State(width)
            s.num = z["num"].astype(np.float32)
            s.den = z["den"].astype(np.float32)
            s.times = [dt.datetime.fromtimestamp(float(x), dt.timezone.utc) for x in z["times"]]
            s.last = s.times[-1] if s.times else None
            return s
        except Exception as err:
            log(f"  saved state unreadable ({err}); starting afresh")
            return None

    def save(self, path):
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        tmp = path + ".tmp.npz"
        np.savez_compressed(tmp, width=self.width, num=self.num.astype(np.float16), den=self.den.astype(np.float16),
                            times=np.array([t.timestamp() for t in self.times[-120:]]))
        os.replace(tmp, path)

    def add(self, frame):
        """Fade what is stored by the time since the last image, then add
        this image, counting most at its own disc centre."""
        t = frame["t"]
        if self.last is not None:
            if t <= self.last:
                return False
            decay = math.exp(-days_between(self.last, t) / DECAY_DAYS)
            self.num *= decay
            self.den *= decay
            # float16 storage: drop weights too small to matter.
            self.den[self.den < 1e-6] = 0
            self.num[self.den == 0] = 0
        lat, lam = grid(self.width)
        lon_i = wrap180(lam + synodic_rate(lat) * days_between(EPOCH, t))
        Z, val = project(frame, lat, lon_i)
        ok = np.isfinite(val)
        zmin = math.sqrt(1 - DISC_MASK ** 2)
        # Sharp middle of the image first; the rest only fills gaps.
        w = np.exp(-(lon_i / ARCHIVE_SIGMA) ** 2) + 1e-3 * np.exp(-(lon_i / 40.0) ** 2)
        w = np.where(ok, w * smoothstep(zmin, 0.3, Z), 0).astype(np.float32)
        self.num += w * np.nan_to_num(val)
        self.den += w
        self.last = t
        self.times.append(t)
        return True

    def render(self, now):
        """The stored map turned to Stonyhurst coordinates at `now`; where
        nothing has seen the Sun (the poles, long gaps), the quiet Sun."""
        eps = 1e-4
        ratio = (self.num + eps) / (self.den + eps)
        lat, lon = grid(self.width)
        lam = wrap180(lon - synodic_rate(lat) * days_between(EPOCH, now))
        W = self.width
        x = (lam + 180.0) / 360.0 * W - 0.5
        x0 = np.floor(x).astype(np.int64)
        f = (x - x0).astype(np.float32)
        rows = np.arange(W // 2)[:, None]
        a = ratio[rows, x0 % W]
        b = ratio[rows, (x0 + 1) % W]
        return a * (1 - f) + b * f


def front_blend(arr, frame, width, now):
    """The newest image over the front: fully to FRONT_FULL degrees from the
    disc centre, eased out by FRONT_END."""
    lat, lon = grid(width)
    lon_i = wrap180(lon - synodic_rate(lat) * days_between(frame["t"], now))
    Z, val = project(frame, lat, lon_i)
    ok = np.isfinite(val)
    zmin = math.sqrt(1 - DISC_MASK ** 2)
    a = np.abs(lon_i)
    wf = np.where(a <= FRONT_FULL, 1.0, 0.5 * (1 + np.cos(np.pi * np.clip((a - FRONT_FULL) / (FRONT_END - FRONT_FULL), 0, 1))))
    wf = np.where(ok, wf * smoothstep(zmin, 0.2, Z), 0).astype(np.float32)
    return wf * np.nan_to_num(val) + (1 - wf) * arr


def write_map(arr, product, out):
    q = PRODUCTS[product]["quiet"]
    g = np.clip(arr * q, 0, 255).astype(np.uint8)
    im = Image.fromarray(g, "L").filter(ImageFilter.UnsharpMask(radius=1.6, percent=45, threshold=1))
    os.makedirs(os.path.join(out, "maps"), exist_ok=True)
    im.save(os.path.join(out, "maps", f"{product}.jpg"), quality=90, optimize=True)
    im.resize((1024, 512), Image.LANCZOS).save(os.path.join(out, "maps", f"{product}_1024.jpg"), quality=85)


# --------------------------------------------------------------------- main


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default=SDO_BROWSE, help="SDO browse URL, or a local folder for tests")
    ap.add_argument("--state", default="state", help="folder kept between runs: the running maps")
    ap.add_argument("--cache", default="archive", help="where downloaded images go")
    ap.add_argument("--out", default="site", help="folder to publish")
    ap.add_argument("--products", default=",".join(PRODUCTS))
    ap.add_argument("--days", type=int, default=27, help="history to stitch when starting afresh")
    ap.add_argument("--image-size", type=int, default=2048, help="SDO image size to use")
    ap.add_argument("--width", type=int, default=4096, help="map width (height is half)")
    ap.add_argument("--now", help="ISO time to build for (default: now)")
    ap.add_argument("--budget", type=float, default=30, help="minutes for downloading before building with what arrived")
    a = ap.parse_args()

    now = dt.datetime.now(dt.timezone.utc)
    if a.now:
        now = dt.datetime.fromisoformat(a.now.replace("Z", "+00:00"))
    src = Source(a.source, deadline=time.time() + a.budget * 60)
    os.makedirs(a.out, exist_ok=True)
    t_start = time.time()
    meta_path = os.path.join(a.out, "meta.json")
    meta = {
        "version": 1,
        "frame": "Stonyhurst heliographic at 'time'; longitude -180 (left) to 180, positive west; latitude 90 at the top",
        "rotation": "deg/day = 14.713 - 2.396 sin^2(lat) - 1.787 sin^4(lat) - 0.9856",
        "credit": "Courtesy of NASA/SDO and the AIA and HMI science teams",
        "products": {},
    }
    built_times = []
    for product in a.products.split(","):
        t0 = time.time()
        log(f"{product}: {PRODUCTS[product]['label']}")
        state_path = os.path.join(a.state, f"{product}.npz")
        state = State.load(state_path, a.width)
        # Daily: only what is new since the last run (normally just today's
        # newest image). First run, or the state was lost: the whole month.
        if state is not None and state.last is not None and days_between(state.last, now) < a.days:
            days = max(0, math.ceil(days_between(state.last, now) - 0.5))
            log(f"  updating the saved map (newest image {state.last:%Y-%m-%d %H:%M} UTC)")
        else:
            state = State(a.width)
            days = a.days
            log(f"  no saved map: stitching the last {days} days")
        frames = gather(src, a.cache, product, a.image_size, now, days)
        newest = None
        added = 0
        for t, path in frames:
            if state.last is not None and t <= state.last:
                continue
            f = prepare(path, product, t)
            if state.add(f):
                added += 1
            newest = f
        if state.last is None or len([t for t in state.times if days_between(t, now) < a.days + 1]) < 3:
            log(f"  too few images; {product} not built")
            continue
        if newest is None:
            # Nothing new since last time: rebuild the front from the newest
            # image we have, if it is still in the download folder.
            last = os.path.join(a.cache, product, state.last.strftime("%Y%m%d_%H%M%S") + f"_{a.image_size}_{product}.jpg")
            if os.path.exists(last):
                newest = prepare(last, product, state.last)
        t_map = state.last
        arr = state.render(t_map)
        if newest is not None:
            arr = front_blend(arr, newest, a.width, t_map)
        write_map(arr, product, a.out)
        del arr, newest
        state.save(state_path)
        recent = [t for t in state.times if days_between(t, t_map) < a.days + 1]
        built_times.append(t_map)
        meta["products"][product] = {
            "file": f"maps/{product}.jpg",
            "preview": f"maps/{product}_1024.jpg",
            "time": t_map.strftime("%Y-%m-%dT%H:%M:%SZ"),
            "quiet": round(PRODUCTS[product]["quiet"] / 255, 4),
            "images": len(recent),
            "oldest": recent[0].strftime("%Y-%m-%dT%H:%M:%SZ"),
            "label": PRODUCTS[product]["label"],
        }
        log(f"  added {added} image(s); map time {t_map:%Y-%m-%d %H:%M} UTC; {time.time() - t0:.1f} s")
        del state
    if not meta["products"]:
        log("nothing built")
        return 1
    meta["time"] = max(built_times).strftime("%Y-%m-%dT%H:%M:%SZ")
    meta["built"] = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    with open(meta_path, "w") as f:
        json.dump(meta, f, indent=1)
    page = os.path.join(os.path.dirname(os.path.abspath(__file__)), "site", "index.html")
    if os.path.exists(page) and os.path.abspath(a.out) != os.path.dirname(page):
        shutil.copy(page, os.path.join(a.out, "index.html"))
    log(f"done in {time.time() - t_start:.1f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
