# Sun map

A 360° map of the Sun, rebuilt every day from NASA SDO images and published on GitHub Pages, for the
[Real-Time Earth](https://steamcommunity.com/sharedfiles/filedetails/?id=3856432234) wallpaper.

Nothing photographs the far side of the Sun today. But the Sun turns once in about 27 days as we see it, so
every part of it faced Earth at some point in the last 27 days. This job keeps one SDO image a day for that
long, turns each forward to now with the Sun's differential rotation, and stitches them together, using the
sharp middle of each day's image. The newest image covers the side facing Earth.

## Output

Published at `https://duceowen.github.io/sun-map/`:

| File | What |
| --- | --- |
| `maps/HMIIF.jpg` | visible light (HMI intensitygram, flattened): sunspots |
| `maps/0304.jpg` | AIA 304 Å: chromosphere |
| `maps/0171.jpg` | AIA 171 Å: corona, loops |
| `maps/0131.jpg` | AIA 131 Å: flaring plasma |
| `maps/*_1024.jpg` | small previews |
| `meta.json` | time of each map, its quiet-Sun level and the images used |

Each map is 4096 × 2048, greyscale, equirectangular, in Stonyhurst coordinates at the map's time:
longitude −180° (left) to 180°, positive to the west, 0° facing Earth; latitude +90° at the top. A pixel's
value divided by the product's `quiet` level (in `meta.json`) is its brightness relative to the quiet Sun.

To show a map at a later time, turn it with the synodic rate used to build it, in degrees per day:

```
14.713 − 2.396 sin²(lat) − 1.787 sin⁴(lat) − 0.9856
```

The far side is real but old: up to about two weeks for the point directly behind the Sun. Sunspots change
slowly enough for that; the ultraviolet views change within hours to days.

## How it works

`build_map.py`, for each wavelength:

1. Lists SDO's browse archive and keeps one 2048 px image a day for the last 27 days, plus the newest
   image. Days already in the cache are never downloaded again; a missing day is filled by its neighbours.
2. Finds the disc in each image (centre and radius, checked against the size predicted for the date),
   keeps only what is inside 0.992 of the radius, divides out the centre-to-limb darkening, and scales the
   quiet Sun to 1.
3. Projects each image onto the map, allowing for the tilt of the Sun's axis toward Earth (B0) that day,
   with each day turned forward by the differential rotation since it was taken. Each image counts most at
   its own centre (Gaussian, σ = 12° of longitude) and more if it is recent.
4. Puts the newest image over the front, fully to 70° from the disc centre and eased out by 90°.

`.github/workflows/build.yml` runs it every day, keeps the image archive in the Actions cache, and
publishes `site/` to GitHub Pages.

## Running it yourself

```
pip install -r requirements.txt
python build_map.py --cache archive --out site
python test_synthetic.py   # end-to-end test on made-up images, no downloads
```

## Credit

Images courtesy of NASA/SDO and the AIA and HMI science teams. SDO data is free to use; please keep the
credit.
