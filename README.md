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

`build_map.py` keeps a running map for each wavelength in `state/`. It is stored in a frame that turns
with the Sun's differential rotation, so features stay put in it and the stored map never has to be
shifted or resampled from one day to the next (which would blur it a little more each day).

Each run, for each wavelength:

1. **Daily:** downloads only the newest 2048 px SDO image (more if runs were missed).
   **First run, or the saved maps are gone:** one image a day for the last 27 days; a missing day is filled
   by its neighbours.
2. Finds the disc in each image (centre and radius, checked against the size predicted for the date),
   keeps only what is inside 0.992 of the radius, divides out the centre-to-limb darkening, and scales the
   quiet Sun to 1.
3. Fades the running map by the time since its last image (older data counts e^(−days/7) as much), then
   projects the new image into it, allowing for the tilt of the Sun's axis toward Earth (B0) that day. Each
   image counts most at its own disc centre (Gaussian, σ = 12° of longitude), so the map is built from the
   sharp, face-on middle of each day's image.
4. Turns the running map to the newest image's time, puts that image over the front (fully to 70° from the
   disc centre, eased out by 90°), and writes the published map.

A daily run takes a few seconds of processing; the first run a few minutes.

`.github/workflows/build.yml` runs it every day, keeps `state/` in the Actions cache, and publishes `site/`
to GitHub Pages, which switches to the new files all at once when the deploy finishes.

## Running it yourself

```
pip install -r requirements.txt
python build_map.py --state state --cache archive --out site
python test_synthetic.py   # end-to-end test on made-up images, no downloads
```

## Credit

Images courtesy of NASA/SDO and the AIA and HMI science teams. SDO data is free to use; please keep the
credit.
