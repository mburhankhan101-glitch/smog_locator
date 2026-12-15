"""
The data for the webGIS portal (runs/districts/portal/): web files a MapLibre page reads straight from
GitHub Pages, with no server. Run it after burn_map.py in the weekly routine, with SMOG_AREA=districts:

    python portal_data.py

Writes, in EPSG:4326 (the browser reprojects to Web Mercator itself):

    fields_2025.pmtiles, fields_2026.pmtiles   burn scars as polygons, vector tiles for zoom 12-13 only
    cells_2025.geojson,  cells_2026.geojson    farmland burned per 1 km cell, cumulative per week
    fires_2025.geojson,  fires_2026.geojson    VIIRS fire points (persistent hot spots left out)
    tehsils.geojson                            reported tehsils with their season numbers
    summary.json                               totals and weekly series, for the side panel
    index.html                                 the page (portal.html with nothing filled in)

The field layer follows the rules agreed with Dr. Ahmad Ali Gul (December 2026): confident burns only
(`burned_on`, never `possible_on`), farmland only, no owner information, and no tiles below zoom 12, so
field shapes cannot be seen on a zoomed-out view; the page keeps it off by default and shows "this
analysis is yet to be verified in the field" whenever it is on.

A polygon is an area of touching pixels first seen burned in the same Sentinel-2 image, in the same tehsil
and with the same fire-point result. It is not a field: one field burned over two images is two polygons,
and two neighbouring fields burned on the same day are one. Hectares are measured here in UTM, before
tiling, because tiles cut polygons at their edges and Web Mercator inflates area by about 37% at 31.5 N.

PMTiles are written with GDAL's PMTiles driver (GDAL 3.8 or later), run through GDAL_CMD: by default
the OSGeo4W shell of QGIS, D:\\OSGeo4W.bat.
"""
import json
import os
import shutil
import subprocess
import sys
from datetime import date as Date, timedelta

import numpy as np
from pyproj import Transformer
from rasterio.features import shapes
from shapely.geometry import mapping, shape
from shapely.ops import transform

import burn_data
import burn_map
import burns
import districts
import rice
import season

OUT = os.path.join(burns.OUT, "portal")
TEMPLATE = "portal.html"
GDAL_CMD = os.environ.get("GDAL_CMD", r"D:\OSGeo4W.bat")
FIELD_ZOOMS = (12, 13)              # no field tiles below 12; MapLibre overzooms 13 for closer views
SIMPLIFY_DEG = 0.0008               # tehsil outlines, about 80 m
NO_FIRE, FIRE, NOT_COMPARED = 0, 1, 2
WGS84 = Transformer.from_crs(burn_data.CRS, "EPSG:4326", always_xy=True).transform


def season_day(day, year):
    """Days after 30 September: 1 = 1 October. The page turns it back into a date."""
    return (Date.fromisoformat(str(day)) - Date(year, 9, 30)).days


def fields(y, tehsil, keep, year, tmp):
    """Burn-scar polygons of one season as GeoJSON in UTM (GDAL reprojects while tiling). The value
    polygonized packs tehsil, image and fire-point result together, so each polygon has one of each."""
    b = y["burned_on"]
    m = keep & (b >= 0)
    fire = np.where(y["hit"], FIRE, np.where(y["compared"], NO_FIRE, NOT_COMPARED))
    value = np.zeros(b.shape, dtype="int32")
    value[m] = (tehsil[m].astype("int32") + 1) * 1000 + b[m].astype("int32") * 3 + fire[m]
    del fire
    sday = [season_day(d, year) for d in y["days"]]
    tr, _ = burn_data.grid()
    path = os.path.join(tmp, f"fields_{year}.geojson")
    n, ha = 0, 0.0
    with open(path, "w", encoding="utf-8") as f:
        f.write('{"type":"FeatureCollection","name":"fields",'
                '"crs":{"type":"name","properties":{"name":"urn:ogc:def:crs:EPSG::32643"}},"features":[\n')
        for geom, v in shapes(value, mask=m, transform=tr, connectivity=4):
            v = int(v)
            t, k, fp = v // 1000 - 1, (v % 1000) // 3, v % 3
            area = shape(geom).area / 10000
            props = {"d": sday[k], "w": burn_map.week_of(y["days"][k], year), "ha": round(area, 2), "f": fp, "t": t}
            f.write(("," if n else "") + json.dumps({"type": "Feature", "properties": props, "geometry": geom},
                                                    separators=(",", ":")) + "\n")
            n += 1
            ha += area
        f.write("]}\n")
    return path, n, ha


def pmtiles(src, dst):
    if os.path.exists(dst):
        os.remove(dst)
    subprocess.run([GDAL_CMD, "gdal", "vector", "convert", "--output-layer", "fields",
                    "--co", f"MINZOOM={FIELD_ZOOMS[0]}", "--co", f"MAXZOOM={FIELD_ZOOMS[1]}", "--co", "NAME=fields",
                    src, dst], check=True)


def cell_features(y, crop, weeks, year):
    """1 km cells with any burned farmland, with the cumulative hectares to the end of each week: w0, w1, ..."""
    tr, (rows, cols) = burn_data.grid()
    ncols = cols // burn_map.CELL_PX
    b = y["burned_on"]
    rr, cc = np.nonzero((b >= 0) & crop)
    cell = (rr // burn_map.CELL_PX) * ncols + cc // burn_map.CELL_PX
    week = np.array([burn_map.week_of(d, year) for d in y["days"]])[b[rr, cc]]
    pixels = np.zeros((rows // burn_map.CELL_PX * ncols, weeks), dtype=np.int64)
    np.add.at(pixels, (cell, week), 1)              # pixels counted exactly (burn_map.py rounds to 0.1 ha)
    size = burn_map.CELL_PX * burn_data.RES
    out = []
    for c in np.nonzero(pixels.sum(axis=1))[0]:
        ha = pixels[c] * burns.HA
        r, k = divmod(int(c), ncols)
        x0, y0 = tr.c + k * size, tr.f - r * size
        ring = [WGS84(x, yy) for x, yy in ((x0, y0), (x0 + size, y0), (x0 + size, y0 - size), (x0, y0 - size), (x0, y0))]
        cum = np.cumsum(ha)
        props = {"id": int(c), **{f"w{w}": round(float(cum[w]), 2) for w in range(weeks)}}
        out.append({"type": "Feature", "properties": props,
                    "geometry": {"type": "Polygon", "coordinates": [[[round(a, 5), round(b, 5)] for a, b in ring]]}})
    return out


def fire_features(y, year):
    f = y["fires"]
    f = f[(f.district >= 0) & (f.day <= y["days"][-1])]     # reported tehsils, up to the latest image
    out = []
    for r in f.itertuples():
        out.append({"type": "Feature",
                    "properties": {"d": season_day(r.day, year), "w": burn_map.week_of(r.day, year),
                                   "sat": r.satellite, "frp": round(float(r.frp), 1), "utc": r.time.strftime("%H:%M")},
                    "geometry": {"type": "Point", "coordinates": [round(r.lon, 5), round(r.lat, 5)]}})
    return out


def tehsil_features(table, names):
    src = json.load(open(os.path.join("data", "tehsils.geojson"), encoding="utf-8"))["features"]
    rows = {r["tehsil"]: r for r in table.to_dict("records")}
    out = []
    for f in src:
        name = f["properties"]["tehsil"]
        if name not in rows:
            continue
        r = rows[name]
        geom = shape(f["geometry"]).simplify(SIMPLIFY_DEG)
        props = {"name": name, "t": names.index(name), "district": r["district"], "inside": round(r["inside_share"], 3),
                 "farmland_ha": round(r["farmland_ha"])}
        for key in ("2026", "2025_same_date", "2025_season"):
            props[f"burned_{key}"] = round(r[f"burned_ha_{key}"])
            props[f"share_{key}"] = round(r[f"share_{key}"], 4)
            props[f"fires_{key}"] = int(r[f"fire_points_{key}"])
            miss = r[f"missed_{key}"]
            props[f"missed_{key}"] = None if miss != miss else round(miss, 3)
        geo = mapping(geom)
        geo = json.loads(json.dumps(geo), parse_float=lambda s: round(float(s), 5))
        out.append({"type": "Feature", "properties": props, "geometry": geo})
    return out


def write_json(name, obj):
    path = os.path.join(OUT, name)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, separators=(",", ":"))
    return os.path.getsize(path)


def main():
    if burn_data.AREA != "districts":
        sys.exit("set SMOG_AREA=districts first")
    os.makedirs(OUT, exist_ok=True)
    tmp = os.path.join(OUT, "_tmp")
    os.makedirs(tmp, exist_ok=True)

    tehsil, names = season.tehsils()
    info, _, _ = burn_map.outlines(names)
    crop = rice.worldcover() == rice.CROPLAND
    reported = [t for t, n in enumerate(names) if info[n]["inside"] >= burn_map.MIN_INSIDE]
    mask = np.isin(tehsil, reported)
    ys = {year: districts.one_season(year, np.where(mask, tehsil, -1)) for year in districts.SEASONS}
    latest = ys[2026]["days"][-1]
    table = burn_map.tehsil_rows(ys, tehsil, names, crop, info, latest)
    totals = burn_map.area_totals(ys, mask, crop, latest)
    weeks = {year: burn_map.week_of(y["days"][-1], year) + 1 for year, y in ys.items()}

    sizes = {}
    for year, y in ys.items():
        src, n, ha = fields(y, tehsil, mask & crop, year, tmp)
        pmtiles(src, os.path.join(OUT, f"fields_{year}.pmtiles"))
        sizes[f"fields_{year}.pmtiles"] = os.path.getsize(os.path.join(OUT, f"fields_{year}.pmtiles"))
        print(f"{year}: {n:,} field polygons, {ha:,.0f} ha", flush=True)
        cells = cell_features(y, crop & mask, weeks[year], year)
        sizes[f"cells_{year}.geojson"] = write_json(f"cells_{year}.geojson",
                                                    {"type": "FeatureCollection", "features": cells})
        print(f"{year}: {len(cells):,} cells, {sum(c['properties'][f'w{weeks[year] - 1}'] for c in cells):,.0f} ha", flush=True)
        fp = fire_features(y, year)
        sizes[f"fires_{year}.geojson"] = write_json(f"fires_{year}.geojson", {"type": "FeatureCollection", "features": fp})
        print(f"{year}: {len(fp):,} fire points", flush=True)
    shutil.rmtree(tmp)

    sizes["tehsils.geojson"] = write_json("tehsils.geojson",
                                          {"type": "FeatureCollection", "features": tehsil_features(table, names)})
    summary = {
        "updated": str(Date.today()), "latest_image": latest, "weeks": {str(k): v for k, v in weeks.items()},
        "field_minzoom": FIELD_ZOOMS[0], "totals": totals, "tehsil_names": names,
        "images": {str(year): [{"day": r["day"], "clear": round(r["valid_share"], 3)}
                               for r in y["table"].to_dict("records")] for year, y in ys.items()},
    }
    sizes["summary.json"] = write_json("summary.json", json.loads(json.dumps(summary, default=float)))
    shutil.copyfile(TEMPLATE, os.path.join(OUT, "index.html"))
    for name, size in sizes.items():
        print(f"{name:24s} {size / 1e6:6.2f} MB")


if __name__ == "__main__":
    main()
