#!/usr/bin/env python
"""
make_endmember_pick_template.py — empty GeoPackage for ad-hoc substrate / NPV
pixel picks on the AOP mosaics (docs/unmixing_plan.md, "Stage 4f").

Layers:
  picks    Point, EPSG:32613, one feature per 1 m AOP pixel (placed anywhere in
           the pixel; the extract snaps to the pixel centre)
  labels   lookup: label -> unmixing class + description

A default QGIS style is stored in layer_styles, so QGIS opens `picks` with a
dropdown for label / basis / confidence / domain and defaults for year, date,
confidence and extent_m. Written with sqlite3 (no OGR needed); the CRS WKT comes
from gdalsrsinfo. label is not constrained in the database, so a new surface
type can be typed in (add it to `labels` too); the QGIS dropdown lists the set below.

  python code/python/make_endmember_pick_template.py
  python code/python/make_endmember_pick_template.py --out ~/picks_2026.gpkg
"""

from __future__ import annotations

import argparse
import sqlite3
import subprocess
import sys
from pathlib import Path
from xml.sax.saxutils import quoteattr

EPSG = 32613
DOMAINS = ("CRBU", "ALMO", "UPTA")
# label, unmixing class, description; names match drone_pixels_2025.csv labels
LABELS = [
    ("soil_light", "soil", "bright bare mineral soil"),
    ("soil_mid", "soil", "medium-toned bare soil"),
    ("soil_dark", "soil", "dark bare soil (organic, moist or shaded-tone)"),
    ("gravel_talus", "soil", "gravel, scree, talus"),
    ("rock_outcrop", "soil", "bedrock outcrop, boulders"),
    ("litter", "npv", "flat dead herbaceous litter / duff"),
    ("standing_dead", "npv", "standing dead or senesced herbaceous canopy"),
    ("wood", "npv", "downed wood, logs, bark, dead shrub stems"),
]
BASIS = [
    ("field", "known surface from field visit or plot record"),
    ("drone", "confirmed on drone imagery"),
    ("mosaic", "judged from the AOP mosaic only"),
    ("other", "other source; say what in note"),
]
CONFIDENCE = [(3, "certain"), (2, "likely"), (1, "unsure")]
FIELDS = [  # name, sqlite type, not null
    ("pick_id", "TEXT", False),       # optional; filled at extraction if blank
    ("domain", "TEXT", True),
    ("site", "TEXT", False),          # nearest site / area name: groups leave-one-site-out CV
    ("label", "TEXT", True),
    ("confidence", "INTEGER", True),
    ("basis", "TEXT", True),
    ("year", "INTEGER", True),        # AOP mosaic year the pick was made on
    ("extent_m", "INTEGER", True),    # width of uniform surface centred on the pick: 1, 3, 5 ...
    ("picker", "TEXT", False),
    ("pick_date", "DATE", False),
    ("note", "TEXT", False),
]
DEFAULTS = {"year": "2025", "confidence": "3", "extent_m": "1", "pick_date": "now()"}


def crs_wkt() -> str:
    return subprocess.run(["gdalsrsinfo", "-o", "wkt1", f"EPSG:{EPSG}"], check=True,
                          capture_output=True, text=True).stdout.strip()


def value_map(pairs) -> str:
    items = "".join(f'<Option type="Map"><Option name={quoteattr(f"{k} - {d}")} type="QString" '
                    f'value={quoteattr(str(k))}/></Option>' for k, d in pairs)
    return (f'<editWidget type="ValueMap"><config><Option type="Map">'
            f'<Option name="map" type="List">{items}</Option></Option></config></editWidget>')


def qml() -> str:
    widgets = {"label": value_map([(k, d) for k, _, d in LABELS]), "basis": value_map(BASIS),
               "confidence": value_map(CONFIDENCE), "domain": value_map([(d, d) for d in DOMAINS])}
    fields = "".join(f'<field name="{n}" configurationFlags="NoFlag">'
                     f'{widgets.get(n, "<editWidget type=\"TextEdit\"><config><Option/></config></editWidget>")}'
                     f"</field>" for n, _, _ in FIELDS)
    defaults = "".join(f'<default field="{n}" expression={quoteattr(e)} applyOnUpdate="0"/>'
                       for n, e in DEFAULTS.items())
    constraints = "".join(f'<constraint field="{n}" constraints="1" notnull_strength="1" '
                          f'unique_strength="0" exp_strength="0"/>' for n, _, nn in FIELDS if nn)
    return (f'<!DOCTYPE qgis PUBLIC \'http://mrcc.com/qgis.dtd\' \'SYSTEM\'>'
            f'<qgis version="3.34" styleCategories="Fields|Forms">'
            f"<fieldConfiguration>{fields}</fieldConfiguration>"
            f"<defaults>{defaults}</defaults><constraints>{constraints}</constraints></qgis>")


def build(out: Path) -> None:
    if out.exists():
        out.unlink()
    con = sqlite3.connect(out)
    c = con.cursor()
    c.execute("PRAGMA application_id = 1196444487")   # 'GPKG'
    c.execute("PRAGMA user_version = 10300")
    c.executescript("""
    CREATE TABLE gpkg_spatial_ref_sys (srs_name TEXT NOT NULL, srs_id INTEGER PRIMARY KEY,
      organization TEXT NOT NULL, organization_coordsys_id INTEGER NOT NULL,
      definition TEXT NOT NULL, description TEXT);
    CREATE TABLE gpkg_contents (table_name TEXT NOT NULL PRIMARY KEY, data_type TEXT NOT NULL,
      identifier TEXT UNIQUE, description TEXT DEFAULT '',
      last_change DATETIME NOT NULL DEFAULT (strftime('%Y-%m-%dT%H:%M:%fZ','now')),
      min_x DOUBLE, min_y DOUBLE, max_x DOUBLE, max_y DOUBLE, srs_id INTEGER,
      CONSTRAINT fk_gc_r_srs_id FOREIGN KEY (srs_id) REFERENCES gpkg_spatial_ref_sys(srs_id));
    CREATE TABLE gpkg_geometry_columns (table_name TEXT NOT NULL, column_name TEXT NOT NULL,
      geometry_type_name TEXT NOT NULL, srs_id INTEGER NOT NULL, z TINYINT NOT NULL,
      m TINYINT NOT NULL, CONSTRAINT pk_geom_cols PRIMARY KEY (table_name, column_name),
      CONSTRAINT fk_gc_tn FOREIGN KEY (table_name) REFERENCES gpkg_contents(table_name),
      CONSTRAINT fk_gc_srs FOREIGN KEY (srs_id) REFERENCES gpkg_spatial_ref_sys(srs_id));
    """)
    c.executemany("INSERT INTO gpkg_spatial_ref_sys VALUES (?,?,?,?,?,?)", [
        ("Undefined cartesian SRS", -1, "NONE", -1, "undefined", None),
        ("Undefined geographic SRS", 0, "NONE", 0, "undefined", None),
        ("WGS 84 geodetic", 4326, "EPSG", 4326,
         ('GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],'
          'PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],AUTHORITY["EPSG","4326"]]'), None),
        ("WGS 84 / UTM zone 13N", EPSG, "EPSG", EPSG, crs_wkt(), None)])

    cols = ", ".join(f"{n} {t}{' NOT NULL' if nn else ''}" for n, t, nn in FIELDS)
    checks = (f", CHECK (basis IN ({', '.join(repr(k) for k, _ in BASIS)}))"
              f", CHECK (confidence IN (1, 2, 3)), CHECK (extent_m >= 1)")
    c.execute(f"CREATE TABLE picks (fid INTEGER PRIMARY KEY AUTOINCREMENT NOT NULL, "
              f"geom POINT, {cols}{checks})")
    c.execute("INSERT INTO gpkg_contents (table_name, data_type, identifier, description, srs_id) "
              "VALUES ('picks', 'features', 'picks', 'ad-hoc substrate/NPV pixel picks', ?)", (EPSG,))
    c.execute("INSERT INTO gpkg_geometry_columns VALUES ('picks', 'geom', 'POINT', ?, 0, 0)", (EPSG,))

    c.execute("CREATE TABLE labels (fid INTEGER PRIMARY KEY AUTOINCREMENT NOT NULL, "
              "label TEXT NOT NULL UNIQUE, class TEXT NOT NULL, description TEXT)")
    c.executemany("INSERT INTO labels (label, class, description) VALUES (?,?,?)", LABELS)
    c.execute("INSERT INTO gpkg_contents (table_name, data_type, identifier, description) "
              "VALUES ('labels', 'attributes', 'labels', 'pick label lookup')")

    c.execute("""CREATE TABLE layer_styles (id INTEGER PRIMARY KEY AUTOINCREMENT,
      f_table_catalog TEXT(256), f_table_schema TEXT(256), f_table_name TEXT(256),
      f_geometry_column TEXT(256), styleName TEXT(30), styleQML TEXT, styleSLD TEXT,
      useAsDefault BOOLEAN, description TEXT, owner TEXT(30), ui TEXT(30),
      update_time DATETIME DEFAULT CURRENT_TIMESTAMP)""")
    c.execute("INSERT INTO layer_styles (f_table_catalog, f_table_schema, f_table_name, "
              "f_geometry_column, styleName, styleQML, styleSLD, useAsDefault, description) "
              "VALUES ('', '', 'picks', 'geom', 'picks_form', ?, '', 1, 'dropdowns and defaults')",
              (qml(),))
    c.execute("INSERT INTO gpkg_contents (table_name, data_type, identifier) "
              "VALUES ('layer_styles', 'attributes', 'layer_styles')")
    con.commit()
    con.close()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--out", type=Path, default=Path("data/small_reference/endmember_picks_template.gpkg"))
    a = ap.parse_args()
    build(a.out)
    print(f"Wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
