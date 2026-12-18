"""
Create a STAC catalogue for the LEON Pilot 4 output experimental dataset,
for inclusion in the ESA Project Results Repository (PRR).
"""

import datetime
import os
import shutil
import sys
from pathlib import Path
from urllib.parse import quote

import geopandas as gpd
import pystac
import utils
from pystac.layout import CustomLayoutStrategy

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = Path("/mnt/d/P4")
DATA_DIR = ROOT / "data"
PREDICTIONS_DIR = DATA_DIR / "predictions"
STAC_DIR = ROOT / "STAC"
DESCRIPTIONS_DIR = SCRIPT_DIR / "descriptions"
THUMBNAILS_DIR = SCRIPT_DIR / "thumbnails"
THUMBNAIL_NAME = "thumbnail.png"

CATALOG_ID = "leon-p4"
CATALOG_TITLE = "LEON Pilot 4 - Biodiversity Credits"
CATALOG_DESCRIPTION = (
    "Output experimental dataset of LEON Pilot 4: occurrence probabilities "
    "for grassland and farmland birds in the Netherlands for 2021."
)
KEYWORDS = [
    "birds",
    "occurrence",
    "grassland",
    "farmland",
    "Netherlands",
]

LICENSE = "CC-BY-NC-4.0"

OSC_PROJECT = "LEON"
OSC_PROJECT_DESCRIPTION = (DESCRIPTIONS_DIR / "LEON.md").read_text()
OSC_PROJECT_WEBSITE = "https://www.leon-naturefinance.org/"
OSC_INITIATIVE = "apex"
OSC_CONTRACT_NUMBER = "4000146275/24/I-NS"
OSC_MISSIONS = [
    "sentinel-1",  # TESSERA embeddings
    "sentinel-2",  # TESSERA embeddings
]

PROCESSING_DATETIME = datetime.datetime(2026, 11, 16, tzinfo=datetime.timezone.utc)
OBS_YEAR = 2021

SCIENTIFIC_PUBLICATIONS: list[utils.scientific_ext.Publication] = []

# Allowed themes in the PRR are
# `athmosphere`,`cryosphere`,`land`,`magntosphere-ionosphere`,`oceans`,`solid-earth`
THEMES: list[utils.themes_ext.ThemeObject] = [
    utils.themes_ext.ThemeObject(
        # scheme as instructed by https://github.com/stac-extensions/osc/tree/v1.0.0#themes
        scheme="https://github.com/stac-extensions/osc#theme",
        concepts=[
            utils.themes_ext.ThemeConcept(
                id="land",
            )
        ],
    )
]

# No CF standard name exists for occurrence probability.
# area_fraction is a dimensionless fraction of a reference (canonical unit 1).
OCCURRENCE_CF: list[utils.cf_ext.CFObject] = [
    utils.cf_ext.CFObject(
        name="area_fraction",
        unit="1",
    )
]

PROVIDERS: list[pystac.Provider] = [
    pystac.Provider(
        name="University of Oxford, Department of Biology",
        roles=[pystac.ProviderRole.PROCESSOR],
        url="https://www.biology.ox.ac.uk/",
    ),
]

type West = float
type South = float
type East = float
type North = float
type BBox = tuple[West, South, East, North]


def copy_collection_thumbnail(collection_id: str) -> None:
    """Copy a collection thumbnail from thumbnails/ into STAC/{collection_id}/"""
    src = THUMBNAILS_DIR / f"{collection_id}.png"
    out_path = STAC_DIR / collection_id / THUMBNAIL_NAME
    out_path.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, out_path)


def read_species_name_and_extent(path: Path) -> tuple[str, BBox, BBox, str]:
    """Read the species name and cell geometries.

    Every row must name the same species.

    Returns:
        Tuple of:
        - Species name
        - WGS84 bounding box
        - native CRS bounding box
        - native CRS code
    """
    gdf = gpd.read_parquet(path, columns=["species", "geometry"])
    names = sorted({str(name) for name in gdf["species"].dropna()})
    if gdf.empty or gdf["species"].isna().any() or len(names) != 1:
        print(
            f"{path.name} species column is not one name: {names}",
            file=sys.stderr,
        )
        raise SystemExit(1)
    if gdf.geometry.isna().any() or gdf.crs is None:
        print(f"{path.name} has missing geometries or no CRS", file=sys.stderr)
        raise SystemExit(1)
    west, south, east, north = (float(value) for value in gdf.total_bounds)
    native_bbox: BBox = (west, south, east, north)
    west, south, east, north = (
        float(value) for value in gdf.to_crs("EPSG:4326").total_bounds
    )
    wgs84_bbox: BBox = (west, south, east, north)
    return names[0], wgs84_bbox, native_bbox, gdf.crs.to_string()


def build_item(path: Path) -> pystac.Item:
    item_id = path.stem
    species, bbox, native_bbox, native_crs = read_species_name_and_extent(path)
    west, south, east, north = bbox
    geometry = {
        "type": "Polygon",
        "coordinates": [
            [
                [west, south],
                [east, south],
                [east, north],
                [west, north],
                [west, south],
            ]
        ],
    }
    start = datetime.datetime(OBS_YEAR, 1, 1, tzinfo=datetime.timezone.utc)
    end = datetime.datetime(OBS_YEAR, 12, 31, 23, 59, 59, tzinfo=datetime.timezone.utc)
    relative = quote(path.relative_to(DATA_DIR).as_posix(), safe="/")

    item = pystac.Item(
        id=item_id,
        geometry=geometry,
        bbox=list(bbox),
        datetime=start,
        properties={
            # set species name as the item title
            "title": species,
        },
    )

    # set temporal infomation to a time range
    item.datetime = None
    item.common_metadata.start_datetime = start
    item.common_metadata.end_datetime = end

    item.ext.add("proj")
    item.ext.proj.code = native_crs
    item.ext.proj.bbox = list(native_bbox)

    asset = pystac.Asset(
        href=f"../../../data/{relative}",
        media_type=pystac.MediaType.VND_APACHE_PARQUET,
        roles=["data"],
    )
    item.add_asset("data", asset)

    # STAC-REC-05 - asset title
    asset.title = species

    # STAC-REC-05 - asset file:size, file:checksum
    asset.ext.add("file")
    asset.ext.file.size = path.stat().st_size  # units: bytes
    asset.ext.file.checksum = utils.checksum.sha256_multihash(path)

    return item


def build_collection() -> pystac.Collection:
    collection_id = "species-occurrence"
    collection = pystac.Collection(
        id=collection_id,
        title="Species occurrence",
        description=(DESCRIPTIONS_DIR / f"{collection_id}.md").read_text(),
        # extent will be updated later
        extent=pystac.Extent(
            spatial=pystac.SpatialExtent([[-180.0, -90.0, 180.0, 90.0]]),
            temporal=pystac.TemporalExtent([[None, None]]),
        ),
        license=LICENSE,
        keywords=KEYWORDS,
        providers=PROVIDERS,
    )

    # MUST contain at least one asset named `thumbnail` with `thumbnail` role
    copy_collection_thumbnail(collection_id)
    collection.add_asset(
        "thumbnail",
        pystac.Asset(
            href=f"./{THUMBNAIL_NAME}",
            media_type=pystac.MediaType.PNG,
            roles=["thumbnail"],
        ),
    )

    # REQUIRED A list of extension identifiers the Collection implements.
    # Must contain the following extensions: OSC, Scientific, Processing, Themes, CF
    collection.stac_extensions.append(utils.osc_ext.SCHEMA_URI_V1_0_1)
    collection.stac_extensions.append(utils.scientific_ext.SCHEMA_URI)
    collection.stac_extensions.append(utils.processing_ext.SCHEMA_URI)
    collection.stac_extensions.append(utils.themes_ext.SCHEMA_URI)
    collection.stac_extensions.append(utils.cf_ext.SCHEMA_URI)

    # OSC extension
    collection.extra_fields["osc:type"] = "product"  # I guess "product", not "project"
    collection.extra_fields["osc:status"] = "completed"
    collection.extra_fields["osc:project"] = OSC_PROJECT
    collection.extra_fields["osc:project_description"] = OSC_PROJECT_DESCRIPTION
    collection.extra_fields["osc:project_website"] = OSC_PROJECT_WEBSITE
    collection.extra_fields["osc:initiative"] = OSC_INITIATIVE
    collection.extra_fields["osc:contract-number"] = OSC_CONTRACT_NUMBER
    collection.extra_fields["osc:variables"] = ["Species occurrence"]
    collection.extra_fields["osc:missions"] = OSC_MISSIONS

    # Scientific extension
    collection.extra_fields["sci:publications"] = SCIENTIFIC_PUBLICATIONS

    # Processing extension
    # "processing:" fields are not recognised on a Collection
    # so put in Collection summaries as well.
    processing_datetime = PROCESSING_DATETIME.isoformat()
    collection.extra_fields["processing:datetime"] = processing_datetime
    collection.summaries.add("processing:datetime", [processing_datetime])
    # processing:version is optional

    # Themes extension
    collection.extra_fields["themes"] = THEMES

    # CF extension
    collection.extra_fields["cf:parameter"] = OCCURRENCE_CF
    # 🐛 cf extension v0.2.0 bug 🐛
    # json schema for collection summaries uses `oneOf`, not `anyOf`.
    # If it matches 2+ conditions it fails!
    # The workaround is to set "cf:parameter" on collection summaries as well.
    collection.summaries.add("cf:parameter", OCCURRENCE_CF)

    sources = sorted(PREDICTIONS_DIR.glob("species_*_predictions.parquet"))
    if not sources:
        print(f"No prediction files in {PREDICTIONS_DIR}", file=sys.stderr)
        raise SystemExit(1)
    for path in sources:
        print(f"processing {path.name}", flush=True)
        collection.add_item(build_item(path))

    collection.update_extent_from_items()
    return collection


def stac_item_href(item: pystac.Item, parent_dir: str) -> str:
    """Path for each Item JSON when normalizing the STAC tree.

    Puts every item under an `items/` subfolder next
    to `collection.json`, named `{item.id}.json`.
    """
    return os.path.join(parent_dir, "items", f"{item.id}.json")


def write_prr_collection(collection: pystac.Collection) -> None:
    """Downgrade the OSC extension from v1.0.1 to v1.0.0.

    Then write `collection.PRR.json` alongside `collection.json`.
    Does not mutate the collection passed in.
    """
    self_href = collection.get_self_href()
    if self_href is None:
        raise ValueError(f"{collection.id} has no self href")
    prr = collection.clone()
    utils.osc_ext.downgrade_osc_schema(prr)

    # The PRR does not preserve STAC hierarchy.
    # Ensure that we have project attribution in the keywords.
    if "LEON Pilot 4" not in prr.keywords:
        prr.keywords.append("LEON Pilot 4")

    prr.save_object(
        include_self_link=False,
        dest_href=str(Path(self_href).with_name("collection.PRR.json")),
    )


def main() -> None:
    # clean up everything in STAC_DIR
    STAC_DIR.mkdir(parents=True, exist_ok=True)
    for path in STAC_DIR.glob("*"):
        if path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink()

    # root catalogue
    root = pystac.Catalog(
        id=CATALOG_ID,
        title=CATALOG_TITLE,
        description=CATALOG_DESCRIPTION,
        catalog_type=pystac.CatalogType.SELF_CONTAINED,
    )
    collection = build_collection()
    root.add_child(collection)
    root.normalize_hrefs(
        str(STAC_DIR), strategy=CustomLayoutStrategy(item_func=stac_item_href)
    )
    root.validate_all()
    root.save()

    # Write a copy of each Collection that cites the OSC v1.0.0 schema.
    # That copy fails its own schema, which is what the PRR specification requires.
    for child in root.get_children():
        if isinstance(child, pystac.Collection):
            write_prr_collection(child)


if __name__ == "__main__":
    main()
