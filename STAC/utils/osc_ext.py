import pystac

# https://github.com/stac-extensions/osc/tree/v1.0.0
SCHEMA_URI_V1_0_0 = "https://stac-extensions.github.io/osc/v1.0.0/schema.json"

# v1.0.0 is required by https://eoresults.esa.int/prr_collection_specifications.html
# however, that same page requires some "osc:" fields that are explicitly
# forbidden by the same schema!
# v1.0.1 is our fork without `"additionalProperties": false`
SCHEMA_URI_V1_0_1 = "https://raw.githubusercontent.com/Assimila/stac-extension-osc/refs/tags/v1.0.1/json-schema/schema.json"


def downgrade_osc_schema(collection: pystac.Collection) -> pystac.Collection:
    """
    Replace the OSC v1.0.1 fork URI with the v1.0.0 URI.
    """
    extensions = collection.stac_extensions
    has_fork = SCHEMA_URI_V1_0_1 in extensions
    extensions[:] = [uri for uri in extensions if uri != SCHEMA_URI_V1_0_1]
    if has_fork and SCHEMA_URI_V1_0_0 not in extensions:
        extensions.append(SCHEMA_URI_V1_0_0)
    return collection
