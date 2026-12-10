# LEON P4 STAC

In this directory we create a STAC catalogue for the LEON P4 output experimental dataset,
for inclusion in the ESA Project Results Repository (PRR).

PRR requires:

- A STAC collection according to [APEx Data Provider Guidelines](https://esa-apex.github.io/apex_documentation/interoperability/datahosting.html)
- Which must also pass [PRR Collections Specifications](https://eoresults.esa.int/prr_collection_specifications.html)
- And is validated by https://eoresults.esa.int/prr_collection_editor.html

For this pilot, the output dataset is small enough to be held locally,
so that we can build the STAC in a neighbouring directory.

```bash
$ tree
.
├── STAC
│   ├── catalog.json
│   └── <collection-1>
│       ├── collection.json
│       ├── thumbnail.png
│       └── items/
│           ├── <item-1>.json
│           └── ...
├── data
│   └── <output experimental dataset as provided by the project team>
├── descriptions
│   ├── <collection-1>.md
│   └── ...
├── thumbnails
│   ├── <collection-1>.png
│   └── ...
├── environment.yml
├── readme.md
└── stac-ify.py
```

# create conda environment

```bash
cd STAC
conda env create -f environment.yml
```

make sure to activate the environment

```bash
conda activate LEON-P4-STAC
```

update the environment

```bash
conda env update -f environment.yml
```

# publish to S3 bucket

in Creodias WAW3-2 region

```bash
s3cmd -c s3cfg.txt put -r ./data s3://LEON-P4/
s3cmd -c s3cfg.txt put -r ./STAC s3://LEON-P4/
```

## Check STAC browser

- https://browser.moregeo.it/external/s3.waw3-2.cloudferro.com/swift/v1/LEON-P4/STAC/catalog.json
