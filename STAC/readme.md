# LEON P4 STAC

In this directory we create a STAC catalogue for the LEON P4 output experimental dataset,
for inclusion in the ESA Project Results Repository (PRR).

PRR requires:

- A STAC collection according to [APEx Data Provider Guidelines](https://esa-apex.github.io/apex_documentation/interoperability/datahosting.html)
- Which must also pass [PRR Collections Specifications](https://eoresults.esa.int/prr_collection_specifications.html)
- And is validated by https://eoresults.esa.int/prr_collection_editor.html

The output experimental dataset and the generated catalogue live on `/mnt/d/P4`.
Here we assume that you have a directory structure like this:

```bash
$ tree -L 2 /mnt/d/P4/
/mnt/d/P4/
├── D2.5_Output_Experimental_Dataset-V2.1-P4_data
│   ├── NL_grasslands_agri.png
│   ├── README.md
│   ├── desktop.ini
│   ├── eea_grids_filtered_nl.gpkg
│   ├── metrics
│   │   └── ...
│   ├── models
│   │   └── ...
│   ├── predictions
│   │   └── ...
│   └── summary
│       └── ...
├── data
│   └── <cloud optimised data products>
└── STAC
    ├── catalog.json
    └── <collection-1>
        ├── collection.json
        ├── thumbnail.png
        └── items/
            ├── <item-1>.json
            └── ...
```

1. Create the directory structure above
2. Create and activate the conda environment
3. run `geo-ify.py` to create the cloud optimised data products
4. run `stac-ify.py` to create the STAC catalogue
5. push data/ and STAC/ to the S3 bucket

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
s3cmd -c s3cfg.txt put -r /mnt/d/P4/data s3://LEON-P4/
s3cmd -c s3cfg.txt put -r /mnt/d/P4/STAC s3://LEON-P4/
```

## Check STAC browser

- https://browser.moregeo.it/external/s3.waw3-2.cloudferro.com/swift/v1/LEON-P4/STAC/catalog.json
