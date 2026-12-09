# Single-cell RNA-seq Data

Browse and download the data from the CellxGene portal: https://cellxgene.cziscience.com/e/6f9de485-58cd-4342-bfc4-b3d3dd223aa8.cxg/

The raw sequencing data is available at NIH BioProject: https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJNA1041570

# Spatial Transcriptomics Data

❤️ Since Nov 9, 2026, the spatial transcriptomics data is available at GEO, providing the 1) expression matrics, 2) H&E images, and 3) cell annotations. 

⚠️ We realized that the TIFF images in GEO are not H&E. We are actively uploading H&E. (See issue [#5](https://github.com/navinlabcode/tnbc-chemo/issues/5)). 

:star: In the meanwhile, we are more than happy to share **processed or intermediate results** as much as we can. We kindly ask any interested researchers to contact us by email. Please use `.edu` or `.org` email addresses to contact us. Please kindly provide your name, title, affiliation, and provide supervisor/mentor name, if applicable. 

## Xenium data

https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE348499

<kbd>img_HE_OME_alignment.tar.gz</kbd>: the alignment files for matching H&E images and Xenium data. ✏️ Caveat: these alignments were not the default outputs of Xenium and were manually generated using Xenium Explorer and do not necessarily represent 'ground truth' for benchmarking. 

## Visium

https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352711

## Visium HD data

https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352711

# Ecotypes

This dictionary `ecotype/cell_identity_to_ecotype.csv` saves the mapping between cell identities and ecotypes. Related to Fig. 5a. 

# Spatial Niches

The content matrix of spatial niches is provided at `spatial_niches/niche_content.csv`.  Related to Fig. 5d. 

