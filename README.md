# Molecular Grouping of NUT Carcinoma Within a Known Cancer Family
- Author: Sam Shenoi

## Folder Structure
- Please create the following folders within your project to help run this code
- cbiodata: contains the cBioPortal data
- matrix: contains the matrixes modified from cBioPortal
- multiresults: output folder for multidendrix
- multisets: Final output folder with cleaned version of multi-dendrix output

## Included Components
- Multidendrix submodule
- entropy.py: entropy analysis

## How To Run
- To run the multi-dendrix analysis use the following command
    `./script.sh`
    - Ensure that all of the folders listed above were created
- To run the entropy analysis run: `python3 entrop.py`
    - Ensure that you have downloaded a GEO dataset. The program currently only uses GEO datasets in RCC files
    