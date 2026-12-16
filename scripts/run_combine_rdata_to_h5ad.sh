#!/bin/bash
# Runs combine_rdata_to_h5ad.py in the celligner_ballit docker image.
# Combines the expression Rdata files in OTAv3_qn_ref with OTAv3_meta.tsv into one .h5ad file in OTAv3_data.
# Arguments are passed through to combine_rdata_to_h5ad.py (paths relative to OTAv3_data), e.g.
#   scripts/run_combine_rdata_to_h5ad.sh --genes intersection --outfile OTAv3_qn_ref_intersection.h5ad
# (--privacy green|red|both selects the subdirectories of OTAv3_qn_ref read.)
# Optional environment variables:  IMAGE=<docker image> (default combine_h5ad_ballit03)

BASEDIR=/LJ/CompBio2/work/ballit03/data/OTAv3_data
IMAGE=${IMAGE:-combine_h5ad_ballit03}

# The script runs from OTAv3_data (mounted at /data), so its default paths and output file are there
docker run --rm --entrypoint "" --user $(id -u):$(id -g) -e HOME=/tmp \
    -v ${BASEDIR}:/data -w /data \
    ${IMAGE} python3 scripts/combine_rdata_to_h5ad.py "$@"
