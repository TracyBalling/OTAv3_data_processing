#!/bin/bash
# Trains a mober model on Tempus PanCan 2026 and one other data source, then projects that data source onto Tempus.
# Usage: scripts/run_mober_proj_Tempus.sh <data_source>
#   <data_source> is the name of its <data_source>_aligned.Rdata file in OTAv3_qn_ref/green or red, e.g. PRC26Q1_CDX
# Outputs, with <priv> = green|red (the subdirectory of OTAv3_qn_ref that holds the data source):
#   mober_v4/proj_Tempus/<priv>/<data_source>/              mober model (models/, metrics/)
#   mober_v4/proj_Tempus/<priv>/<data_source>/projection/   <data_source>_projected.h5ad
# Intermediate h5ad files are in mober_v4/proj_Tempus/inputs/<data_source>/.
# The model is trained with the default options, except --balanced_sources_ae and --balanced_sources_src_adv.
# Optional environment variables: MOBER_IMAGE (default mober-training:1.5), CONVERT_IMAGE (default combine_h5ad_ballit03)

set -euo pipefail

if [[ $# -ne 1 ]]; then echo "usage: $0 <data_source>" >&2; exit 1; fi
name=$1
BASEDIR=/LJ/CompBio2/work/ballit03/OTAv3_data
QNDIR=${BASEDIR}/OTAv3_qn_ref
PROJDIR=${BASEDIR}/mober_v4/proj_Tempus
MOBER_IMAGE=${MOBER_IMAGE:-artifactory.pfizer.com/oru-compbio-docker-prod/ballit03/mober-training:1.5}
CONVERT_IMAGE=${CONVERT_IMAGE:-combine_h5ad_ballit03}
TEMPUS_STEM=Tempus_PanCan_2026
TEMPUS_LABEL="Tempus PanCan 2026"
UIDGID="$(id -u):$(id -g)"

if [[ ${name} == ${TEMPUS_STEM} ]]; then echo "${name} is the reference, pick another data source" >&2; exit 1; fi
if [[ -f ${QNDIR}/green/${name}_aligned.Rdata ]]; then priv=green
elif [[ -f ${QNDIR}/red/${name}_aligned.Rdata ]]; then priv=red
else echo "no ${name}_aligned.Rdata in ${QNDIR}/green or ${QNDIR}/red" >&2; exit 1; fi

OUT=${PROJDIR}/${priv}/${name}
IN=${PROJDIR}/inputs/${name}
mkdir -p ${OUT}/projection ${IN}/pair/green ${IN}/pair/${priv} ${IN}/single/${priv}

# Symlinks with paths relative to the link, so they also resolve inside the container (OTAv3_data is mounted at /data)
link() { ln -sf "$(realpath -m --relative-to="$(dirname "$2")" "$1")" "$2"; }
link ${QNDIR}/green/${TEMPUS_STEM}_aligned.Rdata ${IN}/pair/green/${TEMPUS_STEM}_aligned.Rdata
link ${QNDIR}/${priv}/${name}_aligned.Rdata ${IN}/pair/${priv}/${name}_aligned.Rdata
link ${QNDIR}/${priv}/${name}_aligned.Rdata ${IN}/single/${priv}/${name}_aligned.Rdata

# combine_rdata_to_h5ad.py run from OTAv3_data (mounted at /data); arguments: expr_dir genes outfile (relative to OTAv3_data)
# mober reads the data sources from the data_source column, and the missing values are set to zero
convert() {
    docker run --rm --entrypoint "" --user ${UIDGID} -e HOME=/tmp -v ${BASEDIR}:/data -w /data ${CONVERT_IMAGE} \
        python3 scripts/combine_rdata_to_h5ad.py --expr_dir "$1" --genes "$2" --outfile "$3" \
        --source_column data_source --nan_to_zero
}
# Training uses the genes shared by Tempus and the data source
convert mober_v4/proj_Tempus/inputs/${name}/pair intersection mober_v4/proj_Tempus/inputs/${name}/train.h5ad
# Projection uses only the data source, which contains all the genes of the model
convert mober_v4/proj_Tempus/inputs/${name}/single union mober_v4/proj_Tempus/inputs/${name}/projection_input.h5ad

docker run --rm --user ${UIDGID} -e HOME=/tmp -v ${BASEDIR}:/data ${MOBER_IMAGE} \
    train --train_file /data/mober_v4/proj_Tempus/inputs/${name}/train.h5ad --output_dir /data/mober_v4/proj_Tempus/${priv}/${name} \
    --balanced_sources_ae --balanced_sources_src_adv

docker run --rm --user ${UIDGID} -e HOME=/tmp -v ${BASEDIR}:/data ${MOBER_IMAGE} \
    projection --model_dir /data/mober_v4/proj_Tempus/${priv}/${name}/models --onto "${TEMPUS_LABEL}" \
    --projection_file /data/mober_v4/proj_Tempus/inputs/${name}/projection_input.h5ad \
    --output_file /data/mober_v4/proj_Tempus/${priv}/${name}/projection/${name}_projected.h5ad

echo "model: ${OUT}" >&2
echo "projection: ${OUT}/projection/${name}_projected.h5ad" >&2
