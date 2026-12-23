#!/bin/bash
# Lists the mober jobs that train a model on Tempus PanCan 2026 and one other data source, then project that data
# source onto Tempus, as run_mober_proj_Tempus.sh does for one data source. Writes mober_proj_Tempus_jobs.sh in out_dir,
# with one job per line for each data source of OTAv3_qn_ref/green and red (except Tempus). Each job is a single line
# (its commands joined with &&), so the jobs can be run one per line. Jobs are independent of each other.
# Outputs are in mober_v4/proj_Tempus/<green|red>/<data_source>: the model (models/, metrics/) and projection/.
# The intermediate h5ad files are in /tmp/mober_V4/proj_Tempus/inputs/<data_source>, not in OTAv3_data.
# Data sources whose projection output already exists are not listed as jobs but written to
# mober_proj_Tempus_jobs_skipped.txt (one "<name><tab><reason>" per line).
#
# Usage: scripts/create_mober_proj_Tempus_jobs.sh [out_dir]    (default: the current directory)
# Optional environment variables: FORCE=1 list jobs whose output exists; MOBER_IMAGE, CONVERT_IMAGE (as for run_mober_proj_Tempus.sh)

BASEDIR=/LJ/CompBio2/work/ballit03/OTAv3_data
QNDIR=${BASEDIR}/OTAv3_qn_ref
PROJDIR=${BASEDIR}/mober_v4/proj_Tempus
INPUTS=/tmp/mober_v4/proj_Tempus/inputs
MOBER_IMAGE=${MOBER_IMAGE:-artifactory.pfizer.com/oru-compbio-docker-prod/ballit03/mober-training:1.5}
CONVERT_IMAGE=${CONVERT_IMAGE:-artifactory.pfizer.com/oru-compbio-docker-prod/ballit03/combine_h5ad_ballit03:1.0}
TEMPUS_STEM=Tempus_PanCan_2026
TEMPUS_LABEL="Tempus PanCan 2026"
OUT_DIR=${1:-.}
mkdir -p "${OUT_DIR}"
JOBS=${OUT_DIR}/mober_proj_Tempus_jobs.sh
SKIPPED=${OUT_DIR}/mober_proj_Tempus_jobs_skipped.txt
: > ${JOBS}; : > ${SKIPPED}

# Each container runs as the user creating the jobs, with the same absolute paths inside as on the host, so the
# symlinks to OTAv3_qn_ref and the intermediate files resolve in the container

# One job per data source: name is the file stem (<name>_aligned.Rdata), priv is green or red
job_line() {
    local name=$1 priv=$2
    local out=${PROJDIR}/${priv}/${name} in=${INPUTS}/${name}
    local convert="docker run --rm --entrypoint '' --user $(id -u):$(id -g) -e HOME=/tmp -w ${BASEDIR} -v ${BASEDIR}:${BASEDIR} -v ${INPUTS}:${INPUTS} ${CONVERT_IMAGE}"
    echo -n "mkdir -p ${out}/projection ${in}/pair/green ${in}/pair/${priv} ${in}/single/${priv}"
    echo -n " && ln -sf ${QNDIR}/green/${TEMPUS_STEM}_aligned.Rdata ${in}/pair/green/${TEMPUS_STEM}_aligned.Rdata"
    echo -n " && ln -sf ${QNDIR}/${priv}/${name}_aligned.Rdata ${in}/pair/${priv}/${name}_aligned.Rdata"
    echo -n " && ln -sf ${QNDIR}/${priv}/${name}_aligned.Rdata ${in}/single/${priv}/${name}_aligned.Rdata"
    echo -n " && ${convert} python3 scripts/combine_rdata_to_h5ad.py --expr_dir ${in}/pair --genes intersection --outfile ${in}/train.h5ad --source_column data_source --nan_to_zero"
    echo -n " && ${convert} python3 scripts/combine_rdata_to_h5ad.py --expr_dir ${in}/single --genes union --outfile ${in}/projection_input.h5ad --source_column data_source --nan_to_zero"
    echo -n " && docker run --rm --user $(id -u):$(id -g) -e HOME=/tmp -w ${BASEDIR} -v ${BASEDIR}:${BASEDIR} -v ${INPUTS}:${INPUTS} ${MOBER_IMAGE}"
    echo -n " train --train_file ${in}/train.h5ad --output_dir ${out} --balanced_sources_ae --balanced_sources_src_adv"
    echo -n " && docker run --rm --user $(id -u):$(id -g) -e HOME=/tmp -w ${BASEDIR} -v ${BASEDIR}:${BASEDIR} -v ${INPUTS}:${INPUTS} ${MOBER_IMAGE}"
    echo -n " projection --model_dir ${out}/models --onto \"${TEMPUS_LABEL}\" --projection_file ${in}/projection_input.h5ad --output_file ${out}/projection/${name}_projected.h5ad"
    echo
}

for f in ${QNDIR}/green/*_aligned.Rdata ${QNDIR}/red/*_aligned.Rdata; do
    priv=$(basename $(dirname ${f}))
    name=$(basename ${f} _aligned.Rdata)
    [[ "${name}" == "${TEMPUS_STEM}" ]] && continue
    if [[ -s ${PROJDIR}/${priv}/${name}/projection/${name}_projected.h5ad && "${FORCE}" != 1 ]]; then
        printf '%s\t%s\n' "${name}" "output exists: ${PROJDIR}/${priv}/${name}/projection/${name}_projected.h5ad" >> ${SKIPPED}
        continue
    fi
    job_line ${name} ${priv} >> ${JOBS}
done
echo "$(wc -l < ${JOBS}) jobs in ${JOBS}, $(wc -l < ${SKIPPED}) skipped (${SKIPPED})" >&2
