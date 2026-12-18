#!/bin/bash
# Lists the docker jobs run by submit_Cellixv11_ref_Tempus_all.sh, one file per step in out_dir:
#   cellixv11_ref_Tempus_jobs_step1.sh  DMC26Q3 cell line -> Tempus (prep, Cellix, removal of the combined_qn Rdata input,
#                                       post_cellixv11_process.R)
#   cellixv11_ref_Tempus_jobs_step3.sh  every other data source (and TCGA + GTEX together) -> reference [Tempus + the
#                                       corrected DMC26Q3 cell line of Step 1], both labeled Tempus
#                                       (prep, Cellix, removal of the combined_qn Rdata input, post_cellixv11_process.R)
# Each Step 1 or 3 job gives its Cellix outputs to the user (a docker chown, since Cellix writes them as root).
# The last command of a Step 1 or 3 job runs post_cellixv11_process.R (with the R of the host, the cellix image has
# no data.table) to write <prefix>_corrected.Rdata next to the <prefix>.corrected.csv.
# Each job is a single line (its commands joined with &&) and the files have no comments or empty lines, so the jobs
# can be run one per line. Jobs within a step are independent; Step 3 needs the output of Step 1.
# Data sources (and steps) whose output already exists are not listed as jobs but written to
# cellixv11_ref_Tempus_jobs_skipped.txt (one "<name><tab><reason>" per line).
# Unlike the submit script, the jobs do not append to cellixv11_run_options.tsv or log to cellixv11/proj_Tempus/logs.
# Instead cellixv11_ref_Tempus_jobs_table.tsv lists the inputs, outputs and options of each Cellix run (Step 1 and 3 job)
# with the columns of the submit script's cellixv11_run_options.tsv, except the sample and gene counts and the status,
# which are only known after a run (they are in <prefix>.input_info.tsv in inputs/<green|red>).
#
# Usage: scripts/create_cellixv11_ref_Tempus_jobs.sh [out_dir]    (default: the current directory)
# Optional environment variables as for the submit script:  FORCE=1 list jobs whose output exists;
# KEEP_INPUTS=1 do not remove the combined_qn Rdata inputs;  ONLY="sourceA,sourceB" list only those Step 3 data sources.

BASEDIR=/LJ/CompBio2/work/ballit03/data/OTAv3_data
QNDIR=${BASEDIR}/OTAv3_qn_ref
WORKDIR=${BASEDIR}/cellixv11/proj_Tempus
META_FILE=${BASEDIR}/OTAv3_metadata/summary_files/OTAv3_meta.tsv
IMAGE=artifactory.pfizer.com/oru-compbio-docker-prod/wenj18/cellix:20260831-v11
TISSUE_COL=Tissue_Origin
REF_FILES=green/Tempus_PanCan_2026_aligned.Rdata
DMC_FILE=green/DMC26Q3_cell_line_aligned.Rdata
DMC_NAME="DMC26Q3 cell line"
DMC_OUT=output/green/DMC26Q3_cell_line.corrected.csv
DMC_RDATA=output/green/DMC26Q3_cell_line_corrected.Rdata
POST_RSCRIPT=/tools/apps/CompBio/R/rh8/R-4.2.1/bin/Rscript
# The work directories must exist and be owned by the user: docker creates a missing bind mount source as root
mkdir -p ${WORKDIR}/inputs/green ${WORKDIR}/inputs/red ${WORKDIR}/output/green ${WORKDIR}/output/red

# The Sample_ID (one per line) of the TCGA tumor samples of OTAv3_meta.tsv, the subset of the TCGA + GTEX target used by
# Cellix --mnn_subset; written here once, not by the job
MNN_SUBSET=inputs/green/TCGA_Tumor.csv
awk -F '\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next} $c["Data_Source"] == "TCGA" && $c["Tumor_Normal"] == "Tumor" {print $c["Sample_ID"]}' \
    ${META_FILE} > ${WORKDIR}/${MNN_SUBSET}
[[ -s ${WORKDIR}/${MNN_SUBSET} ]] || { echo "no TCGA tumor samples in ${META_FILE}" >&2; exit 1; }
OUT_DIR=${1:-.}
mkdir -p "${OUT_DIR}"
STEP1=${OUT_DIR}/cellixv11_ref_Tempus_jobs_step1.sh
STEP3=${OUT_DIR}/cellixv11_ref_Tempus_jobs_step3.sh
SKIPPED=${OUT_DIR}/cellixv11_ref_Tempus_jobs_skipped.txt
TABLE=${OUT_DIR}/cellixv11_ref_Tempus_jobs_table.tsv
: > ${STEP1}; : > ${STEP3}; : > ${SKIPPED}
printf "step\tinput_file\tref_cohort\ttarget_cohort\ttissue_col\trdata\tannotation\tmnn_subset\toutdir\tprefix\toutput_file\n" > ${TABLE}

# Same docker invocation as prep in submit_Cellixv11_ref_Tempus_all.sh, for listing the data sources
prep_docker() {
    docker run --rm --entrypoint "" --user $(id -u):$(id -g) \
        -v ${BASEDIR}:/data:ro -v ${WORKDIR}:/work \
        ${IMAGE} Rscript /data/scripts/prep_cellixv11_input.R data_dir=/data/OTAv3_qn_ref meta_file=/data/OTAv3_metadata/summary_files/OTAv3_meta.tsv "$@"
}

# The prep docker command for the given key=value arguments (%q quotes each argument so the line can be run as is)
prep_cmd() {
    echo -n "docker run --rm --entrypoint '' --user $(id -u):$(id -g) -v ${BASEDIR}:/data:ro -v ${WORKDIR}:/work ${IMAGE} "
    printf '%q ' Rscript /data/scripts/prep_cellixv11_input.R data_dir=/data/OTAv3_qn_ref \
        meta_file=/data/OTAv3_metadata/summary_files/OTAv3_meta.tsv "$@"
}

# The Cellix docker command for the given arguments of "run", followed by the removal of the combined_qn Rdata input
# cellix_cmd rdata_relative_to_WORKDIR run_args...
cellix_cmd() {
    local rdata=$1; shift
    echo -n "docker run --rm --privileged -e NB_UID=30447475 -e NB_GID=500 -v ${WORKDIR}:/work ${IMAGE} run "
    printf '%q ' "$@"
    [[ "${KEEP_INPUTS}" == 1 ]] || echo -n "&& rm -f ${WORKDIR}/${rdata}"
}

# Cellix runs as root in its container, so its outputs are owned by root: this docker command (also run as root)
# gives the output/<priv>/<prefix>.* files to the user running the jobs
chown_cmd() {
    echo -n "docker run --rm --entrypoint '' -v ${WORKDIR}:/work ${IMAGE} "
    printf '%q ' sh -c "chown -R $(id -u):$(id -g) /work/output/$1/$2.*"
}

# The post_cellixv11_process.R command converting <prefix>.corrected.csv of output/<priv> to Rdata
post_cmd() {
    printf '%q ' ${POST_RSCRIPT} ${BASEDIR}/scripts/post_cellixv11_process.R in_dir=${WORKDIR}/output/$1 out_dir=${WORKDIR}/output/$1 files=$2 force=1
}

# One job per line: "prep && cellix && rm && chown && post"; the arguments are the number of prep arguments,
# the prep arguments, the Rdata input, then the Cellix arguments. POST is the priv and prefix for the chown and post
# commands
job_line() { echo "$(prep_cmd "${@:2:$1}") && $(cellix_cmd "${@:$(($1 + 2))}") && $(chown_cmd "${POST[@]}") && $(post_cmd "${POST[@]}")" | sed 's/ *$//'; }

# add_row step input_files ref_cohort target_cohort priv prefix [mnn_subset_file relative to WORKDIR]
add_row() {
    local step=$1 input_files=$2 ref_cohort=$3 target_cohort=$4 priv=$5 prefix=$6 mnn=$7
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "${step}" "${input_files}" "${ref_cohort}" "${target_cohort}" \
        ${TISSUE_COL} ${WORKDIR}/inputs/${priv}/${prefix}.Rdata ${WORKDIR}/inputs/${priv}/${prefix}.annotation.csv \
        "${mnn:+${WORKDIR}/${mnn}}" ${WORKDIR}/output/${priv}/ ${prefix} ${WORKDIR}/output/${priv}/${prefix}.corrected.csv >> ${TABLE}
}

skip() { printf '%s\t%s\n' "$1" "$2" >> ${SKIPPED}; }

# ---- Step 1: DMC26Q3 cell line -> Tempus ----
if [[ -s ${WORKDIR}/${DMC_OUT} && "${FORCE}" != 1 ]]; then
    skip "Step 1: ${DMC_NAME}" "output exists: ${WORKDIR}/${DMC_OUT}"
else
    prep_args=(mode=combine out_prefix=/work/inputs/green/DMC26Q3_cell_line files=${REF_FILES}=Tempus,${DMC_FILE})
    cellix_args=(--rdata /work/inputs/green/DMC26Q3_cell_line.Rdata --annotation /work/inputs/green/DMC26Q3_cell_line.annotation.csv
        --ref_cohort '^Tempus$' --target_cohort "^${DMC_NAME}\$" --tissue_col ${TISSUE_COL} --outdir /work/output/green/ --prefix DMC26Q3_cell_line)
    POST=(green DMC26Q3_cell_line)
    job_line ${#prep_args[@]} "${prep_args[@]}" inputs/green/DMC26Q3_cell_line.Rdata "${cellix_args[@]}" > ${STEP1}
    add_row 1_DMC26Q3_cell_line_to_Tempus "${REF_FILES},${DMC_FILE}" '^Tempus$' "^${DMC_NAME}\$" green DMC26Q3_cell_line ""
fi

# ---- Step 3 data sources, as in the submit script ----
step3_files=$(for f in ${QNDIR}/green/*_aligned.Rdata; do
        rel=$(basename $(dirname ${f}))/$(basename ${f})
        [[ "${rel}" == "${REF_FILES}" || "${rel}" == "${DMC_FILE}" ]] && continue
        echo ${rel}
    done | paste -sd,)
jobs=$(prep_docker mode=data_sources files=${step3_files}) || { echo "could not list the data sources" >&2; exit 1; }
jobs=$(echo "${jobs}" | sort)

tcgagtex_files=$(echo "${jobs}" | awk -F'\t' '$1=="TCGA"||$1=="GTEX"{print $2}' | paste -sd,)
[[ "${tcgagtex_files}" == *,* ]] && jobs=$(printf "(TCGA|GTEX)\t%s\n%s" "${tcgagtex_files}" "${jobs}")

n=0
while IFS=$'\t' read -r cohort files; do
    [[ -z "${cohort}" ]] && continue
    if [[ -n "${ONLY}" ]] && ! echo ",${ONLY}," | grep -qF ",${cohort},"; then continue; fi
    priv=green; [[ "${files}" == *red/* ]] && priv=red
    mnn=""; mnn_arg=()
    if [[ "${cohort}" == "(TCGA|GTEX)" ]]; then
        prefix=TCGA_GTEX; regex='^(TCGA|GTEX)$'; mnn=${MNN_SUBSET}
        mnn_arg=(--mnn_subset /work/${mnn})
    else
        prefix=$(echo "${cohort}" | sed 's/[^A-Za-z0-9._-]\+/_/g'); regex="^${cohort}\$"
    fi
    if [[ -s ${WORKDIR}/output/${priv}/${prefix}.corrected.csv && "${FORCE}" != 1 ]]; then
        skip "${prefix}" "output exists: ${WORKDIR}/output/${priv}/${prefix}.corrected.csv"; continue
    fi
    rdata=inputs/${priv}/${prefix}.Rdata
    prep_args=(mode=combine out_prefix=/work/inputs/${priv}/${prefix} files=${REF_FILES}=Tempus,/work/${DMC_RDATA}=Tempus,${files})
    cellix_args=(--rdata /work/${rdata} --annotation /work/inputs/${priv}/${prefix}.annotation.csv --ref_cohort '^Tempus$'
        --target_cohort "${regex}" --tissue_col ${TISSUE_COL} "${mnn_arg[@]}" --outdir /work/output/${priv}/ --prefix ${prefix})
    POST=(${priv} ${prefix})
    job_line ${#prep_args[@]} "${prep_args[@]}" ${rdata} "${cellix_args[@]}" >> ${STEP3}
    add_row 3_to_Tempus_DMC26Q3_cell_line "${files}" '^Tempus$' "${regex}" ${priv} ${prefix} "${mnn}"
    n=$((n + 1))
done <<< "${jobs}"
echo "Step 1: $(wc -l < ${STEP1}) job, Step 3: ${n} jobs, $(wc -l < ${SKIPPED}) skipped (${SKIPPED}); options table: ${TABLE}" >&2
