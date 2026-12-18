#!/bin/bash
# Align every OTAv3_qn_ref data source (cohort = Data Source Name) to Tempus with Cellixv11.
#   Step 1: align DMC26Q3 cell line to Tempus.
#   Step 2: make the corrected DMC26Q3 cell line Rdata if it is missing (Step 3 adds it to Tempus, both labeled "Tempus",
#           as the reference).
#   Step 3: align each remaining data source to [Tempus + DMC26Q3 cell line].  TCGATarget and GTEX are each
#           run on their own and also together as one target (prefix TCGATarget_GTEX) with the MNN pairs
#           restricted to TCGA tumor samples (as for OTAv2).
# prep_cellixv11_input.R builds the combined_qn Rdata and annotation csv for each run from the
# OTAv3_qn_ref/<green|red>/<source>_aligned.Rdata files and OTAv3_meta.tsv (tissue_col=Tissue_Origin).
# After each run post_cellixv11_process.R writes <prefix>_corrected.Rdata next to the <prefix>.corrected.csv.
# The options of every run are written to ${WORKDIR}/cellixv11_run_options.tsv (rows of earlier runs are kept).
#
# Optional environment variables:  FORCE=1 rerun runs whose output exists;  KEEP_INPUTS=1 keep the
# combined_qn Rdata inputs (deleted after each run by default, the annotation csv is kept);
# ONLY="sourceA,sourceB" run only those target data sources (Steps 1 and 2 run if their outputs are missing);
# JOBS=<n> number of Step 3 data sources run in parallel (default 4; Steps 1 and 2 are sequential since Step 3
# needs their output). The output of each Step 3 run is in ${WORKDIR}/logs/<prefix>.log.

BASEDIR=/LJ/CompBio2/work/ballit03/data/OTAv3_data
QNDIR=${BASEDIR}/OTAv3_qn_ref
WORKDIR=${BASEDIR}/cellixv11/proj_Tempus
IMAGE=artifactory.pfizer.com/oru-compbio-docker-prod/wenj18/cellix:20260831-v11
META_FILE=${BASEDIR}/OTAv3_metadata/summary_files/OTAv3_meta.tsv
TISSUE_COL=Tissue_Origin
REF_FILES=green/Tempus_PanCan_2026_aligned.Rdata
DMC_FILE=green/DMC26Q3_cell_line_aligned.Rdata
DMC_NAME="DMC26Q3 cell line"
TABLE=${WORKDIR}/cellixv11_run_options.tsv
JOBS=${JOBS:-4}
# post_cellixv11_process.R runs with the R of the host (the cellix image has no data.table)
POST_RSCRIPT=/tools/apps/CompBio/R/rh8/R-4.2.1/bin/Rscript

mkdir -p ${WORKDIR}/inputs/green ${WORKDIR}/inputs/red ${WORKDIR}/output/green ${WORKDIR}/output/red ${WORKDIR}/logs

# key=value arguments for prep_cellixv11_input.R, run in the cellix image (it has R)
prep() {
    docker run --rm --entrypoint "" --user $(id -u):$(id -g) \
        -v ${BASEDIR}:/data:ro -v ${WORKDIR}:/work \
        ${IMAGE} Rscript /data/scripts/prep_cellixv11_input.R data_dir=/data/OTAv3_qn_ref meta_file=/data/OTAv3_metadata/summary_files/OTAv3_meta.tsv "$@"
}

# Writes the Sample_ID (one per line) of the TCGA tumor samples of OTAv3_meta.tsv to the file $1 for --mnn_subset
mnn_subset() {
    awk -F '\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
        $c["Data_Source"] == "TCGA" && $c["Tumor_Normal"] == "Tumor" {print $c["Sample_ID"]}' ${META_FILE} > $1
}

cellix() {
    docker run --rm --privileged -e NB_UID=30447475 -e NB_GID=500 \
        -v ${WORKDIR}:/work \
        ${IMAGE} \
        run "$@"
}

if [[ ! -s ${TABLE} ]]; then
    printf "step\tinput_file\tref_cohort\ttarget_cohort\ttissue_col\trdata\tannotation\tmnn_subset\toutdir\tprefix\toutput_file\tn_samples\tn_dup_dropped\tn_genes\tstatus\n" > ${TABLE}
fi

# Appends a row to TABLE; the lock keeps rows of parallel runs from mixing
add_row() { ( flock 9; printf '%s\n' "$1" >> ${TABLE} ) 9> ${TABLE}.lock; }

# run_cellix step input_files ref_cohort target_cohort priv prefix [mnn_subset_file relative to WORKDIR]
# Uses inputs/<priv>/<prefix>.Rdata and .annotation.csv, which the caller has built with prep.
run_cellix() {
    local step=$1 input_files=$2 ref_cohort=$3 target_cohort=$4 priv=$5 prefix=$6 mnn=$7
    local rdata=inputs/${priv}/${prefix}.Rdata annotation=inputs/${priv}/${prefix}.annotation.csv
    local outdir=output/${priv} out=output/${priv}/${prefix}.corrected.csv
    local mnn_arg=() status=ok
    [[ -n "${mnn}" ]] && mnn_arg=(--mnn_subset /work/${mnn})
    cellix --rdata /work/${rdata} --annotation /work/${annotation} \
        --ref_cohort "${ref_cohort}" --target_cohort "${target_cohort}" \
        --tissue_col ${TISSUE_COL} "${mnn_arg[@]}" \
        --outdir /work/${outdir}/ --prefix ${prefix} || status=FAILED
    # Cellix runs as root in its container: give its outputs to the user running this script (also after a failure)
    docker run --rm --entrypoint "" -v ${WORKDIR}:/work ${IMAGE} \
        sh -c "chown -R $(id -u):$(id -g) /work/${outdir}/${prefix}.*" || echo "${prefix}: could not chown the outputs"
    [[ -s ${WORKDIR}/${out} ]] || status=FAILED
    if [[ "${status}" == ok ]]; then
        ${POST_RSCRIPT} ${BASEDIR}/scripts/post_cellixv11_process.R in_dir=${WORKDIR}/${outdir} out_dir=${WORKDIR}/${outdir} \
            files=${prefix} force=1 || status=POST_FAILED
    fi
    [[ "${KEEP_INPUTS}" == 1 ]] || rm -f ${WORKDIR}/${rdata}
    local info=$(tail -n 1 ${WORKDIR}/inputs/${priv}/${prefix}.input_info.tsv | tr -d '\n')
    add_row "$(printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s" "${step}" "${input_files}" "${ref_cohort}" "${target_cohort}" \
        ${TISSUE_COL} ${WORKDIR}/${rdata} ${WORKDIR}/${annotation} "${mnn:+${WORKDIR}/${mnn}}" ${WORKDIR}/${outdir}/ \
        ${prefix} ${WORKDIR}/${out} "${info}" ${status})"
    echo "${prefix}: ${status}"
}

DMC_OUT=${WORKDIR}/output/green/DMC26Q3_cell_line.corrected.csv
DMC_RDATA=output/green/DMC26Q3_cell_line_corrected.Rdata

# ---- Step 1: DMC26Q3 cell line -> Tempus ----
if [[ ! -s ${DMC_OUT} || "${FORCE}" == 1 ]]; then
    prep mode=combine out_prefix=/work/inputs/green/DMC26Q3_cell_line files=${REF_FILES}=Tempus,${DMC_FILE} || exit 1
    run_cellix 1_DMC26Q3_cell_line_to_Tempus "${REF_FILES},${DMC_FILE}" '^Tempus$' "^${DMC_NAME}\$" green DMC26Q3_cell_line ""
fi
[[ -s ${DMC_OUT} ]] || { echo "DMC26Q3 cell line alignment failed"; exit 1; }

# ---- Step 2: the corrected DMC26Q3 cell line Rdata, part of the reference of Step 3 ----
# It is made after each Cellix run; make it if Step 1 was skipped because its csv exists
[[ -s ${WORKDIR}/${DMC_RDATA} ]] || ${POST_RSCRIPT} ${BASEDIR}/scripts/post_cellixv11_process.R \
    in_dir=${WORKDIR}/output/green out_dir=${WORKDIR}/output/green files=DMC26Q3_cell_line force=1 || exit 1

# ---- Step 3: all other data sources -> [Tempus + DMC26Q3 cell line] ----
# One row per aligned file (not Tempus or DMC26Q3 cell line): Data Source Name <tab> file
# The Data_Source of each file is the one in OTAv3_meta.tsv whose file name it matches
step3_files=$(for f in ${QNDIR}/green/*_aligned.Rdata; do
        rel=$(basename $(dirname ${f}))/$(basename ${f})
        [[ "${rel}" == "${REF_FILES}" || "${rel}" == "${DMC_FILE}" ]] && continue
        echo ${rel}
    done | paste -sd,)
jobs=$(prep mode=data_sources files=${step3_files}) || exit 1
jobs=$(echo "${jobs}" | sort)

# TCGA and GTEX are run on their own (their rows stay in jobs) and together
tcgagtex_files=$(echo "${jobs}" | awk -F'\t' '$1=="TCGA"||$1=="GTEX"{print $2}' | paste -sd,)
[[ "${tcgagtex_files}" == *,* ]] && jobs=$(printf "(TCGA|GTEX)\t%s\n%s" "${tcgagtex_files}" "${jobs}")

# Prepares and runs one Step 3 data source (cohort = its Data Source Name, files = its aligned files)
run_step3() {
    local cohort=$1 files=$2
    local priv=green mnn="" prefix regex
    [[ "${files}" == *red/* ]] && priv=red
    if [[ "${cohort}" == "(TCGA|GTEX)" ]]; then
        prefix=TCGA_GTEX; regex='^(TCGA|GTEX)$'; mnn=inputs/${priv}/TCGA_Tumor.csv
    else
        prefix=$(echo "${cohort}" | sed 's/[^A-Za-z0-9._-]\+/_/g'); regex="^${cohort}\$"
    fi
    if [[ -s ${WORKDIR}/output/${priv}/${prefix}.corrected.csv && "${FORCE}" != 1 ]]; then
        echo "${prefix}: output exists, skipping"; return
    fi
    # With an --mnn_subset file, the TCGA tumor samples are listed after prep
    if prep mode=combine out_prefix=/work/inputs/${priv}/${prefix} files=${REF_FILES}=Tempus,/work/${DMC_RDATA}=Tempus,${files} \
        && { [[ -z "${mnn}" ]] || mnn_subset ${WORKDIR}/${mnn}; }; then
        run_cellix 3_to_Tempus_DMC26Q3_cell_line "${files}" '^Tempus$' "${regex}" ${priv} ${prefix} "${mnn}"
    else
        add_row "$(printf "3_to_Tempus_DMC26Q3_cell_line\t%s\t^Tempus\$\t%s\t%s\t\t\t\t\t%s\t\t\t\t\tPREP_FAILED" "${files}" "${regex}" ${TISSUE_COL} ${prefix})"
        echo "${prefix}: PREP_FAILED"
    fi
}

# At most JOBS data sources run at once, each logging to ${WORKDIR}/logs/<prefix>.log; its last line (the
# status) is shown when it finishes
while IFS=$'\t' read -r cohort files; do
    [[ -z "${cohort}" ]] && continue
    if [[ -n "${ONLY}" ]] && ! echo ",${ONLY}," | grep -qF ",${cohort},"; then continue; fi
    log=${WORKDIR}/logs/$(echo "${cohort}" | sed 's/[^A-Za-z0-9._-]\+/_/g').log
    while (( $(jobs -rp | wc -l) >= JOBS )); do wait -n; done
    echo "starting ${cohort}"
    ( run_step3 "${cohort}" "${files}" > ${log} 2>&1 < /dev/null; echo "${cohort}: $(tail -n 1 ${log})" ) &
done <<< "${jobs}"
wait

echo "Run options written to ${TABLE}"
