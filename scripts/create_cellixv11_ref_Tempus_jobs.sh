#!/bin/bash
# Prints an .sh file listing the docker jobs of Step 3 of submit_Cellixv11_ref_Tempus_all.sh: for each data
# source (and TCGATarget + GTEX together), the docker command that builds its Cellixv11 inputs (prep_cellixv11_input.R)
# followed by the docker command that runs Cellix and the removal of its combined_qn Rdata input. Each job is one
# line-continued command chain (separated by blank lines) independent of the others, so the jobs can be run one
# after another or in parallel.
# Unlike the submit script, the jobs do not append to cellixv11_run_options.tsv or log to cellixv11/proj_Tempus/logs.
# Steps 1 and 2 (the DMC26Q3 cell line alignment and the reference built from it) must have been run first.
#
# Usage: scripts/create_Cellixv11_ref_Temus_jobs.sh [jobs.sh]    (written to stdout if no file is given)
# Optional environment variables as for the submit script:  FORCE=1 list jobs whose output exists;
# KEEP_INPUTS=1 do not remove the combined_qn Rdata inputs;  ONLY="sourceA,sourceB" list only those data sources.

BASEDIR=/LJ/CompBio2/work/ballit03/data/OTAv3_data
QNDIR=${BASEDIR}/OTAv3_qn_ref
WORKDIR=${BASEDIR}/cellixv11/proj_Tempus
IMAGE=artifactory.pfizer.com/oru-compbio-docker-prod/wenj18/cellix:20260831-v11
TISSUE_COL=Tissue_Origin
REF_FILES=green/Tempus_PanCan_2026_aligned.Rdata
DMC_FILE=green/DMC26Q3_cell_line_aligned.Rdata
REFDATA=inputs/green/Tempus_DMC26Q3_cell_line_ref.Rdata
REFANNOT=inputs/green/Tempus_DMC26Q3_cell_line_ref.annotation.csv
[[ -n "$1" ]] && exec > "$1"

# Same docker invocations as prep and cellix in submit_Cellixv11_ref_Tempus_all.sh
prep_docker() {
    docker run --rm --entrypoint "" --user $(id -u):$(id -g) \
        -v ${BASEDIR}:/data:ro -v ${WORKDIR}:/work \
        ${IMAGE} Rscript /data/scripts/prep_cellixv11_input.R data_dir=/data/OTAv3_qn_ref meta_file=/data/OTAv3_metadata/summary_files/OTAv3_meta.tsv "$@"
}

# ---- Step 3 data sources, as in the submit script ----
step3_files=$(for f in ${QNDIR}/green/*_aligned.Rdata; do
        rel=$(basename $(dirname ${f}))/$(basename ${f})
        [[ "${rel}" == "${REF_FILES}" || "${rel}" == "${DMC_FILE}" ]] && continue
        echo ${rel}
    done | paste -sd,)
jobs=$(prep_docker mode=data_sources files=${step3_files}) || { echo "could not list the data sources" >&2; exit 1; }
jobs=$(echo "${jobs}" | sort)

tcgagtex_files=$(echo "${jobs}" | awk -F'\t' '$1=="TCGATarget"||$1=="GTEX"{print $2}' | paste -sd,)
[[ "${tcgagtex_files}" == *,* ]] && jobs=$(printf "(TCGATarget|GTEX)\t%s\n%s" "${tcgagtex_files}" "${jobs}")

echo "#!/bin/bash"
echo "# Step 3 of submit_Cellixv11_ref_Tempus_all.sh: align each data source to [Tempus + DMC26Q3 cell line]."
echo "# Created by create_Cellixv11_ref_Temus_jobs.sh on $(date +%F). Run Steps 1 and 2 first."
echo

n=0
while IFS=$'\t' read -r cohort files; do
    [[ -z "${cohort}" ]] && continue
    if [[ -n "${ONLY}" ]] && ! echo ",${ONLY}," | grep -qF ",${cohort},"; then continue; fi
    priv=green; [[ "${files}" == *red/* ]] && priv=red
    mnn=""; mnn_prep=(); mnn_arg=()
    if [[ "${cohort}" == "(TCGATarget|GTEX)" ]]; then
        prefix=TCGATarget_GTEX; regex='^(TCGATarget|GTEX)$'; mnn=inputs/${priv}/TCGATarget_GTEX.mnn_subset.txt
        mnn_prep=(mnn_subset_cohort=TCGA mnn_subset_tumor_normal=Tumor mnn_subset_out=/work/${mnn})
        mnn_arg=(--mnn_subset /work/${mnn})
    else
        prefix=$(echo "${cohort}" | sed 's/[^A-Za-z0-9._-]\+/_/g'); regex="^${cohort}\$"
    fi
    if [[ -s ${WORKDIR}/output/${priv}/${prefix}.corrected.csv && "${FORCE}" != 1 ]]; then
        echo "# ${prefix}: output exists, skipped"; echo; continue
    fi
    rdata=inputs/${priv}/${prefix}.Rdata
    annotation=inputs/${priv}/${prefix}.annotation.csv

    echo "# ${prefix}: ${files}"
    # %q quotes each argument so the printed command can be run as is
    echo -n "docker run --rm --entrypoint '' --user $(id -u):$(id -g) -v ${BASEDIR}:/data:ro -v ${WORKDIR}:/work ${IMAGE} "
    printf '%q ' Rscript /data/scripts/prep_cellixv11_input.R data_dir=/data/OTAv3_qn_ref \
        meta_file=/data/OTAv3_metadata/summary_files/OTAv3_meta.tsv mode=pair out_prefix=/work/inputs/${priv}/${prefix} \
        ref_rdata=/work/${REFDATA} ref_annotation=/work/${REFANNOT} target_files=${files} "${mnn_prep[@]}"
    echo "&& \\"
    echo -n "docker run --rm --privileged -e NB_UID=30447475 -e NB_GID=500 -v ${WORKDIR}:/work ${IMAGE} run "
    printf '%q ' --rdata /work/${rdata} --annotation /work/${annotation} --ref_cohort '^Tempus$' --target_cohort "${regex}" \
        --tissue_col ${TISSUE_COL} "${mnn_arg[@]}" --outdir /work/output/${priv}/ --prefix ${prefix}
    if [[ "${KEEP_INPUTS}" == 1 ]]; then echo; else echo "&& \\"; echo "rm -f ${WORKDIR}/${rdata}"; fi
    echo
    n=$((n + 1))
done <<< "${jobs}"
echo "# ${n} jobs" >&2
