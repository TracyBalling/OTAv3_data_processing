#!/usr/bin/env python
# coding: utf-8
# Combines the expression matrices (expr_qn) in the <data source>_aligned.Rdata files written by
# qn_from_genemaps.R (in the green and red subdirectories of OTAv3_qn_ref) into one .h5ad file,
# with OTAv3_meta.tsv (align_metadata.R) as obs. Based on convert_rdatas_to_h5ad.py.
# The data sources can have different genes ("ref" mode keeps only the genes of each source that are in a
# reference dataset, so the panels have ~2.5K), so by default X has the union of the genes, with NaN for
# genes a source does not have. Use --genes intersection to keep only the genes in every source.
# Genes that are NaN in every sample of a source are dropped from that source. --nan_to_zero replaces the
# remaining NaN values with zero. --source_column names the obs column with the data source (default Data_Source).
# --privacy green|red|both chooses which of the green and red subdirectories are read (default both).
# Run from OTAv3_data after align_metadata.R (and correct_duplicated_sample_ids.R, if sample IDs are shared
# between sources): python scripts/combine_rdata_to_h5ad.py

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd
import anndata as ad
import rpy2.robjects as robjects

parser = argparse.ArgumentParser(description='Combine the expression .Rdata files of OTAv3_qn_ref into one .h5ad file')
parser.add_argument('--expr_dir', type=str, default='OTAv3_qn_ref',
                    help="Directory with green and red subdirectories of <data source>_aligned.Rdata files (default OTAv3_qn_ref)")
parser.add_argument('--expr_suffix', type=str, default='aligned',
                    help="Suffix of <data source>_<suffix>.Rdata files (default aligned)")
parser.add_argument('--metadata_file', type=str, default='OTAv3_metadata/summary_files/OTAv3_meta.tsv',
                    help="A .tsv file with the metadata for the samples, with the sample IDs in the first column")
parser.add_argument('--outfile', type=str, default='',
                    help="The name of the output .h5ad file (default is <expr_dir>.h5ad)")
parser.add_argument('--rdata_var', type=str, default='expr_qn',
                    help="The name of the samples x genes expression matrix in each .Rdata file (default expr_qn)")
parser.add_argument('--privacy', type=str, default='both', choices=['green', 'red', 'both'],
                    help="Subdirectories of expr_dir to read: green, red or both (default both)")
parser.add_argument('--genes', type=str, default='union', choices=['union', 'intersection'],
                    help="Genes to keep: all genes in any data source (NaN where a source lacks the gene) or only genes in every source (default union)")
parser.add_argument('--nan_to_zero', action='store_true',
                    help="Replace the missing values (NaN) that remain after dropping genes that are NaN in every sample of a source with zero. Default False")
parser.add_argument('--source_column', type=str, default='Data_Source',
                    help="Name of the obs column with the data source in the .h5ad file (default Data_Source; mober uses data_source)")
args = parser.parse_args()

expr_dir = args.expr_dir.rstrip('/')
outfile = args.outfile or os.path.basename(expr_dir) + '.h5ad'
print("output will be written to " + outfile)

subdirs = ['green', 'red'] if args.privacy == 'both' else [args.privacy]
rdata_files = sorted(f for d in subdirs for f in glob.glob(os.path.join(expr_dir, d, '*_' + args.expr_suffix + '.Rdata')))
if not rdata_files:
    sys.exit("No *_aligned.Rdata files in " + ", ".join(os.path.join(expr_dir, d) for d in subdirs))

annot = pd.read_csv(args.metadata_file, index_col=0, sep="\t", dtype=str,
                    keep_default_na=False, na_values=['NaN', 'nan', 'NA', 'na', 'NULL', 'null', ''])
if annot.index.has_duplicates:
    sys.exit("Duplicated sample IDs in " + args.metadata_file)

# Samples x genes matrix and its IDs from one .Rdata file
load_obj = robjects.r('function(f, v) { e <- new.env(); load(f, envir = e); '
                      'if (!exists(v, envir = e)) stop(paste("no", v, "in", f)); get(v, envir = e) }')
r_rownames = robjects.r['rownames']
r_colnames = robjects.r['colnames']


def read_expr(path):
    m = load_obj(path, args.rdata_var)
    ids = list(r_rownames(m))
    genes = list(r_colnames(m))
    # R matrices are column-major: this is the genes x samples transpose of a C-order array
    x = np.array(m, dtype=np.float32)
    # Genes that are NaN in every sample of this file are not kept
    keep = ~np.isnan(x).all(axis=0)
    if not keep.all():
        print("  dropping %d genes that are NaN in all samples" % (~keep).sum())
    genes = [g for g, k in zip(genes, keep) if k]
    return ids, genes, x[:, keep]


# ---- Read each data source ----
data = []
for f in rdata_files:
    name = os.path.basename(f).replace('_aligned.Rdata', '')
    ids, genes, x = read_expr(f)
    print("%s: %d samples x %d genes" % (name, len(ids), len(genes)))
    data.append((name, ids, genes, x))

all_ids = [i for _, ids, _, _ in data for i in ids]
dup = pd.Series(all_ids)
dup = dup[dup.duplicated()].unique()
if len(dup) > 0:
    sys.exit("%d sample IDs are in more than one data source (e.g. %s); run correct_duplicated_sample_ids.R first"
             % (len(dup), ", ".join(dup[:5])))

# ---- Genes ----
gene_sets = [set(g) for _, _, g, _ in data]
if args.genes == 'intersection':
    keep = set.intersection(*gene_sets)
else:
    keep = set.union(*gene_sets)
gene_list = sorted(keep)
if not gene_list:
    sys.exit("No genes to keep")
gene_pos = {g: i for i, g in enumerate(gene_list)}
print("Keeping %d genes (%s)" % (len(gene_list), args.genes))

# ---- Samples: those in the expression files that have metadata ----
in_annot = set(annot.index)
n_samples = sum(1 for i in all_ids if i in in_annot)
missing_annotids = len(set(annot.index) - set(all_ids))
if n_samples < len(all_ids):
    print("There are %d sample IDs in the data missing from the annotation file." % (len(all_ids) - n_samples))
if missing_annotids > 0:
    print("There are %d sample IDs in the annotation file missing from the data." % missing_annotids)
print("Only the %d shared sample IDs from the annotation and data files will be included in the .h5ad file." % n_samples)

X = np.full((n_samples, len(gene_list)), np.nan, dtype=np.float32)
obs_ids = []
n_found = np.zeros(len(gene_list), dtype=np.int32)
row = 0
for name, ids, genes, x in data:
    rows = [k for k, i in enumerate(ids) if i in in_annot]
    cols = [k for k, g in enumerate(genes) if g in gene_pos]
    target_cols = [gene_pos[genes[k]] for k in cols]
    X[row:row + len(rows), target_cols] = x[np.ix_(rows, cols)]
    n_found[target_cols] += 1
    obs_ids += [ids[k] for k in rows]
    row += len(rows)
data = None
missing = np.isnan(X)
n_missing = int(missing.sum())
print("%d values in total, %d missing (%.2f%%)" % (X.size, n_missing, 100.0 * n_missing / X.size))
n_missing_samples = int(missing.any(axis=1).sum())
print("%d of %d samples (%.2f%%) have a missing value" % (n_missing_samples, X.shape[0], 100.0 * n_missing_samples / X.shape[0]))
n_missing_genes = int(missing.any(axis=0).sum())
print("%d of %d genes (%.2f%%) have a missing value" % (n_missing_genes, X.shape[1], 100.0 * n_missing_genes / X.shape[1]))
n_zero = n_missing if args.nan_to_zero else 0
if args.nan_to_zero:
    X[missing] = 0
print("Missing values replaced by zero: %d (%.2f%% of the missing values)"
      % (n_zero, 100.0 * n_zero / n_missing if n_missing else 0.0))

obs = annot.loc[obs_ids].copy()
obs.index.name = "SampleID"
obs = obs.rename(columns={'Data_Source': args.source_column})
# Text columns with few distinct values (Data_Source, Tissue_Origin, ...) as categories
for c in obs.columns:
    if obs[c].nunique() < 0.5 * len(obs):
        obs[c] = obs[c].astype('category')

var = pd.DataFrame({'GeneID': gene_list, 'n_data_sources': n_found}, index=gene_list)
adata = ad.AnnData(X, obs=obs, var=var)
adata.write(outfile)
print("Wrote %d samples x %d genes to %s" % (adata.n_obs, adata.n_vars, outfile))
