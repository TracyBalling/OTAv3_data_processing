#!/usr/bin/env python
# coding: utf-8

# # Front Matter
# ## imports

import numpy as np
import scanpy as sc
import pandas as pd
import os
import argparse
import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.patches import Patch
from scipy.sparse import issparse

from scipy.spatial import distance


# get_ipython().run_line_magic('matplotlib', 'inline')
# pd.set_option('display.max_rows', None)
# pd.set_option('display.max_columns', None)

# Function for generating PCA in a standard way
def do_pca(adata):
    #sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key='Data_Source', flavor = "cell_ranger")
    sc.tl.pca(adata, n_comps=60) #, mask_var="highly_variable")
    
# ## Directories and variables
parser = argparse.ArgumentParser(description='Generate integration metrics using HCMI samples as gold standard')
parser.add_argument('--input', type=str, 
                    help='input .h5ad file')
parser.add_argument('--model_dir', type=str, 
                    help='directory output from a mober train command')
parser.add_argument('--outdir', type=str, 
                    help='directory to put results.')
parser.add_argument('--ref_source', type=str, default='c3v3', 
                    help='The data source to be used to project onto, etc. (default c3v3)')

parser.add_argument('--min_group_size', type=int, default=5,
                    help='data source x lineage groups with fewer samples are ignored (default 5)')

parser.add_argument('--top_tissues', type=int, default=5,
                    help='number of most frequent tissues (lineages) in the top tissues x top data sources heatmap (default 5)')
parser.add_argument('--top_sources', type=int, default=6,
                    help='number of largest data sources in the top tissues x top data sources heatmap (default 6)')

args = parser.parse_args() 
adata_fn = args.input
model_dir = args.model_dir
ref_source = args.ref_source
outdir = args.outdir
if not os.path.exists(outdir):
    os.makedirs(outdir)

# # Load Data
dataname = os.path.basename(adata_fn).replace(".h5ad", "")
if args.model_dir:
    projh5ad = os.path.join(model_dir, "projection", dataname + "_proj_" + ref_source + ".h5ad")
    if os.path.exists(projh5ad): 
        print("Found projection file: " + projh5ad)
        adata = sc.read(projh5ad)
        z_adata = None
    else: 
        print("working on " + model_dir)
        adata = sc.read(adata_fn)
        import torch
        from mober.core.projection import load_model, do_projection
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        model, features, label_encode = load_model(os.path.join(model_dir, "models"), device)
        adata, z_adata = do_projection(model, adata, ref_source, label_encode, device, batch_size = 1600)
else:
    print("Loading " + adata_fn)
    adata = sc.read(adata_fn)

if issparse(adata.X):
    adata.X.data = np.nan_to_num(adata.X.data, nan=0.0)
    adata.X.eliminate_zeros()  # Optional: removes explicit zeros to keep the matrix sparse
else:
    adata.X = np.nan_to_num(adata.X, nan=0.0)
    
if ('data_source' not in adata.obs.columns) and ('Data_Source' in adata.obs.columns):
    adata.obs['data_source'] = adata.obs['Data_Source']
if ('lineage' not in adata.obs.columns) and ('Tissue_Origin' in adata.obs.columns):
    adata.obs['lineage'] = adata.obs['Tissue_Origin']
    
do_pca(adata)

# # Distances between lineages over data sources
# PCA coordinates are sliced once per group; the matrices are symmetric, so only half of the pairs are computed
def pca_by_group(adata, group_column, groups):
    X = adata.obsm['X_pca']
    X = X.toarray() if issparse(X) else np.asarray(X)
    idx = adata.obs.groupby(group_column, observed=True).indices
    return {g: X[idx[g]] for g in groups}

# Mean distance between the rows of A and B, in blocks of rows of A so the distance matrix stays below max_bytes
def mean_cdist(A, B, max_bytes=2e8):
    step = max(1, int(max_bytes // (8 * len(B))))
    return sum(distance.cdist(A[i:i + step], B).sum() for i in range(0, len(A), step)) / (len(A) * len(B))

def make_mean_distance_matrix(adata, group_column, groups=None):
    groups = list(adata.obs[group_column].unique()) if groups is None else list(groups)
    pcs = pca_by_group(adata, group_column, groups)
    dist = np.zeros((len(groups), len(groups)))
    for i, gpA in enumerate(groups):
        for j in range(i, len(groups)):
            dist[i, j] = dist[j, i] = mean_cdist(pcs[gpA], pcs[groups[j]])
    return pd.DataFrame(dist, index=groups, columns=groups)

def make_distance_from_medians_matrix(adata, group_column, groups=None):
    groups = list(adata.obs[group_column].unique()) if groups is None else list(groups)
    pcs = pca_by_group(adata, group_column, groups)
    medians = np.array([np.median(pcs[g], axis=0) for g in groups])
    return pd.DataFrame(distance.cdist(medians, medians), index=groups, columns=groups)

adata.obs['cohort_lineage'] = adata.obs['data_source'].astype(str) + "_" + adata.obs['lineage'].astype(str)
adata.obs['cohort_TN'] = adata.obs['data_source'].astype(str) + "_" + adata.obs['Tumor_Normal'].astype(str)

# Data source x lineage groups with fewer than min_group_size samples are ignored
min_group_size = args.min_group_size
cl_counts = adata.obs['cohort_lineage'].value_counts()
cl_groups = [g for g in adata.obs['cohort_lineage'].unique() if cl_counts[g] >= min_group_size]
print("Using " + str(len(cl_groups)) + " of " + str(len(cl_counts)) + " data source x lineage groups with at least " +
      str(min_group_size) + " samples")

# A saved cohort_lineage distance matrix (it may have been made with other groups) restricted to the groups used
def read_cohort_lineage_distances(filename):
    df = pd.read_csv(os.path.join(outdir, filename), index_col=0)
    keep = [g for g in cl_groups if g in df.index]
    return df.loc[keep, keep]

if os.path.exists(os.path.join(outdir, "mean_distances_cohort_lineage.csv")):
    print("Found " + os.path.join(outdir, "mean_distances_cohort_lineage.csv") + ", will not recompute.")
else:
    print("Did not find " + os.path.join(outdir, "mean_distances_cohort_lineage.csv") + ", will create.  This may take a while.")
    distdf = make_mean_distance_matrix(adata, 'cohort_lineage', cl_groups)
    distdf.to_csv(os.path.join(outdir, "mean_distances_cohort_lineage.csv"), index=True)

if os.path.exists(os.path.join(outdir, "median_distances_cohort_lineage.csv")):
    print("Found " + os.path.join(outdir, "median_distances_cohort_lineage.csv") + ", will not recompute.")
else: 
    print("Did not find " + os.path.join(outdir, "median_distances_cohort_lineage.csv") + ", will create. This may take a while.")
    dist2_df = make_distance_from_medians_matrix(adata, 'cohort_lineage', cl_groups)
    dist2_df.to_csv(os.path.join(outdir, "median_distances_cohort_lineage.csv"), index=True)

if os.path.exists(os.path.join(outdir, "mean_distances_cohort.csv")):
    print("Found " + os.path.join(outdir, "mean_distances_cohort.csv") + ", will not recompute.")
else:
    print("Did not find " + os.path.join(outdir, "mean_distances_cohort.csv") + ", will create.")
    distdf = make_mean_distance_matrix(adata, 'data_source')
    distdf.to_csv(os.path.join(outdir, "mean_distances_cohort.csv"), index=True)
if os.path.exists(os.path.join(outdir, "median_distances_cohort.csv")):
    print("Found " + os.path.join(outdir, "median_distances_cohort.csv") + ", will not recompute.")
else:
    print("Did not find " + os.path.join(outdir, "median_distances_cohort.csv") + ", will create.")
    dist2_df = make_distance_from_medians_matrix(adata, 'data_source')
    dist2_df.to_csv(os.path.join(outdir, "median_distances_cohort.csv"), index=True)

if os.path.exists(os.path.join(outdir, "mean_distances_cohort_TN.csv")):
    print("Found " + os.path.join(outdir, "mean_distances_cohort_TN.csv") + ", will not recompute.")
else:
    print("Did not find " + os.path.join(outdir, "mean_distances_cohort_TN.csv") + ", will create.")
    distdf = make_mean_distance_matrix(adata, 'cohort_TN')
    distdf.to_csv(os.path.join(outdir, "mean_distances_cohort_TN.csv"), index=True)
if os.path.exists(os.path.join(outdir, "median_distances_cohort_TN.csv")):
    print("Found " + os.path.join(outdir, "median_distances_cohort_TN.csv") + ", will not recompute.")
else:
    print("Did not find " + os.path.join(outdir, "median_distances_cohort_TN.csv") + ", will create.")
    dist2_df = make_distance_from_medians_matrix(adata, 'cohort_TN')
    dist2_df.to_csv(os.path.join(outdir, "median_distances_cohort_TN.csv"), index=True)

if os.path.exists(os.path.join(outdir, "mean_distances_lineage.csv")):
    print("Found " + os.path.join(outdir, "mean_distances_lineage.csv") + ", will not recompute.")
else:
    print("Did not find " + os.path.join(outdir, "mean_distances_lineage.csv") + ", will create.")
    distdf = make_mean_distance_matrix(adata, 'lineage')
    distdf.to_csv(os.path.join(outdir, "mean_distances_lineage.csv"), index=True)
if os.path.exists(os.path.join(outdir, "median_distances_lineage.csv")):
    print("Found " + os.path.join(outdir, "median_distances_lineage.csv") + ", will not recompute.")
else:
    print("Did not find " + os.path.join(outdir, "median_distances_lineage.csv") + ", will create.")
    dist2_df = make_distance_from_medians_matrix(adata, 'lineage')
    dist2_df.to_csv(os.path.join(outdir, "median_distances_lineage.csv"), index=True)

# # Heatmap plots

# Legend colors. Sample_Type and Tumor_Normal colors are fixed over all the samples, so a value has the same color in every
# plot. Each data source has one Sample_Type label: its majority Sample_Type if more than 90% of its samples have it, or
# else its Sample_Types joined by "|". The standard Sample_Types get Set3 colors and the joined labels get tab20 colors.
# Data source and tissue origin colors spread over the full range of a colormap for the names shown in each plot.
def qualitative(names, colors):
    names = sorted(set(str(n) for n in names))
    return {n: mpl.colors.to_hex(c) for n, c in zip(names, colors)}

def spectrum(names, cmap):
    names = sorted(set(str(n) for n in names))
    colors = plt.colormaps[cmap].resampled(len(names)).colors
    return {n: mpl.colors.to_hex(c) for n, c in zip(names, colors)}

def cohort_sample_type(obs):
    labels = {}
    for src, grp in obs.groupby('data_source', observed=True):
        types = grp['Sample_Type'].astype(str)
        frac = types.value_counts(normalize=True)
        labels[str(src)] = frac.index[0] if frac.iloc[0] > 0.9 else "|".join(sorted(types.unique()))
    return labels

cohort_types = cohort_sample_type(adata.obs)
standard_types = sorted(adata.obs['Sample_Type'].astype(str).unique())
combined_types = sorted(set(cohort_types.values()) - set(standard_types))
type_palette = qualitative(standard_types, plt.colormaps['Set3'].colors)
type_palette.update(qualitative(combined_types, plt.colormaps['tab20'].colors))
tumor_normal_palette = qualitative(adata.obs['Tumor_Normal'].astype(str).unique(), plt.colormaps['Dark2'].colors)

# Legends at the top right of the figure, stacked in a column. A legend that would extend below the figure starts a new
# column to the right of the others instead, so the legends take the most compact space. legends is a list of
# (colors dict, title)
def place_legends(fig, legends, top=0.9, gap=0.02):
    renderer = fig.canvas.get_renderer()
    to_fig = fig.transFigure.inverted()
    x, y, right = 1.0, top, 0.0
    for colors, title in legends:
        handles = [Patch(facecolor=c) for c in colors.values()]
        leg = fig.legend(handles, list(colors.keys()), loc='upper left', bbox_to_anchor=(x, y), title=title)
        bb = leg.get_window_extent(renderer).transformed(to_fig)
        if bb.y0 < 0 and y < top:
            leg.remove()
            x, y = right + gap, top
            leg = fig.legend(handles, list(colors.keys()), loc='upper left', bbox_to_anchor=(x, y), title=title)
            bb = leg.get_window_extent(renderer).transformed(to_fig)
        right = max(right, bb.x1)
        y = bb.y0 - gap

# One row per value of key (a column of adata.obs) with the data source and the other columns of obs (constant within a
# key) and the Sample_Type(s) of its samples (joined by "|" when a data source has several), indexed by key
def make_feature_df(adata, key, other_cols):
    obs = adata.obs
    feature_df = obs[[key] + other_cols].drop_duplicates(subset=key).set_index(key, drop=False)
    sample_types = obs.groupby(key, observed=True)['Sample_Type'].agg(lambda x: "|".join(sorted(x.astype(str).unique())))
    feature_df['Sample_Type'] = sample_types.reindex(feature_df.index)
    return feature_df

# Number of samples per group as a barplot annotation row above the heatmap columns, in the clustered column order
# (counts is indexed like the columns of the heatmap before clustering)
def add_sample_count_row(g, counts):
    vals = counts.iloc[g.dendrogram_col.reordered_ind].values
    cc = g.ax_col_colors.get_position()
    cd = g.ax_col_dendrogram.get_position()
    bar_h = 0.4 * (cd.y1 - cc.y1)
    # the dendrogram gives up its bottom part to the barplot, which sits directly above the annotation colors
    g.ax_col_dendrogram.set_position([cd.x0, cc.y1 + bar_h, cd.width, cd.y1 - cc.y1 - bar_h])
    bar_ax = g.fig.add_axes([cc.x0, cc.y1, cc.width, bar_h])
    bar_ax.bar(np.arange(len(vals)) + 0.5, vals, width=0.8, color='gray')
    bar_ax.set_xlim(0, len(vals))
    bar_ax.set_xticks([])
    bar_ax.set_ylabel('Samples', fontsize=8)
    bar_ax.tick_params(labelsize=7)
    sns.despine(ax=bar_ax, bottom=True)

# Stacked barplot of the number of samples per cohort (cohort_col), colored by hue_col, using only the samples of the
# heatmap's groups; cohorts are sorted by size and the stacks follow the order of colors
def make_composition_barplot(samples, cohort_col, hue_col, colors, title, outfile):
    colors = {str(k): v for k, v in colors.items()}
    counts = samples[[cohort_col, hue_col]].astype(str).groupby([cohort_col, hue_col]).size().unstack(fill_value=0)
    counts = counts.loc[counts.sum(axis=1).sort_values(ascending=False).index, [h for h in colors if h in counts.columns]]
    fig, ax = plt.subplots(figsize=(max(6, 0.4 * len(counts) + 3), 5))
    counts.plot.bar(stacked=True, ax=ax, color=[colors[h] for h in counts.columns], width=0.8, linewidth=0.3, edgecolor='white')
    ax.set_xlabel('Data Source')
    ax.set_ylabel('Number of samples')
    ax.legend(title=title, bbox_to_anchor=(1.02, 1), loc='upper left')
    fig.savefig(outfile, dpi=300, bbox_inches='tight')
    plt.close(fig)

def make_heatmap_cohort(distdf, adata, barplot_fn):
    distdf = distdf.astype(float)
    feature_df = adata.obs[['data_source', 'Sample_Type']].rename(columns={'Sample_Type': 'type'}).drop_duplicates().groupby('data_source', observed=False).agg(
        Sampletype = ('type', lambda x: "|".join(sorted(x.unique())))).reset_index().rename(columns={'Sampletype':'type'})
    feature_df.set_index('data_source', inplace=True)
    feature_df = feature_df.loc[distdf.columns]
    
    # 2. Define metadata for annotations (e.g., sample groups, feature types)
    type_labels = feature_df['type']
    feature_df['type'] = feature_df.index.map(cohort_types)
    type_grps = feature_df['type'].unique()
    type_colors = {t: type_palette[t] for t in sorted(type_grps)}

    col_colors_df = feature_df.copy()
    col_colors_df['type'] = col_colors_df['type'].map(type_colors)

    colormap = sns.color_palette("Blues")
    plt.figure(figsize=(8,8))
    sns.set(font_scale=1)
    g = sns.clustermap(distdf, cmap=colormap, row_cluster = True, col_cluster=True, col_colors = col_colors_df )
    add_sample_count_row(g, adata.obs['data_source'].value_counts().reindex(distdf.columns))

    # Column annotation legend
    place_legends(g.fig, [(type_colors, 'Sample Type')])

    # Samples per data source stacked by sample type (one sample type per sample, so these colors differ from the legend above)
    samples = adata.obs[adata.obs['data_source'].isin(distdf.columns)]
    st_grps = sorted(samples['Sample_Type'].astype(str).unique())
    st_colors = {s: type_palette[s] for s in st_grps}
    make_composition_barplot(samples, 'data_source', 'Sample_Type', st_colors, 'Sample Type', barplot_fn)
    return(g)

def make_dist_matched_lineage(distdf, adata):
    cohorts = adata.obs['data_source'].unique()
    lineages = {c: set(adata.obs.loc[adata.obs['data_source'] == c, 'lineage'].astype(str)) for c in cohorts}
    groups = set(distdf.index)
    newdistdf = pd.DataFrame(np.nan, index=cohorts, columns=cohorts)
    for i in range(len(cohorts)):
        coh = cohorts[i]
        for j in range(i, len(cohorts)):
            coh2 = cohorts[j]
            # lineages shared by the two data sources that both have a group of at least min_group_size samples
            shared_tissues = [t for t in lineages[coh] & lineages[coh2] if coh + "_" + t in groups and coh2 + "_" + t in groups]
            if len(shared_tissues) > 0:
                dtot = sum(distdf.at[coh + "_" + tiss, coh2 + "_" + tiss] for tiss in shared_tissues)
                newdistdf.loc[coh, coh2] = dtot/len(shared_tissues)
                newdistdf.loc[coh2, coh] = dtot/len(shared_tissues)
    # fill na values with average distance 
    newdistdf = newdistdf.fillna(newdistdf.mean(axis=None))
    return(newdistdf)

# The lineage-matched distances average, over the lineages shared by two data sources, the distance between the
# data sources' samples of that lineage, so they come from the data source x lineage ("cohort_lineage") matrix
cl_distdf = read_cohort_lineage_distances("median_distances_cohort_lineage.csv")
newdistdf = make_dist_matched_lineage(cl_distdf, adata)
distdf = pd.read_csv(os.path.join(outdir, "median_distances_cohort.csv"), index_col=0)

g = make_heatmap_cohort(newdistdf, adata, os.path.join(outdir, 'heatmap_avedist_cohort_bylineage_barplot.png'))
g.savefig(os.path.join(outdir, 'heatmap_avedist_cohort_bylineage.png'), dpi=300, bbox_inches='tight')

g = make_heatmap_cohort(distdf, adata, os.path.join(outdir, 'heatmap_avedist_cohort_barplot.png'))
g.savefig(os.path.join(outdir, 'heatmap_avedist_cohort.png'), dpi=300, bbox_inches='tight')

def make_heatmap_lineage(distdf, adata): 
    distdf = distdf.astype(float)

    colormap = sns.color_palette("Blues")
    plt.figure(figsize=(8,8))
    sns.set(font_scale=.8)
    g = sns.clustermap(distdf, cmap=colormap, row_cluster = True, col_cluster=True)
    return(g)

distdf = pd.read_csv(os.path.join(outdir, "median_distances_lineage.csv"), index_col=0)
g = make_heatmap_lineage(distdf, adata)
g.savefig(os.path.join(outdir, 'heatmap_avedist_lineage.png'), dpi=300, bbox_inches='tight')

def make_heatmap_cohort_TN(distdf, adata, barplot_fn):
    distdf = distdf.astype(float)
    feature_df = make_feature_df(adata, 'cohort_TN', ['data_source', 'Tumor_Normal'])
    feature_df['Sample_Type'] = feature_df['data_source'].astype(str).map(cohort_types)
    adatavals = set(adata.obs['cohort_TN'].unique())
    sharedvals = list(adatavals & set(distdf.index))
    feature_df = feature_df.loc[sharedvals]
    distdf = distdf.loc[sharedvals, sharedvals]
    
    # 2. Define metadata for annotations (e.g., sample groups, feature types)
    type_labels = feature_df['Sample_Type']
    type_grps = feature_df['Sample_Type'].unique()
    type_colors = {t: type_palette[t] for t in sorted(type_grps)}
    cohort_grps = feature_df['data_source'].unique()
    cohort_colors = spectrum(cohort_grps, 'viridis')
    lineage_grps = feature_df['Tumor_Normal'].unique()
    lineage_colors = {t: tumor_normal_palette[t] for t in sorted(lineage_grps)}

    col_colors_df = feature_df.copy()
    col_colors_df['Sample_Type'] = col_colors_df['Sample_Type'].map(type_colors)
    col_colors_df['data_source'] = col_colors_df['data_source'].map(cohort_colors)
    col_colors_df['Tumor_Normal'] = col_colors_df['Tumor_Normal'].map(lineage_colors)
    col_colors_df.drop(columns = ['cohort_TN'], inplace=True)

    colormap = sns.color_palette("Blues")
    g = sns.clustermap(distdf, cmap=colormap, row_cluster = True, col_cluster=True, col_colors = col_colors_df )
    add_sample_count_row(g, adata.obs['cohort_TN'].value_counts().reindex(distdf.columns))
    # Column annotation legend
    place_legends(g.fig, [(type_colors, 'Sample Type'), (cohort_colors, 'Data Source'), (lineage_colors, 'Tumor/Normal')])

    # Samples per data source stacked by Tumor/Normal
    samples = adata.obs[adata.obs['cohort_TN'].isin(distdf.index)]
    make_composition_barplot(samples, 'data_source', 'Tumor_Normal', lineage_colors, 'Tumor/Normal', barplot_fn)
    return(g)

distdf = pd.read_csv(os.path.join(outdir, "median_distances_cohort_TN.csv"), index_col=0)
g = make_heatmap_cohort_TN(distdf, adata, os.path.join(outdir, 'heatmap_avedist_cohort_TN_barplot.png'))
g.savefig(os.path.join(outdir, 'heatmap_avedist_cohort_TN.png'), dpi=300, bbox_inches='tight')

def make_heatmap_cohort_lineage(distdf, adata, barplot_fn):
    distdf = distdf.astype(float)
    feature_df = make_feature_df(adata, 'cohort_lineage', ['data_source', 'lineage'])
    feature_df['Sample_Type'] = feature_df['data_source'].astype(str).map(cohort_types)
    adatavals = set(adata.obs['cohort_lineage'].unique())
    sharedvals = list(adatavals & set(distdf.index))
    feature_df = feature_df.loc[sharedvals]
    distdf = distdf.loc[sharedvals, sharedvals]
    
    # 2. Define metadata for annotations (e.g., sample groups, feature types)
    type_labels = feature_df['Sample_Type']
    type_grps = feature_df['Sample_Type'].unique()
    type_colors = {t: type_palette[t] for t in sorted(type_grps)}
    cohort_grps = feature_df['data_source'].unique()
    cohort_colors = spectrum(cohort_grps, 'viridis')
    lineage_grps = feature_df['lineage'].unique()
    lineage_colors = spectrum(lineage_grps, 'plasma')

    col_colors_df = feature_df.copy()
    col_colors_df['Sample_Type'] = col_colors_df['Sample_Type'].map(type_colors)
    col_colors_df['data_source'] = col_colors_df['data_source'].map(cohort_colors)
    col_colors_df['lineage'] = col_colors_df['lineage'].map(lineage_colors)
    col_colors_df.drop(columns = ['cohort_lineage'], inplace=True)
    col_colors_df.rename(columns={'lineage': 'Tissue Origin'}, inplace=True)

    colormap = sns.color_palette("Blues")
    g = sns.clustermap(distdf, cmap=colormap, row_cluster = True, col_cluster=True, col_colors = col_colors_df )
    add_sample_count_row(g, adata.obs['cohort_lineage'].value_counts().reindex(distdf.columns))
    # Column annotation legend
    place_legends(g.fig, [(type_colors, 'Sample Type'), (cohort_colors, 'Data Source'), (lineage_colors, 'Tissue Origin')])

    # Samples per data source stacked by lineage, for the data source x lineage groups in the heatmap
    samples = adata.obs[adata.obs['cohort_lineage'].isin(distdf.index)]
    make_composition_barplot(samples, 'data_source', 'lineage', lineage_colors, 'Tissue Origin', barplot_fn)
    return(g)

distdf = read_cohort_lineage_distances("median_distances_cohort_lineage.csv")
g = make_heatmap_cohort_lineage(distdf, adata, os.path.join(outdir, 'heatmap_avedist_cohort_lineage_barplot.png'))
g.savefig(os.path.join(outdir, 'heatmap_avedist_cohort_lineage.png'), dpi=300, bbox_inches='tight')

# The same heatmap for the top_tissues most frequent tissues (the lineages with groups in the most data sources, ties by
# number of samples) and the top_sources data sources with the most samples, at most top_tissues x top_sources groups
kept = adata.obs[adata.obs['cohort_lineage'].isin(cl_groups)]
tissue_rank = pd.DataFrame({'n_sources': kept.groupby('lineage', observed=True)['data_source'].nunique(),
                            'n_samples': kept['lineage'].value_counts()}).dropna()
tissue_rank = tissue_rank.sort_values(['n_sources', 'n_samples'], ascending=False)
top_tissue_names = [str(t) for t in tissue_rank.index[:args.top_tissues]]
top_source_names = [str(d) for d in kept['data_source'].value_counts().index[:args.top_sources]]
top_groups = kept.loc[kept['lineage'].astype(str).isin(top_tissue_names) & kept['data_source'].astype(str).isin(top_source_names),
                      'cohort_lineage'].unique()
top_groups = [g for g in distdf.index if g in set(top_groups)]
print("Top tissues: " + ", ".join(top_tissue_names) + "; top data sources: " + ", ".join(top_source_names) +
      "; " + str(len(top_groups)) + " groups")
if len(top_groups) > 1:
    top_name = 'heatmap_avedist_cohort_lineage_top' + str(args.top_tissues) + 'tissues_top' + str(args.top_sources) + 'sources'
    g = make_heatmap_cohort_lineage(distdf.loc[top_groups, top_groups], adata, os.path.join(outdir, top_name + '_barplot.png'))
    g.savefig(os.path.join(outdir, top_name + '.png'), dpi=300, bbox_inches='tight')


# # NN Categorization

nn= 5
feature_df = make_feature_df(adata, 'cohort_lineage', ['data_source', 'lineage'])
adatavals = set(adata.obs['cohort_lineage'].unique())
sharedvals = list(adatavals & set(distdf.index))
feature_df = feature_df.loc[sharedvals]
distdf = distdf.loc[sharedvals, sharedvals]
rank_df = distdf.rank(axis=0, method='average', ascending=True)
for cohlin in feature_df['cohort_lineage'].unique():
    closest = rank_df.loc[rank_df[cohlin] <= nn,:].index.tolist()
    bestlineage = feature_df.loc[closest, 'lineage'].mode()[0]
    feature_df.loc[cohlin, 'best_lineage'] = bestlineage
    feature_df.loc[cohlin, 'best_nn_cnt'] = sum(feature_df.loc[closest, 'lineage'] == bestlineage)
feature_df.drop(columns=['cohort_lineage'], inplace=True)
feature_df.to_csv(os.path.join(outdir, 'best_lineage_per_cohort_lineage_by5nn.csv'))


