'''
File to study and practice scanpy. Using materials mostly from various youtube videos and GPT.
Project is under "AI Driven" as the idea was not original nor did I come up with this, this is purely for practice.
Code is currently being handwritten, therefore I may move it to outside of "AI Driven" and put it in another subsection to differentiate other vibecoded projects in the future.
Purpose: Hands-on practice scRNA-seq analysis.
Go-to scRNA analysis package for python
"Pretty similar to seurat but it's in python" -  Faster than seurat on big datasets
https://www.youtube.com/watch?v=5HuOGZEu2HY
https://scanpy-tutorials.readthedocs.io/en/latest/pbmc3k.html
https://www.youtube.com/watch?v=HUGuHf6M0yg&list=PL4rcQcNPLZxWQQH7LlRBMkAo5NWuHX1e3
'''
# Preprocessing and Clustering
# Core scverse libraries
from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
#Preprocessing and clustering 3k PBMCs (legacy workflow)
# Scanpy would allow to reproduce most of Seurat’s guided clustering tutorial [Satija et al., 2015].
#The data consist of 3k PBMCs from a Healthy Donor and are freely available from 10x Genomics
sc.settings.verbosity = 0  # verbosity: errors (0), warnings (1), info (2), hints (3) show the most info
sc.set_figure_params(dpi=80, facecolor="white") #plot settings
sc.logging.print_header() #prints the Scanpy / AnnData versions you're running
results_file = "write/pbmc3k.h5ad"  # the file that will store the analysis results

adata = sc.read_10x_mtx(
    "data/filtered_gene_bc_matrices/hg19/",  # the directory with the `.mtx` file
    var_names="gene_symbols",  # use gene symbols for the variable names (variables-axis index)
    cache=True,  # write a cache file for faster subsequent reading
)

# print(adata)
#December 7: Look at this tutorial: https://scanpy.scverse.org/en/1.11.x/tutorials/basics/clustering-2017.html
#Note to read documentation on annedata
adata.var_names_make_unique()

#-------------------------------------------------------- Preprocessing -------------------------------------------------------- 
# Show those genes that yield the highest fraction of counts in each single cell, across all cells.
# sc.pl.highest_expr_genes(adata, n_top = 30) # n_top = how many genes you could show, you could go for max genes

#basic filtering:
sc.pp.filter_cells(adata, min_genes=200)  # this does nothing, in this specific case
sc.pp.filter_genes(adata, min_cells=3)
print(adata)

'''
Cells stayed at 2,700. That is the filter_cells(min_genes=200) line doing nothing, exactly like the tutorial comment says. 
Every cell already had at least 200 genes detected, so no cell was removed.
Genes dropped from 32,738 to 13,714. That is filter_genes(min_cells=3) removing 19,024 genes that were detected in fewer than 3 cells.
Those genes are too rare to help separate cell types.
Also gained two columns. obs: 'n_genes' is how many genes were detected in each cell. var: 'n_cells' is how many cells each gene was detected in.
'''
# pp.calculate_qc_metrics

# annotate the group of mitochondrial genes as "mt"
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

sc.pl.violin(
    adata,
    ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
    jitter=0.4,
    multi_panel=True,
)

'''
The vertical axis is the value. Each black dot is one cell. The blue shape is the distribution. Where the blue shape is wide, many cells have that value. Where it is thin, few cells have that value. 
It is mirrored on both sides just for looks, which is why it resembles a violin. 

n_genes_by_counts is genes detected per cell. Most cells sit around 700 to 900 genes, where the violin is widest.
 A thin tail stretches up past 2,500 genes. Those high cells may be doublets, meaning two cells captured together.

total_counts is total counts per cell. Most cells sit around 2,000 counts.
 A thin tail stretches up to about 16,000. Again, very high cells are suspicious.

pct_counts_mt is mitochondrial percentage. Most cells sit around 1% to 3%.
 A thin tail goes above 5%, up past 20%. Those are the likely damaged cells from the Lun quote.

So the plot's job is choosing cutoffs. You keep the fat normal body of each violin. You cut the thin bad tails.
 Next step in the tutorial does exactly that: keep 200 to 2,500 genes, and mitochondrial percentage below 5.
'''

# Remove cells that have too many mitochondrial genes expressed or too many total counts:
fig, axs = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
sc.pl.scatter(adata, x="total_counts", y="pct_counts_mt", show=False, ax=axs[0])
sc.pl.scatter(adata, x="total_counts", y="n_genes_by_counts", show=False, ax=axs[1])

