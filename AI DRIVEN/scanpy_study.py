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

print(adata)
#December 7: Look at this tutorial: https://scanpy.scverse.org/en/1.11.x/tutorials/basics/clustering-2017.html