'''
File to study and practice scanpy. Using materials mostly from various youtube videos and GPT.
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

import anndata as ad

# Data retrieval
import pooch

import scanpy as sc
    