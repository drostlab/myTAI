# Convert SingleCellExperiment to Single-Cell PhyloExpressionSet

Convert a SingleCellExperiment (including monocle3 cell_data_set) into a
ScPhyloExpressionSet.

## Usage

``` r
ScPhyloExpressionSet_from_sce(
  sce,
  strata,
  assay_name = "counts",
  groups_column = NULL,
  name = "Single-Cell PhyloExpressionSet",
  ...
)
```

## Arguments

- sce:

  A SingleCellExperiment object

- strata:

  Factor vector of phylostratum assignments for each gene

- assay_name:

  Character string specifying which assay to use (default: "counts")

- groups_column:

  Character string specifying which colData column to use for grouping

- name:

  A character string naming the dataset

- ...:

  Additional arguments passed to ScPhyloExpressionSet_from_matrix

## Value

A ScPhyloExpressionSet object
