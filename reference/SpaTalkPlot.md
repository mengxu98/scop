# Plot stored SpaTalk results

Plot a stored SpaTalk communication result without rerunning the
analysis.

## Usage

``` r
SpaTalkPlot(
  object,
  result.name = NULL,
  plot_type = c("network", "bubble", "pathway", "tf"),
  theme_use = "theme_scop",
  theme_args = list(),
  ...
)
```

## Arguments

- object:

  A \`Seurat\` object with SpaTalk results.

- result.name:

  Stored SpaTalk result name.

- plot_type:

  Network, ligand-receptor bubble, pathway bubble, or receptor-TF view.
  When the backend does not label interactions by pathway, the pathway
  view uses exact directed ligand-to-receptor edges in the stored
  pathway annotation. It shows the associated interaction scores, not an
  independent statistical test of pathway activity.

- theme_use, theme_args:

  Theme name or function, plus extra theme arguments. Applied to every
  plot type, including the delegated CCC views.

- ...:

  Arguments passed to other functions.

## Value

A \`ggplot\` or compatible plot object.
