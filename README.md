# McLuffy - A one-piece viewer for metacells data

## Status

Under development. Nothing works yet.

## Motivation

The goals of this are:

  - Export a metacells data set into a single self-contained HTML file. Viewing it needs only a web browser. There's
    nothing to install, and no server is needed.

  - Show the graphs worth looking at: UMAP, gene-gene scatter, genes heatmap, and differential expression.

  - Allow editing each graph in the browser, similarly to the
    [metacellswidgets](https://github.com/tanaylab/metacellswidgets) editor.

  - Keep the graph configuration in the URL, so a link shows the same graph.

  - Load fast. The page should show a graph as soon as the data it needs arrives, without waiting for the rest.

  - Show exact values. Hovering over a point shows the same value the metacells repository holds.

Non-goals are:

  - Provide an analysis environment. The page is a read-only view of the data.

  - Provide "every" graph type and/or feature.

See the [v0.1.0 documentation](https://tanaylab.github.io/McLuffy.jl/v0.1.0) for details.

## Architecture

The exporter reads a metacells data set. This is either a [Daf](https://github.com/tanaylab/DataAxesFormats.jl)
repository following the [Metacells.jl](https://github.com/tanaylab/Metacells.jl) contracts, or an `h5ad` file created
by the older Python metacells package. It writes a single HTML file.

The file contains a JSON manifest, the per-metacell data, and the expression data. The expression data is the UMIs of
the marker genes. It is split into chunks of genes, ordered by marker rank. The page computes everything else from
these, including the expression fractions, the per-block data, and the gene-gene correlations. The page decodes each
chunk only when a graph needs it.

The page uses [Plotly](https://plotly.com/javascript/) to draw the graphs. By default Plotly is embedded in the file, so
the page works offline. Alternatively, the page can load Plotly from a CDN, which makes the file smaller.

Several pages showing the same data share the work of decoding it and computing derived results, where the browser
allows this.

## Installation

Just `Pkg.add("McLuffy")`, like installing any other Julia package. Viewing an exported page needs only a web browser.

## License (MIT)

See [LICENSE.md](LICENSE.md).
