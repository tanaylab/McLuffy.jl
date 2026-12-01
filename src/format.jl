"""
The McLuffy data format.

A McLuffy page holds the data in three parts: a manifest, a small section, and chunks of expression data. Every binary
value is little-endian. Every index is 0-based.

The manifest is a JSON object with the fields:

| field            | value                                                                                        |
|:---------------- |:-------------------------------------------------------------------------------------------- |
| `format`         | Always [`FORMAT_NAME`](@ref).                                                                |
| `version`        | Always [`FORMAT_VERSION`](@ref).                                                             |
| `hash`           | The hex SHA-256 of the compressed small section, followed by the compressed chunks in order. |
| `regularization` | The gene fraction regularization of the log of the expression fractions.                     |
| `title`          | The title of the page.                                                                       |
| `axes`           | The names of the entries of each axis.                                                       |
| `vectors`        | A list of the per-axis properties.                                                           |
| `chunks`         | The number of genes in each chunk (`genes_per_chunk`) and the number of chunks (`n_chunks`). |

The `axes` always have `gene` and `metacell`. The genes are only the kept marker genes, in marker rank order. The
`block` and `type` axes exist only if the data has them.

Each entry of the `vectors` has an `axis`, a `name`, and a `type`. A string vector has the `type` "string", and its
`values` are given in the manifest. Any other vector has a numeric `type` (`uint8`, `uint16`, `uint32`, or `float32`),
an `offset` and a `length`. These give the location of its values in the decompressed small section. Each offset is a
multiple of [`VECTORS_ALIGNMENT`](@ref).

A vector of indices of an axis entry uses [`MISSING_INDEX`](@ref) when there is no entry. For example, this is the type
of a metacell that has no type.

The small section is a single gzip stream holding all the numeric vectors.

Each chunk is a gzip stream holding the UMIs of `genes_per_chunk` genes (the last chunk may hold fewer). Chunk number
`k` holds the genes `k * genes_per_chunk` up to `(k + 1) * genes_per_chunk - 1`. For each gene in turn, the chunk holds
its UMIs in each of the metacells, in the order of the metacells axis. Each number is a LEB128 variable-length unsigned
integer.
"""
module Format

export FORMAT_NAME
export FORMAT_VERSION
export MISSING_INDEX
export VECTORS_ALIGNMENT

"""
The value of the `format` field of the manifest.
"""
const FORMAT_NAME = "mcluffy"

"""
The value of the `version` field of the manifest.
"""
const FORMAT_VERSION = 1

"""
The value of an index vector entry when there is no axis entry to point to.
"""
const MISSING_INDEX = 0xffff

"""
Each vector in the small section starts at an offset which is a multiple of this. This allows the page to view the
values in place.
"""
const VECTORS_ALIGNMENT = 8

end  # module
