"""
Extract the data of a McLuffy page from a metacells data set. See [`McLuffy.Format`](@ref) for the format of the data.
"""
module Writer

export McLuffyData
export daf_as_mcluffy_data

using CodecZlib
using DataAxesFormats
using Metacells
using SHA
using TanayLabUtilities

using ..Format

"""
    struct McLuffyData
        manifest::Dict{String, Any}
        small_section::Vector{UInt8}
        chunks::Vector{Vector{UInt8}}
    end

The data of a McLuffy page, in the [`McLuffy.Format`](@ref). The `small_section` and each of the `chunks` are gzip
compressed.
"""
struct McLuffyData
    manifest::Dict{String, Any}
    small_section::Vector{UInt8}
    chunks::Vector{Vector{UInt8}}
end

# The flags of the genes which are copied to the page.
const GENE_FLAGS = ("is_lateral", "is_transcription_factor", "is_regulator", "is_skeleton", "is_forbidden")

# The name of the type of the elements of a numeric vector in the manifest.
const TYPE_NAMES = Dict(UInt8 => "uint8", UInt16 => "uint16", UInt32 => "uint32", Float32 => "float32")

"""
    daf_as_mcluffy_data(
        daf::DafReader;
        n_top_markers::Maybe{Integer} = $(DEFAULT.n_top_markers),
        genes_per_chunk::Integer = $(DEFAULT.genes_per_chunk),
        title::Maybe{AbstractString} = $(DEFAULT.title),
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
    )::McLuffyData

Extract the data of a McLuffy page from the metacells `daf` data set.

The genes of the page are the marker genes, in marker rank order. If `n_top_markers` is specified, only this number of
top marker genes is kept. Each chunk holds the UMIs of `genes_per_chunk` genes. The `title` of the page is the name of
the `daf` data set unless specified otherwise.

The `gene_fraction_regularization` is used for computing the log of the expression fractions. If the `daf` data set
contains the log of the linear fraction of the genes in the metacells, this verifies it matches this regularization.

$(CONTRACT)
"""
@computation Contract(;
    axes = [
        gene_axis(RequiredInput),
        metacell_axis(RequiredInput),
        block_axis(OptionalInput),
        type_axis(OptionalInput),
    ],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_marker_rank_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(OptionalInput),
        vector_of_is_transcription_factor_per_gene(OptionalInput),
        vector_of_is_regulator_per_gene(OptionalInput),
        vector_of_is_skeleton_per_gene(OptionalInput),
        vector_of_is_forbidden_per_gene(OptionalInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(OptionalInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        vector_of_n_cells_per_metacell(RequiredInput),
        vector_of_umap_x_per_metacell(OptionalInput),
        vector_of_umap_y_per_metacell(OptionalInput),
        vector_of_type_per_metacell(OptionalInput),
        vector_of_block_per_metacell(OptionalInput),
        vector_of_umap_x_per_block(OptionalInput),
        vector_of_umap_y_per_block(OptionalInput),
        vector_of_type_per_block(OptionalInput),
        vector_of_color_per_type(OptionalInput),
    ],
) function daf_as_mcluffy_data(
    daf::DafReader;
    n_top_markers::Maybe{Integer} = nothing,
    genes_per_chunk::Integer = 128,
    title::Maybe{AbstractString} = nothing,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_METACELLS,
)::McLuffyData
    @assert n_top_markers === nothing || n_top_markers > 0
    @assert genes_per_chunk > 0
    @assert gene_fraction_regularization > 0

    indices_of_kept_genes = get_indices_of_kept_genes(daf, n_top_markers)
    stored_UMIs_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "UMIs")
    stored_total_UMIs_per_metacell = get_vector(daf, "metacell", "total_UMIs")
    return @barrier daf::DafReader begin
        UMIs_per_metacell_per_gene = plain_array(stored_UMIs_per_metacell_per_gene)
        total_UMIs_per_metacell = plain_array(stored_total_UMIs_per_metacell)
        verify_regularization(
            daf;
            indices_of_kept_genes,
            UMIs_per_metacell_per_gene,
            total_UMIs_per_metacell,
            gene_fraction_regularization,
        )

        small_section_bytes = UInt8[]
        vectors = Dict{String, Any}[]
        add_metacell_vectors!(small_section_bytes, vectors, daf, total_UMIs_per_metacell)
        add_block_vectors!(small_section_bytes, vectors, daf)
        add_gene_vectors!(small_section_bytes, vectors, daf, indices_of_kept_genes)
        add_type_vectors!(vectors, daf)
        small_section = transcode(GzipCompressor(; level = 9), small_section_bytes)

        chunks = compress_chunks(UMIs_per_metacell_per_gene, indices_of_kept_genes, genes_per_chunk)

        manifest = Dict{String, Any}(
            "format" => FORMAT_NAME,
            "version" => FORMAT_VERSION,
            "hash" => data_hash(small_section, chunks),
            "regularization" => gene_fraction_regularization,
            "title" => something(title, daf.name),
            "axes" => axes_names(daf, indices_of_kept_genes),
            "vectors" => vectors,
            "chunks" => Dict("genes_per_chunk" => genes_per_chunk, "n_chunks" => length(chunks)),
        )

        McLuffyData(manifest, small_section, chunks)
    end
end

# The indices of the marker genes in marker rank order, possibly only the top `n_top_markers` of them.
Base.@nospecializeinfer function get_indices_of_kept_genes(
    @nospecialize(daf::DafReader),
    n_top_markers::Maybe{Integer},
)::Vector{Int}
    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    stored_marker_rank_per_gene = get_vector(daf, "gene", "marker_rank")
    return @barrier begin
        is_marker_per_gene = plain_array(stored_is_marker_per_gene)
        marker_rank_per_gene = plain_array(stored_marker_rank_per_gene)
        indices_of_markers = findall(is_marker_per_gene)
        sort!(indices_of_markers; by = gene_index -> marker_rank_per_gene[gene_index])
        if n_top_markers !== nothing && n_top_markers < length(indices_of_markers)
            resize!(indices_of_markers, n_top_markers)
        end
        indices_of_markers
    end
end

# Verify the regularization matches the stored log of the linear fractions of the kept genes, if there is one.
Base.@nospecializeinfer function verify_regularization(
    @nospecialize(daf::DafReader);
    indices_of_kept_genes::AbstractVector{<:Integer},
    UMIs_per_metacell_per_gene::AbstractMatrix{<:Integer},
    total_UMIs_per_metacell::AbstractVector{<:Integer},
    gene_fraction_regularization::AbstractFloat,
)::Nothing
    if has_matrix(daf, "metacell", "gene", "log_linear_fraction")
        stored_log_linear_fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "log_linear_fraction")
        @barrier daf::DafReader begin
            max_difference = max_log_difference(;
                log_linear_fraction_per_metacell_per_gene = plain_array(
                    stored_log_linear_fraction_per_metacell_per_gene,
                ),
                indices_of_kept_genes,
                UMIs_per_metacell_per_gene,
                total_UMIs_per_metacell,
                gene_fraction_regularization,
            )
            if max_difference > 1e-4
                error(
                    "the stored log_linear_fraction differs from the computed one by up to: $(max_difference)\n" *
                    "computed using the gene_fraction_regularization: $(gene_fraction_regularization)\n" *
                    "of the daf data: $(daf.name)",
                )
            end
        end
    end
    return nothing
end

# The maximal absolute difference between the stored and the computed log of the linear fractions of the kept genes.
function max_log_difference(;
    log_linear_fraction_per_metacell_per_gene::AbstractMatrix{<:AbstractFloat},
    indices_of_kept_genes::AbstractVector{<:Integer},
    UMIs_per_metacell_per_gene::AbstractMatrix{<:Integer},
    total_UMIs_per_metacell::AbstractVector{<:Integer},
    gene_fraction_regularization::AbstractFloat,
)::Float64
    max_difference = 0.0
    for gene_index in indices_of_kept_genes
        for metacell_index in eachindex(total_UMIs_per_metacell)
            computed_log = log2(
                UMIs_per_metacell_per_gene[metacell_index, gene_index] / total_UMIs_per_metacell[metacell_index] +
                gene_fraction_regularization,
            )
            stored_log = log_linear_fraction_per_metacell_per_gene[metacell_index, gene_index]
            max_difference = max(max_difference, abs(computed_log - stored_log))
        end
    end
    return max_difference
end

# Add the per-metacell numeric vectors to the small section.
Base.@nospecializeinfer function add_metacell_vectors!(
    small_section_bytes::Vector{UInt8},
    vectors::Vector{Dict{String, Any}},
    @nospecialize(daf::DafReader),
    total_UMIs_per_metacell::AbstractVector{<:Integer},
)::Nothing
    add_numeric_vector!(small_section_bytes, vectors, "metacell", "total_UMIs", UInt32.(total_UMIs_per_metacell))
    stored_n_cells_per_metacell = get_vector(daf, "metacell", "n_cells")
    @barrier begin
        add_numeric_vector!(
            small_section_bytes,
            vectors,
            "metacell",
            "n_cells",
            UInt32.(plain_array(stored_n_cells_per_metacell)),
        )
    end
    add_umap_vectors!(small_section_bytes, vectors, daf, "metacell")
    add_index_vector!(small_section_bytes, vectors, daf, "metacell", "type")
    add_index_vector!(small_section_bytes, vectors, daf, "metacell", "block")
    return nothing
end

# Add the per-block numeric vectors to the small section, if there are blocks.
Base.@nospecializeinfer function add_block_vectors!(
    small_section_bytes::Vector{UInt8},
    vectors::Vector{Dict{String, Any}},
    @nospecialize(daf::DafReader),
)::Nothing
    if has_axis(daf, "block")
        add_umap_vectors!(small_section_bytes, vectors, daf, "block")
        add_index_vector!(small_section_bytes, vectors, daf, "block", "type")
    end
    return nothing
end

# Add the flags of the kept genes to the small section.
Base.@nospecializeinfer function add_gene_vectors!(
    small_section_bytes::Vector{UInt8},
    vectors::Vector{Dict{String, Any}},
    @nospecialize(daf::DafReader),
    indices_of_kept_genes::AbstractVector{<:Integer},
)::Nothing
    for flag_name in GENE_FLAGS
        if has_vector(daf, "gene", flag_name)
            stored_flag_per_gene = get_vector(daf, "gene", flag_name)
            @barrier begin
                add_numeric_vector!(
                    small_section_bytes,
                    vectors,
                    "gene",
                    flag_name,
                    UInt8.(plain_array(stored_flag_per_gene)[indices_of_kept_genes]),
                )
            end
        end
    end
    return nothing
end

# Add the colors of the types, if there are any.
Base.@nospecializeinfer function add_type_vectors!(
    vectors::Vector{Dict{String, Any}},
    @nospecialize(daf::DafReader),
)::Nothing
    if has_axis(daf, "type") && has_vector(daf, "type", "color")
        stored_color_per_type = get_vector(daf, "type", "color")
        @barrier begin
            push!(
                vectors,
                Dict{String, Any}(
                    "axis" => "type",
                    "name" => "color",
                    "type" => "string",
                    "values" => collect(plain_array(stored_color_per_type)),
                ),
            )
        end
    end
    return nothing
end

# Add the UMAP coordinates of an axis to the small section, if there are any.
Base.@nospecializeinfer function add_umap_vectors!(
    small_section_bytes::Vector{UInt8},
    vectors::Vector{Dict{String, Any}},
    @nospecialize(daf::DafReader),
    axis::AbstractString,
)::Nothing
    for name in ("umap_x", "umap_y")
        if has_vector(daf, axis, name)
            stored_coordinate_per_entry = get_vector(daf, axis, name)
            @barrier begin
                add_numeric_vector!(
                    small_section_bytes,
                    vectors,
                    axis,
                    name,
                    Float32.(plain_array(stored_coordinate_per_entry)),
                )
            end
        end
    end
    return nothing
end

# Add to the small section the index of the entry of the `pointed_axis` that each entry of the `axis` points to, if
# there is such a vector and such an axis. For example, the index of the type of each metacell.
Base.@nospecializeinfer function add_index_vector!(
    small_section_bytes::Vector{UInt8},
    vectors::Vector{Dict{String, Any}},
    @nospecialize(daf::DafReader),
    axis::AbstractString,
    pointed_axis::AbstractString,
)::Nothing
    if has_axis(daf, pointed_axis) && has_vector(daf, axis, pointed_axis)
        stored_other_name_per_entry = get_vector(daf, axis, pointed_axis)
        names_of_other_entries = axis_vector(daf, pointed_axis)
        @barrier begin
            @assert length(names_of_other_entries) < MISSING_INDEX
            index_per_other_name = Dict(
                other_name => UInt16(other_index - 1) for
                (other_index, other_name) in enumerate(names_of_other_entries)
            )
            other_index_per_entry = UInt16[
                get(index_per_other_name, other_name, MISSING_INDEX) for
                other_name in plain_array(stored_other_name_per_entry)
            ]
            add_numeric_vector!(small_section_bytes, vectors, axis, pointed_axis, other_index_per_entry)
        end
    end
    return nothing
end

# Append the values of a numeric vector to the small section, at an aligned offset, and describe it in the manifest.
function add_numeric_vector!(
    small_section_bytes::Vector{UInt8},
    vectors::Vector{Dict{String, Any}},
    axis::AbstractString,
    name::AbstractString,
    values::AbstractVector{T},
)::Nothing where {T <: Union{UInt8, UInt16, UInt32, Float32}}
    n_padding_bytes = mod(-length(small_section_bytes), VECTORS_ALIGNMENT)
    append!(small_section_bytes, zeros(UInt8, n_padding_bytes))
    offset = length(small_section_bytes)
    append!(small_section_bytes, reinterpret(UInt8, htol.(Vector{T}(values))))
    push!(
        vectors,
        Dict{String, Any}(
            "axis" => axis,
            "name" => name,
            "type" => TYPE_NAMES[T],
            "offset" => offset,
            "length" => length(values),
        ),
    )
    return nothing
end

# Compress the UMIs of the kept genes into chunks of `genes_per_chunk` genes each.
function compress_chunks(
    UMIs_per_metacell_per_gene::AbstractMatrix{<:Integer},
    indices_of_kept_genes::AbstractVector{<:Integer},
    genes_per_chunk::Integer,
)::Vector{Vector{UInt8}}
    chunks = Vector{UInt8}[]
    for first_position in 1:genes_per_chunk:length(indices_of_kept_genes)
        last_position = min(first_position + genes_per_chunk - 1, length(indices_of_kept_genes))
        buffer = IOBuffer()
        for gene_index in indices_of_kept_genes[first_position:last_position]
            for UMIs in view(UMIs_per_metacell_per_gene, :, gene_index)
                write_varint(buffer, UMIs)
            end
        end
        push!(chunks, transcode(GzipCompressor(; level = 9), take!(buffer)))
    end
    return chunks
end

# Write a LEB128 variable-length unsigned integer.
function write_varint(buffer::IO, value::Integer)::Nothing
    @assert value >= 0
    remaining = UInt64(value)
    while remaining >= 0x80
        write(buffer, UInt8(remaining & 0x7f) | 0x80)
        remaining >>= 7
    end
    write(buffer, UInt8(remaining))
    return nothing
end

# The hex SHA-256 of the compressed small section followed by the compressed chunks.
function data_hash(small_section::Vector{UInt8}, chunks::Vector{Vector{UInt8}})::String
    context = SHA2_256_CTX()
    update!(context, small_section)
    for chunk in chunks
        update!(context, chunk)
    end
    return bytes2hex(digest!(context))
end

# The names of the entries of the axes of the page.
Base.@nospecializeinfer function axes_names(
    @nospecialize(daf::DafReader),
    indices_of_kept_genes::AbstractVector{<:Integer},
)::Dict{String, Vector{String}}
    names_per_axis = Dict{String, Vector{String}}(
        "gene" => names_of_entries(daf, "gene")[indices_of_kept_genes],
        "metacell" => names_of_entries(daf, "metacell"),
    )
    for axis in ("block", "type")
        if has_axis(daf, axis)
            names_per_axis[axis] = names_of_entries(daf, axis)
        end
    end
    return names_per_axis
end

# The names of the entries of an axis.
Base.@nospecializeinfer function names_of_entries(@nospecialize(daf::DafReader), axis::AbstractString)::Vector{String}
    name_per_entry = axis_vector(daf, axis)
    return @barrier begin
        collect(name_per_entry)
    end
end

end  # module
