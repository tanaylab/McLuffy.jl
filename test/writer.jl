# The element types of the numeric vectors, by their name in the manifest.
const TYPE_PER_NAME = Dict("uint8" => UInt8, "uint16" => UInt16, "uint32" => UInt32, "float32" => Float32)

# Decode LEB128 variable-length unsigned integers.
function decode_varints(bytes::AbstractVector{UInt8})::Vector{UInt64}
    values = UInt64[]
    value = UInt64(0)
    shift = 0
    for byte in bytes
        value |= UInt64(byte & 0x7f) << shift
        shift += 7
        if byte < 0x80
            push!(values, value)
            value = UInt64(0)
            shift = 0
        end
    end
    @test shift == 0
    return values
end

# The UMIs of all the kept genes in all the metacells, decoded from all the chunks.
function decoded_UMIs_per_gene_per_metacell(data::McLuffyData)::Matrix{UInt64}
    n_metacells = length(data.manifest["axes"]["metacell"])
    n_genes = length(data.manifest["axes"]["gene"])
    UMIs = reduce(vcat, [decode_varints(transcode(GzipDecompressor(), chunk)) for chunk in data.chunks])
    return permutedims(reshape(UMIs, n_metacells, n_genes))
end

# The numeric vectors of the small section, by axis and name.
function decoded_numeric_vectors(data::McLuffyData)::Dict{Tuple{String, String}, Vector}
    bytes = transcode(GzipDecompressor(), data.small_section)
    vector_per_key = Dict{Tuple{String, String}, Vector}()
    for vector in data.manifest["vectors"]
        if vector["type"] != "string"
            @test vector["offset"] % VECTORS_ALIGNMENT == 0
            element_type = TYPE_PER_NAME[vector["type"]]
            first_byte = vector["offset"] + 1
            last_byte = vector["offset"] + vector["length"] * sizeof(element_type)
            vector_per_key[(vector["axis"], vector["name"])] =
                ltoh.(collect(reinterpret(element_type, bytes[first_byte:last_byte])))
        end
    end
    return vector_per_key
end

# The string vectors of the manifest, by axis and name.
function decoded_string_vectors(data::McLuffyData)::Dict{Tuple{String, String}, Vector{String}}
    return Dict(
        (vector["axis"], vector["name"]) => vector["values"] for
        vector in data.manifest["vectors"] if vector["type"] == "string"
    )
end

# A small metacells data set with every input the writer reads.
function full_test_daf()::MemoryDaf
    daf = MemoryDaf(; name = "test!")
    add_axis!(daf, "gene", ["G1", "G2", "G3", "G4", "G5"])
    add_axis!(daf, "metacell", ["M1", "M2", "M3", "M4"])
    add_axis!(daf, "block", ["B1", "B2"])
    add_axis!(daf, "type", ["T1", "T2"])

    set_vector!(daf, "gene", "is_marker", [true, false, true, true, false])
    set_vector!(daf, "gene", "marker_rank", UInt32[2, 5, 3, 1, 4])
    set_vector!(daf, "gene", "is_lateral", sparse([false, false, true, true, false]))

    UMIs_per_gene_per_metacell = UInt32[
        0 1 300 7
        5 0 0 2
        70000 3 128 0
        9 127 0 11
        1 1 1 1
    ]
    total_UMIs_per_metacell = vec(sum(UMIs_per_gene_per_metacell; dims = 1))
    set_matrix!(daf, "gene", "metacell", "UMIs", UMIs_per_gene_per_metacell)
    set_matrix!(
        daf,
        "gene",
        "metacell",
        "log_linear_fraction",
        Float32.(log2.(UMIs_per_gene_per_metacell ./ transpose(total_UMIs_per_metacell) .+ 1e-5)),
    )

    set_vector!(daf, "metacell", "total_UMIs", total_UMIs_per_metacell)
    set_vector!(daf, "metacell", "n_cells", UInt32[10, 20, 30, 40])
    set_vector!(daf, "metacell", "umap_x", Float32[1.5, 2.5, 3.5, 4.5])
    set_vector!(daf, "metacell", "umap_y", Float32[-1, -2, -3, -4])
    set_vector!(daf, "metacell", "type", ["T1", "T2", "", "T1"])
    set_vector!(daf, "metacell", "block", ["B1", "B1", "B2", "B2"])

    set_vector!(daf, "block", "umap_x", Float32[2, 4])
    set_vector!(daf, "block", "umap_y", Float32[-1.5, -3.5])
    set_vector!(daf, "block", "type", ["T2", "T1"])

    set_vector!(daf, "type", "color", ["red", "blue"])
    return daf
end

# A metacells data set with only the inputs the writer requires.
function minimal_test_daf()::MemoryDaf
    daf = MemoryDaf(; name = "minimal!")
    add_axis!(daf, "gene", ["G1", "G2"])
    add_axis!(daf, "metacell", ["M1", "M2", "M3"])
    set_vector!(daf, "gene", "is_marker", [true, true])
    set_vector!(daf, "gene", "marker_rank", UInt32[1, 2])
    set_matrix!(daf, "gene", "metacell", "UMIs", sparse(UInt32[1 0 3; 0 5 6]))
    set_vector!(daf, "metacell", "total_UMIs", UInt32[5, 7, 9])
    set_vector!(daf, "metacell", "n_cells", UInt32[1, 2, 3])
    return daf
end

nested_test("writer") do
    nested_test("full") do
        daf = full_test_daf()
        UMIs_per_gene_per_metacell = get_matrix(daf, "gene", "metacell", "UMIs").array

        nested_test("default") do
            data = daf_as_mcluffy_data(daf)
            manifest = data.manifest
            @test manifest["format"] == FORMAT_NAME
            @test manifest["version"] == FORMAT_VERSION
            @test manifest["title"] == "test!"
            @test manifest["regularization"] == Float32(1e-5)
            @test length(manifest["hash"]) == 64
            @test manifest["axes"]["gene"] == ["G4", "G1", "G3"]
            @test manifest["axes"]["metacell"] == ["M1", "M2", "M3", "M4"]
            @test manifest["axes"]["block"] == ["B1", "B2"]
            @test manifest["axes"]["type"] == ["T1", "T2"]
            @test manifest["chunks"] == Dict("genes_per_chunk" => 128, "n_chunks" => 1)

            @test decoded_UMIs_per_gene_per_metacell(data) == UMIs_per_gene_per_metacell[[4, 1, 3], :]

            vector_per_key = decoded_numeric_vectors(data)
            @test sort(collect(keys(vector_per_key))) == [
                ("block", "type"),
                ("block", "umap_x"),
                ("block", "umap_y"),
                ("gene", "is_lateral"),
                ("metacell", "block"),
                ("metacell", "n_cells"),
                ("metacell", "total_UMIs"),
                ("metacell", "type"),
                ("metacell", "umap_x"),
                ("metacell", "umap_y"),
            ]
            @test vector_per_key[("metacell", "total_UMIs")] == UInt32[70015, 132, 429, 21]
            @test vector_per_key[("metacell", "n_cells")] == UInt32[10, 20, 30, 40]
            @test vector_per_key[("metacell", "umap_x")] == Float32[1.5, 2.5, 3.5, 4.5]
            @test vector_per_key[("metacell", "umap_y")] == Float32[-1, -2, -3, -4]
            @test vector_per_key[("metacell", "type")] == UInt16[0, 1, MISSING_INDEX, 0]
            @test vector_per_key[("metacell", "block")] == UInt16[0, 0, 1, 1]
            @test vector_per_key[("block", "umap_x")] == Float32[2, 4]
            @test vector_per_key[("block", "umap_y")] == Float32[-1.5, -3.5]
            @test vector_per_key[("block", "type")] == UInt16[1, 0]
            @test vector_per_key[("gene", "is_lateral")] == UInt8[1, 0, 1]

            @test decoded_string_vectors(data) == Dict(("type", "color") => ["red", "blue"])
        end

        nested_test("chunks") do
            data = daf_as_mcluffy_data(daf; genes_per_chunk = 2)
            @test data.manifest["chunks"] == Dict("genes_per_chunk" => 2, "n_chunks" => 2)
            @test decoded_UMIs_per_gene_per_metacell(data) == UMIs_per_gene_per_metacell[[4, 1, 3], :]
        end

        nested_test("n_top_markers") do
            data = daf_as_mcluffy_data(daf; n_top_markers = 2, title = "top!")
            @test data.manifest["title"] == "top!"
            @test data.manifest["axes"]["gene"] == ["G4", "G1"]
            @test decoded_UMIs_per_gene_per_metacell(data) == UMIs_per_gene_per_metacell[[4, 1], :]
            @test decoded_numeric_vectors(data)[("gene", "is_lateral")] == UInt8[1, 0]
        end

        nested_test("regularization") do
            @test_throws "the stored log_linear_fraction differs" daf_as_mcluffy_data(
                daf;
                gene_fraction_regularization = 1e-6,
            )
        end
    end

    nested_test("minimal") do
        data = daf_as_mcluffy_data(minimal_test_daf())
        @test data.manifest["axes"] == Dict("gene" => ["G1", "G2"], "metacell" => ["M1", "M2", "M3"])
        @test decoded_UMIs_per_gene_per_metacell(data) == [1 0 3; 0 5 6]
        vector_per_key = decoded_numeric_vectors(data)
        @test vector_per_key ==
              Dict(("metacell", "total_UMIs") => UInt32[5, 7, 9], ("metacell", "n_cells") => UInt32[1, 2, 3])
        @test isempty(decoded_string_vectors(data))
    end
end
