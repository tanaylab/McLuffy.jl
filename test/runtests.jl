using McLuffy

using CodecZlib
using DataAxesFormats
using Documenter
using NestedTests
using SparseArrays
using Test

test_prefixes(ARGS)
abort_on_first_failure(true)

nested_test("doctests") do
    DocMeta.setdocmeta!(McLuffy, :DocTestSetup, :(using McLuffy); recursive = true)
    return doctest(McLuffy; manual = false)
end

include("writer.jl")

run_nested_tests()
