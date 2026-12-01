"""
A one-piece viewer for metacells data.

McLuffy exports a metacells data set into a single self-contained HTML file. Viewing it needs only a web browser. No
installation or server is required.
"""
module McLuffy

using Reexport

include("format.jl")
@reexport using .Format

include("writer.jl")
@reexport using .Writer

end  # module
