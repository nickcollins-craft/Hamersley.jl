#=
This file contains functions for reading a mesh in from a Gmsh .msh file.
=#


"""
    read_mesh(path, domain)

Read in the Gmsh mesh found at `path` and return it as a `Ferrite.Grid`, with each physical
group of the Gmsh mesh converted to a named cell or facet set. The computational domain must
match the name given in the mesh file.

Example:
```julia
grid = read_mesh("mesh.msh", "domain")
```
"""
function read_mesh(path::AbstractString, domain::String)
    # We check that the file exists where we expect it and throw an error if it doesn't.
    if !isfile(path)
        throw(ArgumentError("No mesh file found at $path"))
    end
    # Read in the grid, and label the domain.
    grid = FerriteGmsh.togrid(String(path), domain = domain)
    return grid
end
