#=
This file contains the meshing submodule. Gmsh and FerriteGmsh are only called in this
submodule (to save importing them where it's not necessary). The submodule generates
`Ferrite.Grid`s with named cell and facet sets, as well as the computational domain. Meshes
don't have to be generated with this submodule, if Gmsh is used directly to create a mesh
that can be equally-well read in by this submodule.
=#


"""
    Hamersley.Meshing

Mesh reading and generation, returning Ferrite grids with named cell and facet sets. This
is the only part of Hamersley that depends on Gmsh.
"""
module Meshing

using Ferrite: Ferrite
using FerriteGmsh: FerriteGmsh
using Gmsh: Gmsh, gmsh

import ..Hamersley: not_yet_implemented

include("reading.jl")
include("generation.jl")

export read_mesh, generate_rectangular_mesh

end
