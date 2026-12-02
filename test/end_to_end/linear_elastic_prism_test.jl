#=
This file performs an end-to-end test of the most simple model, a linear elastic material on
a simple rectangular prism geometry.
=#

using Hamersley

# Specify the geometry and mesh parameters
length = 1.0
width = 1.0
height = 2.0
n_length = 5
n_width = 5
n_height = 10
mesh_size = 0.1


# Specify the save path for the mesh file (in this directory)
mesh_file_path = joinpath(@__DIR__, "linear_elastic_prism.msh")

Hamersley.Meshing.generate_rectangular_mesh(
    length, width, height, mesh_size, n_length, n_width, 
    n_height, mesh_file_path,
    )

# Now, the mesh has to be read in.
grid = Hamersley.Meshing.read_mesh(mesh_file_path, "domain")

