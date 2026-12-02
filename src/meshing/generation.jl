#=
This file contains the functions required to generate test geometries. It uses the Gmsh API to generate a mesh that can then be read in and converted to a Ferrite Grid. It contains generation functions for an array of typical geomechanical test geometries, as well as generic shapes. There is no requirement that a mesh be generated using this submodule, a GMsh mesh generated directly, or a Ferrite Grid generated directly will also suffice for simulation.
=#


# Define a function that adds a rectangular base to the Gmsh model, returning the surface tag together with the boundary line tags needed to name each lateral face after extrusion.
function add_rectangular_base(length::Float64, width::Float64, mesh_size::Float64)
	half_length = length/2
	half_width = width/2
	front_left = gmsh.model.geo.addPoint(-half_length, -half_width, 0.0, mesh_size)
	front_right = gmsh.model.geo.addPoint(half_length, -half_width, 0.0, mesh_size)
	back_right = gmsh.model.geo.addPoint(half_length, half_width, 0.0, mesh_size)
	back_left = gmsh.model.geo.addPoint(-half_length, half_width, 0.0, mesh_size)

	front = gmsh.model.geo.addLine(front_left, front_right)
	right = gmsh.model.geo.addLine(front_right, back_right)
	back = gmsh.model.geo.addLine(back_right, back_left)
	left = gmsh.model.geo.addLine(back_left, front_left)

	loop = gmsh.model.geo.addCurveLoop([front, right, back, left])
	surface = gmsh.model.geo.addPlaneSurface([loop])

	return (surface = surface, front = front, right = right, back = back, left = left, front_left = front_left, front_right = front_right, back_right = back_right, back_left = back_left)
end

# Define a function that extrudes the rectangular base to create the true-triaxial specimen volume
function extrude_rectangular_surface(base_surface::Integer, height; mesh_layers::Bool, n_axial::Int, recombine::Bool)
	dim_tags = [(2, base_surface)]
	if mesh_layers
		return gmsh.model.geo.extrude(dim_tags, 0.0, 0.0, height, [n_axial], [1.0], recombine)
	end
	return gmsh.model.geo.extrude(dim_tags, 0.0, 0.0, height)
end

# Define a function that extrudes the rectangular true-triaxial base to create the specimen volume, returning the top surface, the volume, and the four named lateral surfaces.
function extrude_rectangular_specimen(base_surface::Integer, height::Float64; mesh_layers::Bool = false, n_axial::Int = 1, recombine::Bool = false)
	out_dimtags = extrude_rectangular_surface(base_surface, height; mesh_layers = mesh_layers, n_axial = n_axial, recombine = recombine)

	top_surface = out_dimtags[1][2]
	volume = out_dimtags[2][2]
	lateral_surfaces = (front = out_dimtags[3][2], right = out_dimtags[4][2], back = out_dimtags[5][2], left = out_dimtags[6][2])

	return top_surface, volume, lateral_surfaces
end

function add_rectangular_physical_groups(bottom_surface::Integer, top_surface::Integer, lateral_surfaces, volume::Integer)
	bottom_group = gmsh.model.addPhysicalGroup(2, [bottom_surface])
	gmsh.model.setPhysicalName(2, bottom_group, "bottom")

	top_group = gmsh.model.addPhysicalGroup(2, [top_surface])
	gmsh.model.setPhysicalName(2, top_group, "top")

	left_group = gmsh.model.addPhysicalGroup(2, [lateral_surfaces.left])
	gmsh.model.setPhysicalName(2, left_group, "left")

	right_group = gmsh.model.addPhysicalGroup(2, [lateral_surfaces.right])
	gmsh.model.setPhysicalName(2, right_group, "right")

	front_group = gmsh.model.addPhysicalGroup(2, [lateral_surfaces.front])
	gmsh.model.setPhysicalName(2, front_group, "front")

	back_group = gmsh.model.addPhysicalGroup(2, [lateral_surfaces.back])
	gmsh.model.setPhysicalName(2, back_group, "back")

	specimen_group = gmsh.model.addPhysicalGroup(3, [volume])
	gmsh.model.setPhysicalName(3, specimen_group, "domain")

	return nothing
end

"""
	generate_rectangular_mesh(length, width, height, mesh_size, n_length, n_width, n_height, output_file)

This is a very temporary function that generates a rectangular prism mesh by extruding a rectangular base. The length and width specify the base, the height specifies how high the prism is extruded, and the mesh_size specifies the target size of the elements. The number of elements in each direction can be specified with n_length, n_width, and n_height (the system takes the smallest value of these plus the mesh size as the characteristic length). The mesh is written to output_file, which should have a .msh extension.
"""
function generate_rectangular_mesh(length, width, height, mesh_size, n_length, n_width, n_height, output_file)
	Gmsh.initialize()
    used_mesh_size = min(length/n_length, width/n_width, mesh_size)
	try
		geometry = add_rectangular_base(length, width, used_mesh_size)
		# Extrude the base to the requested specimen height, then synchronise before naming the physical groups.
		if n_height > 1
			mesh_layers = true
		else
			mesh_layers = false
		end
		top_surface, volume, lateral_surfaces = extrude_rectangular_specimen(geometry.surface, height; mesh_layers = mesh_layers, n_axial = n_height, recombine = false)
		gmsh.model.geo.synchronize()
		add_rectangular_physical_groups(geometry.surface, top_surface, lateral_surfaces, volume)
		gmsh.model.mesh.generate(3)
		gmsh.write(output_file)
		return (output_file = output_file, boundary_names = ("bottom", "top", "left", "right", "front", "back"))
	finally
		Gmsh.finalize()
	end
end