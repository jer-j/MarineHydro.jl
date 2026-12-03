module MarineHydroPyCallExt

using MarineHydro
using MarineHydro: Mesh, StaticArraysMesh, GeometryAD
using PyCall
using StaticArrays: SVector

function MarineHydro.example_mesh_from_capytaine(resolution=4)
    cpt = pyimport("capytaine")
    resolution = (resolution, resolution)
    return cpt.mesh_sphere(radius=1.0, center=(0, 0, 0), resolution=resolution, name="floating sphere").immersed_part()
end

function MarineHydro.Mesh(mesh::PyObject)
    return Mesh(
        mesh.vertices, mesh.faces,
        mesh.faces_centers, mesh.faces_normals, mesh.faces_areas, mesh.faces_radiuses, mesh.nb_vertices, mesh.nb_faces
    )
end

function MarineHydro.StaticArraysMesh(mesh::PyObject)
    return StaticArraysMesh(
        [SVector(v[1], v[2], v[3]) for v in eachrow(mesh.vertices)],
        [SVector(f[1], f[2], f[3], f[4]) .+ 1 for f in eachrow(mesh.faces)],
        [SVector(c[1], c[2], c[3]) for c in eachrow(mesh.faces_centers)],
        [SVector(n[1], n[2], n[3]) for n in eachrow(mesh.faces_normals)],
        mesh.faces_areas,
        mesh.faces_radiuses,
        mesh.nb_vertices,
        mesh.nb_faces
    )
end

GeometryAD._as_mesh(m::PyObject) = GeometryAD._as_mesh(Mesh(m))
GeometryAD._fd_geom(m::PyObject) = GeometryAD._as_mesh(m)

function GeometryAD._capytaine_sphere(radius::Float64, center::NTuple{3,Float64}, resolution::NTuple{2,Int})
    cpt = pyimport("capytaine")
    raw = cpt.mesh_sphere(name="sphere", radius=radius, center=center, resolution=resolution).immersed_part()
    return Mesh(raw)
end

end # module MarineHydroPyCallExt
