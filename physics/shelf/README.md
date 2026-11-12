# The shelf

Templates that turn a continuous Lagrangian or residual into a discrete one under an assumed context, so that a program states its fields, its laws and its Lagrangian, calls `minimize`, and reads the rest by name.

- **What earns a template:** a context whose choices must agree, stated as a type whose components pair them, so that a program cannot state one without the other. A line that the library's own objects already state, such as a field of zeros discretized (`continuous_field(omega, [0.0_dp, 0.0_dp]) % discretize(omega_h)`), is no template.
- **The code's catalogue:** `shelf.f90`, one section a context, each implemented by a submodule.
- **The organization and a picture of each template:** https://claude.ai/artifact/YBWA7LuuwDeRQdkeK1vbZf (Code Organization Shelves).
- **The build:** after a program's first target, `include ../shelf/shelf.mk`, then add `$(SHELF)` to its modules.

| Section | Submodule | Type |
|---|---|---|
| BODY MESH | `meshes.f90` | `body_mesh(method, body, lower_corner, upper_corner, degree, cells)`, with `% points` and `% shape_functions`: an elastic body's box meshed by a method, the points paired with the shape functions by the order of the body's law |
