"""Portable triangle mesh extraction for pocket cavities and protein surfaces.

Uses ``numpy`` + ``scikit-image`` Marching Cubes when available and falls back
to a deterministic pure-Python Surface Nets isosurface extractor so smooth,
watertight ``<f4``/``<u4`` meshes are always generated and testable.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Literal

from moleculens.compute.protein.geometry import Vec3, vec_cross, vec_norm, vec_sub
from moleculens.compute.protein.parser import pack_float32_b64, pack_uint32_b64

MeshBackend = Literal["marching_cubes", "surface_nets"]

# 12 edges of a unit voxel cell, indexed by corner bitmask (x + 2*y + 4*z)
_CUBE_EDGES: tuple[tuple[int, int], ...] = (
    (0, 1),
    (2, 3),
    (4, 5),
    (6, 7),
    (0, 2),
    (1, 3),
    (4, 6),
    (5, 7),
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7),
)

_CORNER_OFFSETS: tuple[tuple[int, int, int], ...] = (
    (0, 0, 0),
    (1, 0, 0),
    (0, 1, 0),
    (1, 1, 0),
    (0, 0, 1),
    (1, 0, 1),
    (0, 1, 1),
    (1, 1, 1),
)


@dataclass(frozen=True)
class ExtractedMesh:
    """Smooth triangle mesh encoded in little-endian Float32/UInt32 gzipped base64."""

    backend: MeshBackend
    vertices_b64: str
    normals_b64: str
    indices_b64: str
    vertex_count: int
    triangle_count: int
    vertex_positions: tuple[Vec3, ...]


def _compute_smooth_normals(
    vertices: list[Vec3],
    triangles: list[tuple[int, int, int]],
) -> list[Vec3]:
    nx = [0.0] * len(vertices)
    ny = [0.0] * len(vertices)
    nz = [0.0] * len(vertices)

    for i0, i1, i2 in triangles:
        p0 = vertices[i0]
        p1 = vertices[i1]
        p2 = vertices[i2]
        fn = vec_cross(vec_sub(p1, p0), vec_sub(p2, p0))
        for idx in (i0, i1, i2):
            nx[idx] += fn[0]
            ny[idx] += fn[1]
            nz[idx] += fn[2]

    normals: list[Vec3] = []
    for i in range(len(vertices)):
        mag = math.sqrt(nx[i] * nx[i] + ny[i] * ny[i] + nz[i] * nz[i])
        if mag > 1e-12:
            normals.append((nx[i] / mag, ny[i] / mag, nz[i] / mag))
        else:
            normals.append((0.0, 0.0, 1.0))
    return normals


def _extract_surface_nets(
    field: list[float],
    shape: tuple[int, int, int],
    origin: Vec3,
    spacing: Vec3,
    level: float = 0.0,
) -> ExtractedMesh | None:
    """Extract a smooth, outward-oriented dual-grid Surface Nets mesh."""
    nx, ny, nz = shape
    if nx < 2 or ny < 2 or nz < 2:
        return None
    sy = nz
    sx = ny * nz
    ox, oy, oz = origin
    dx, dy, dz = spacing

    def _val(i: int, j: int, k: int) -> float:
        return field[i * sx + j * sy + k] - level

    # 1. Create one interpolated vertex inside every active sign-changing voxel cell
    cell_to_vert: dict[int, int] = {}
    vertices: list[Vec3] = []
    cy_stride = nz - 1
    cx_stride = (ny - 1) * cy_stride

    for i in range(nx - 1):
        for j in range(ny - 1):
            for k in range(nz - 1):
                cvals = (
                    _val(i, j, k),
                    _val(i + 1, j, k),
                    _val(i, j + 1, k),
                    _val(i + 1, j + 1, k),
                    _val(i, j, k + 1),
                    _val(i + 1, j, k + 1),
                    _val(i, j + 1, k + 1),
                    _val(i + 1, j + 1, k + 1),
                )
                neg_count = sum(1 for v in cvals if v < 0.0)
                if neg_count == 0 or neg_count == 8:
                    continue

                sum_x = sum_y = sum_z = 0.0
                crossings = 0
                for a, b in _CUBE_EDGES:
                    va, vb = cvals[a], cvals[b]
                    if (va < 0.0) == (vb < 0.0):
                        continue
                    denom = va - vb
                    t = 0.5 if abs(denom) < 1e-12 else va / denom
                    t = max(0.0, min(1.0, t))
                    oa = _CORNER_OFFSETS[a]
                    ob = _CORNER_OFFSETS[b]
                    sum_x += oa[0] + t * (ob[0] - oa[0])
                    sum_y += oa[1] + t * (ob[1] - oa[1])
                    sum_z += oa[2] + t * (ob[2] - oa[2])
                    crossings += 1

                if crossings == 0:
                    continue
                inv_c = 1.0 / crossings
                vx = ox + (i + sum_x * inv_c) * dx
                vy = oy + (j + sum_y * inv_c) * dy
                vz = oz + (k + sum_z * inv_c) * dz
                cell_id = i * cx_stride + j * cy_stride + k
                cell_to_vert[cell_id] = len(vertices)
                vertices.append((vx, vy, vz))

    if not vertices:
        return None

    def _cid(ci: int, cj: int, ck: int) -> int | None:
        return cell_to_vert.get(ci * cx_stride + cj * cy_stride + ck)

    triangles: list[tuple[int, int, int]] = []

    def _emit_quad(
        v0: int | None, v1: int | None, v2: int | None, v3: int | None, flip: bool
    ) -> None:
        if v0 is None or v1 is None or v2 is None or v3 is None:
            return
        q = (v0, v3, v2, v1) if flip else (v0, v1, v2, v3)
        # Emit two triangles if non-degenerate
        for a, b, c in ((q[0], q[1], q[2]), (q[0], q[2], q[3])):
            if a != b and b != c and a != c:
                fn = vec_cross(vec_sub(vertices[b], vertices[a]), vec_sub(vertices[c], vertices[a]))
                if vec_norm(fn) > 1e-12:
                    triangles.append((a, b, c))

    # 2. Emit outward-facing quads across every sign-changing interior grid edge
    for i in range(nx - 1):
        for j in range(1, ny - 1):
            for k in range(1, nz - 1):
                v_neg = _val(i, j, k) < 0.0
                v_pos = _val(i + 1, j, k) < 0.0
                if v_neg != v_pos:
                    _emit_quad(
                        _cid(i, j - 1, k - 1),
                        _cid(i, j, k - 1),
                        _cid(i, j, k),
                        _cid(i, j - 1, k),
                        flip=not v_neg,
                    )

    for i in range(1, nx - 1):
        for j in range(ny - 1):
            for k in range(1, nz - 1):
                v_neg = _val(i, j, k) < 0.0
                v_pos = _val(i, j + 1, k) < 0.0
                if v_neg != v_pos:
                    _emit_quad(
                        _cid(i - 1, j, k - 1),
                        _cid(i - 1, j, k),
                        _cid(i, j, k),
                        _cid(i, j, k - 1),
                        flip=not v_neg,
                    )

    for i in range(1, nx - 1):
        for j in range(1, ny - 1):
            for k in range(nz - 1):
                v_neg = _val(i, j, k) < 0.0
                v_pos = _val(i, j, k + 1) < 0.0
                if v_neg != v_pos:
                    _emit_quad(
                        _cid(i - 1, j - 1, k),
                        _cid(i, j - 1, k),
                        _cid(i, j, k),
                        _cid(i - 1, j, k),
                        flip=not v_neg,
                    )

    if not triangles:
        return None

    normals = _compute_smooth_normals(vertices, triangles)
    flat_v = [c for p in vertices for c in p]
    flat_n = [c for n in normals for c in n]
    flat_i = [idx for tri in triangles for idx in tri]

    return ExtractedMesh(
        backend="surface_nets",
        vertices_b64=pack_float32_b64(flat_v),
        normals_b64=pack_float32_b64(flat_n),
        indices_b64=pack_uint32_b64(flat_i),
        vertex_count=len(vertices),
        triangle_count=len(triangles),
        vertex_positions=tuple(vertices),
    )


def _extract_marching_cubes(
    field: list[float],
    shape: tuple[int, int, int],
    origin: Vec3,
    spacing: Vec3,
    level: float = 0.0,
) -> ExtractedMesh | None:
    """Fast Cython Marching Cubes extraction via numpy + scikit-image."""
    import numpy as np
    from skimage import measure

    arr = np.asarray(field, dtype=np.float32).reshape(shape)
    if float(arr.min()) >= level or float(arr.max()) <= level:
        return None

    try:
        verts, faces, normals_mc, _ = measure.marching_cubes(  # type: ignore[no-untyped-call]
            arr,
            level=level,
            spacing=spacing,
            allow_degenerate=False,
        )
    except (ValueError, RuntimeError):
        return None

    if len(verts) == 0 or len(faces) == 0:
        return None

    origin_arr = np.asarray(origin, dtype=np.float64)
    verts_world = verts.astype(np.float64) + origin_arr

    # Recompute clean area-weighted unit normals
    v0 = verts_world[faces[:, 0]]
    v1 = verts_world[faces[:, 1]]
    v2 = verts_world[faces[:, 2]]
    face_normals = np.cross(v1 - v0, v2 - v0)
    normals = np.zeros_like(verts_world)
    for col in range(3):
        np.add.at(normals, faces[:, col], face_normals)
    norms = np.linalg.norm(normals, axis=1, keepdims=True)
    norms = np.where(norms > 1e-12, norms, 1.0)
    normals = normals / norms

    # Ensure normals agree with marching_cubes outward gradient direction
    if float(np.sum(normals * normals_mc)) < 0.0:
        faces = faces[:, [0, 2, 1]]
        normals = -normals

    flat_v = verts_world.astype(np.float32).ravel().tolist()
    flat_n = normals.astype(np.float32).ravel().tolist()
    flat_i = faces.astype(np.uint32).ravel().tolist()
    vert_positions = tuple((float(p[0]), float(p[1]), float(p[2])) for p in verts_world)

    return ExtractedMesh(
        backend="marching_cubes",
        vertices_b64=pack_float32_b64(flat_v),
        normals_b64=pack_float32_b64(flat_n),
        indices_b64=pack_uint32_b64(flat_i),
        vertex_count=len(verts_world),
        triangle_count=len(faces),
        vertex_positions=vert_positions,
    )


def extract_isosurface_mesh(
    field: list[float],
    shape: tuple[int, int, int],
    origin: Vec3,
    spacing: Vec3,
    *,
    level: float = 0.0,
    prefer_marching_cubes: bool = True,
) -> ExtractedMesh | None:
    """Extract a smooth triangle mesh from a flat C-order 3D scalar field."""
    if prefer_marching_cubes:
        try:
            import numpy as _np  # noqa: F401
            from skimage import measure as _measure  # noqa: F401

            return _extract_marching_cubes(field, shape, origin, spacing, level=level)
        except ImportError:
            pass
    return _extract_surface_nets(field, shape, origin, spacing, level=level)
