"""Server-tessellated Catmull-Rom protein cartoon/ribbon mesh generator.

Produces smooth, watertight, outward-oriented ``<f4``/``<u4`` triangle meshes
with per-vertex ``residueIndex`` buffers so native Swift Metal/RealityKit apps
(and custom WebGL renderers) can display publication-style helices, arrowed
beta-strands, and coil tubes without writing a client-side spline tessellator.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass

from moleculens.compute.protein.geometry import (
    BackboneSplineFrame,
    CameraPose,
    SecondaryStructure,
    Vec3,
    analyze_structure_geometry,
    vec_cross,
    vec_dot,
    vec_normalize,
    vec_scale,
    vec_sub,
)
from moleculens.compute.protein.parser import (
    ProteinAnalysisError,
    pack_float32_b64,
    pack_uint32_b64,
    parse_protein_structure,
)


@dataclass(frozen=True)
class ProteinRibbonMeshResult:
    """Packed cartoon/ribbon triangle mesh with per-vertex residueIndex LUT."""

    structure_sha256: str
    subdivisions_per_residue: int
    ring_sides: int
    segment_count: int
    vertices_b64: str  # gzipped <f4 [x0,y0,z0,...]
    normals_b64: str  # gzipped <f4 [nx0,ny0,nz0,...]
    indices_b64: str  # gzipped <u4 triangle indices
    vertex_residue_indices_b64: str  # gzipped <u4 residueIndex per vertex
    vertex_count: int
    triangle_count: int
    default_camera: CameraPose
    compute_time_ms: float


def _catmull_rom(p0: Vec3, p1: Vec3, p2: Vec3, p3: Vec3, t: float) -> Vec3:
    t2 = t * t
    t3 = t2 * t
    return tuple(
        0.5
        * (
            (2.0 * p1[i])
            + (-p0[i] + p2[i]) * t
            + (2.0 * p0[i] - 5.0 * p1[i] + 4.0 * p2[i] - p3[i]) * t2
            + (-p0[i] + 3.0 * p1[i] - 3.0 * p2[i] + p3[i]) * t3
        )
        for i in range(3)
    )  # type: ignore[return-value]


def _catmull_rom_deriv(p0: Vec3, p1: Vec3, p2: Vec3, p3: Vec3, t: float) -> Vec3:
    t2 = t * t
    return tuple(
        0.5
        * (
            (-p0[i] + p2[i])
            + 2.0 * (2.0 * p0[i] - 5.0 * p1[i] + 4.0 * p2[i] - p3[i]) * t
            + 3.0 * (-p0[i] + 3.0 * p1[i] - 3.0 * p2[i] + p3[i]) * t2
        )
        for i in range(3)
    )  # type: ignore[return-value]


def _base_profile(ss: SecondaryStructure) -> tuple[float, float]:
    """Return (half_thickness_normal, half_width_binormal) in Angstrom for SS."""
    if ss in ("H", "G", "I"):
        return (0.24, 1.05)
    if ss in ("E", "B"):
        return (0.18, 1.00)
    return (0.32, 0.32)


def generate_protein_ribbon_mesh(
    structure_content: str,
    *,
    format_hint: str | None = None,
    model_index: int = 0,
    assembly_id: str | None = None,
    subdivisions_per_residue: int = 4,
    ring_sides: int = 8,
    chain_ids: list[str] | None = None,
    prefer_gemmi: bool = True,
) -> ProteinRibbonMeshResult:
    """Generate a smooth Catmull-Rom cartoon/ribbon mesh with per-vertex residueIndex."""
    if not 2 <= subdivisions_per_residue <= 8:
        raise ProteinAnalysisError(
            "subdivisions_per_residue must be between 2 and 8",
            "invalid_parameters",
        )
    if not 6 <= ring_sides <= 16:
        raise ProteinAnalysisError("ring_sides must be between 6 and 16", "invalid_parameters")

    t0 = time.monotonic()
    structure = parse_protein_structure(
        structure_content,
        format_hint=format_hint,
        model_index=model_index,
        assembly_id=assembly_id,
        include_waters=False,
        prefer_gemmi=prefer_gemmi,
    )
    geom = analyze_structure_geometry(structure)

    allowed_chain_indices: set[int] | None = None
    if chain_ids is not None:
        allowed_set = set(chain_ids)
        allowed_chain_indices = {c.index for c in structure.chains if c.chain_id in allowed_set}

    # Group spline frames by peptide-continuous segment
    segments: dict[int, list[BackboneSplineFrame]] = {}
    for frame in geom.spline_frames:
        if allowed_chain_indices is not None and frame.chain_index not in allowed_chain_indices:
            continue
        segments.setdefault(frame.segment_index, []).append(frame)

    valid_segments = [seg for _, seg in sorted(segments.items()) if len(seg) >= 2]
    if not valid_segments:
        raise ProteinAnalysisError(
            "No continuous protein backbone segments (length >= 2) available for ribbon mesh",
            "empty_ribbon",
        )

    vertices: list[float] = []
    normals: list[float] = []
    indices: list[int] = []
    vertex_res_indices: list[int] = []

    cos_table = [math.cos(2.0 * math.pi * m / ring_sides) for m in range(ring_sides)]
    sin_table = [math.sin(2.0 * math.pi * m / ring_sides) for m in range(ring_sides)]

    for seg in valid_segments:
        n_res = len(seg)
        ca_pts = [f.ca_coord for f in seg]
        norm_pts = [f.normal for f in seg]
        ss_list = [f.secondary_structure for f in seg]

        # Phantom endpoints for smooth C1 Catmull-Rom ends
        p_head = vec_sub(vec_scale(ca_pts[0], 2.0), ca_pts[1])
        p_tail = vec_sub(vec_scale(ca_pts[-1], 2.0), ca_pts[-2])
        ext_ca = [p_head, *ca_pts, p_tail]
        ext_norm = [norm_pts[0], *norm_pts, norm_pts[-1]]

        # Identify C-terminal residue of each beta-strand (E) for arrowhead shaping
        is_strand_tip = [
            ss_list[k] == "E" and (k == n_res - 1 or ss_list[k + 1] != "E") for k in range(n_res)
        ]

        # Sample spline rings along segment
        samples: list[tuple[Vec3, Vec3, Vec3, Vec3, float, float, int]] = []
        prev_n: Vec3 | None = None

        for k in range(n_res - 1):
            p0, p1, p2, p3 = ext_ca[k], ext_ca[k + 1], ext_ca[k + 2], ext_ca[k + 3]
            n0, n1, n2, n3 = ext_norm[k], ext_norm[k + 1], ext_norm[k + 2], ext_norm[k + 3]
            r_start_idx = seg[k].residue_index
            r_end_idx = seg[k + 1].residue_index
            ht0, hw0 = _base_profile(ss_list[k])
            ht1, hw1 = _base_profile(ss_list[k + 1])

            steps = subdivisions_per_residue
            s_end = steps + 1 if k == n_res - 2 else steps
            for s in range(s_end):
                t = s / steps
                center = _catmull_rom(p0, p1, p2, p3, t)
                tang = vec_normalize(_catmull_rom_deriv(p0, p1, p2, p3, t)) or seg[k].tangent
                raw_n = _catmull_rom(n0, n1, n2, n3, t)
                proj = vec_sub(raw_n, vec_scale(tang, vec_dot(raw_n, tang)))
                unit_n = vec_normalize(proj)
                if unit_n is None:
                    if prev_n is not None:
                        unit_n = vec_normalize(
                            vec_sub(prev_n, vec_scale(tang, vec_dot(prev_n, tang)))
                        )
                    if unit_n is None:
                        ref = (0.0, 1.0, 0.0) if abs(tang[1]) < 0.85 else (1.0, 0.0, 0.0)
                        unit_n = vec_normalize(vec_cross(tang, ref)) or (0.0, 1.0, 0.0)
                if prev_n is not None and vec_dot(unit_n, prev_n) < 0.0:
                    unit_n = vec_scale(unit_n, -1.0)
                prev_n = unit_n

                # Right-handed frame: (unit_n, unit_b, tang) with unit_n x unit_b = tang
                unit_b = vec_normalize(vec_cross(tang, unit_n)) or (0.0, 0.0, 1.0)

                # Smoothly blend cross-section; flare & taper arrow on final beta-strand residue
                if is_strand_tip[k]:
                    ht = ht0 * (1.0 - t) + ht1 * t
                    hw = 1.65 * (1.0 - t) + 0.25 * t
                else:
                    blend = t * t * (3.0 - 2.0 * t)  # smoothstep
                    ht = ht0 + (ht1 - ht0) * blend
                    hw = hw0 + (hw1 - hw0) * blend

                res_owner = r_start_idx if t < 0.5 else r_end_idx
                samples.append((center, unit_n, unit_b, tang, ht, hw, res_owner))

        # Emit ring vertices
        ring_starts: list[int] = []
        for center, unit_n, unit_b, _, ht, hw, res_owner in samples:
            ring_starts.append(len(vertices) // 3)
            inv_ht = 1.0 / max(ht, 1e-4)
            inv_hw = 1.0 / max(hw, 1e-4)
            for m in range(ring_sides):
                cm = cos_table[m]
                sm = sin_table[m]
                px = center[0] + ht * cm * unit_n[0] + hw * sm * unit_b[0]
                py = center[1] + ht * cm * unit_n[1] + hw * sm * unit_b[1]
                pz = center[2] + ht * cm * unit_n[2] + hw * sm * unit_b[2]
                nx = inv_ht * cm * unit_n[0] + inv_hw * sm * unit_b[0]
                ny = inv_ht * cm * unit_n[1] + inv_hw * sm * unit_b[1]
                nz = inv_ht * cm * unit_n[2] + inv_hw * sm * unit_b[2]
                n_unit = vec_normalize((nx, ny, nz)) or unit_n
                vertices.extend((px, py, pz))
                normals.extend(n_unit)
                vertex_res_indices.append(res_owner)

        # Stitch adjacent rings with outward right-handed triangles
        for r in range(len(ring_starts) - 1):
            base0 = ring_starts[r]
            base1 = ring_starts[r + 1]
            for m in range(ring_sides):
                m_next = (m + 1) % ring_sides
                v00 = base0 + m
                v01 = base0 + m_next
                v10 = base1 + m
                v11 = base1 + m_next
                indices.extend((v00, v01, v11, v00, v11, v10))

        # Cap start ring (-tangent) and end ring (+tangent)
        c0, _, _, t0_vec, _, _, r0_owner = samples[0]
        cap_start_idx = len(vertices) // 3
        vertices.extend(c0)
        normals.extend(vec_scale(t0_vec, -1.0))
        vertex_res_indices.append(r0_owner)
        b_start = ring_starts[0]
        for m in range(ring_sides):
            m_next = (m + 1) % ring_sides
            indices.extend((cap_start_idx, b_start + m_next, b_start + m))

        c_end, _, _, t_end_vec, _, _, r_end_owner = samples[-1]
        cap_end_idx = len(vertices) // 3
        vertices.extend(c_end)
        normals.extend(t_end_vec)
        vertex_res_indices.append(r_end_owner)
        b_end = ring_starts[-1]
        for m in range(ring_sides):
            m_next = (m + 1) % ring_sides
            indices.extend((cap_end_idx, b_end + m, b_end + m_next))

    v_count = len(vertices) // 3
    t_count = len(indices) // 3

    return ProteinRibbonMeshResult(
        structure_sha256=structure.structure_sha256,
        subdivisions_per_residue=subdivisions_per_residue,
        ring_sides=ring_sides,
        segment_count=len(valid_segments),
        vertices_b64=pack_float32_b64(vertices),
        normals_b64=pack_float32_b64(normals),
        indices_b64=pack_uint32_b64(indices),
        vertex_residue_indices_b64=pack_uint32_b64(vertex_res_indices),
        vertex_count=v_count,
        triangle_count=t_count,
        default_camera=geom.default_camera,
        compute_time_ms=round((time.monotonic() - t0) * 1000.0, 2),
    )
