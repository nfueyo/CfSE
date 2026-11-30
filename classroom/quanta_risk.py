#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
quanta_risk.py
==============

Air age, quanta concentration and airborne-contagion risk computed from a
*frozen*, steady-state velocity field produced by ANSYS Fluent.

This script reproduces, in plain Python (NumPy + SciPy), the methodology of

    N. Fueyo, A. Cubero, G. Güemes,
    "Transmission Risk of Airborne Diseases Indoors Using CFD:
     Application to COVID-19", Indoor Air (draft, January 2021).

In the paper the scalar transport equations were solved inside Fluent as
User Defined Scalars (UDS). Here the *same* equations are discretised with the
finite-volume method directly on the Fluent mesh, reusing the velocity field
(more precisely, the face mass fluxes) and the turbulent viscosity that Fluent
computed. This is exactly the "solution strategy for steady state flows" of
Section 2.4 of the paper: solve the flow once, then transport the scalars on
the frozen flow field.

-------------------------------------------------------------------------------
WHAT IS COMPUTED  (equation numbers refer to the paper)
-------------------------------------------------------------------------------

1. Local mean age of air  a(x)  [s]                               (Eq. 3)

        div(v a) - div(Gamma_a grad a) = 1,      Gamma_a = nu_t / Sc_a

   with a = 0 where fresh air enters, zero normal gradient elsewhere.
   Sc_a = 1 (the paper's choice: "age is merely an indicator").

2. Quanta concentration  q(x, t)  [quanta/m^3]                    (Eq. 4)

        dq/dt + div(v q) - div(D_q grad q) = -k_c q + S_q

   S_q is the quanta emission of the infectious person (spread uniformly over
   the cells of his/her head zone), reduced by the exhalation efficiency of
   the mask: S_q = E_q (1 - eta_ex) / V_head.  D_q = nu_t / Sc_t, Sc_t = 0.8.
   The room is initially virus-free, q(x, 0) = 0, and the equation is
   integrated in time (implicit Euler) up to t_end (default 50 min).

   NOTE: Eq. 4 in the draft is printed with "+ div(D_q grad q)" on the left
   hand side. The physically correct sign of the diffusion term on the LHS is
   minus (or plus on the RHS). The code uses the correct sign.

3. Probability of infection  R(x, t)  [-]

   a) Transient ("exact") estimate, computed recursively along the time
      integration with Eq. 8 of the paper:

        R^n = 1 - (1 - R^{n-1}) exp[-(1 - eta_in) I q^n dt]

   b) Steady-state ("conservative") estimate, Eq. 6:

        R_st = 1 - exp[-(1 - eta_in) I q_st t_end]

      where q_st is the steady solution of Eq. 4. Both are written out, so
      students can compare them (as the paper does in Section 4 / Fig. 7).

4. The zero-dimensional (well-mixed box) model of Section 2.5 (Eqs. 9-14) is
   also evaluated, using the room volume and ventilation flow rate measured
   on the CFD mesh, and printed for comparison (paper: CFD/0D ratio ~ 10 for
   the most exposed student).

-------------------------------------------------------------------------------
INPUT
-------------------------------------------------------------------------------

Fluent "Common Fluids Format" files (HDF5), written by Fluent 2020 R1 and later
with  File > Write > Case & Data  (the default format):

    room.cas.h5   mesh (nodes, faces, cells, zones)
    room.dat.h5   solution (we need the face mass flux SV_FLUX, or the cell
                  velocities SV_U/SV_V/SV_W, and the turbulent viscosity
                  SV_MU_T or the turbulence variables k / omega / epsilon)

-------------------------------------------------------------------------------
OUTPUT  (in --outdir, default ./results)
-------------------------------------------------------------------------------

    <prefix>.ip              Fluent interpolation file (version 3, ASCII) with
                             all the scalar fields at the cell centroids.
                             See "IMPORTING INTO FLUENT" below.
    <prefix>_cells.csv       Same data as a CSV table (x, y, z, fields...)
                             for ParaView, Excel, pandas, ...
    <prefix>_heads.csv       Volume-averaged values in every head zone
                             (i.e. the risk of every student).
    <prefix>_summary.txt     Run parameters, 0D comparison, quanta balance.
    <prefix>_<field>.png     (only with --png) contours at head height.

Fields written (names in the .ip file, configurable with --ip-names):

    air_age           uds-0-scalar   [s]
    quanta            uds-1-scalar   [quanta/m^3]  at t = t_end
    risk              uds-2-scalar   [-]           at t = t_end, Eq. 8
    quanta_steady     uds-3-scalar   [quanta/m^3]  steady state
    risk_steady       uds-4-scalar   [-]           Eq. 6

-------------------------------------------------------------------------------
IMPORTING INTO FLUENT
-------------------------------------------------------------------------------

Interpolation files can only fill variables that already exist in the case,
so before reading the .ip file:

  1. Read the case & data (room.cas.h5 / room.dat.h5).
  2. User-Defined > Scalars... : Number of User-Defined Scalars = 5
     (set "Flux Function" to none and do NOT solve them: in
     Solution > Controls > Equations untick the user scalars).
  3. File > Interpolate... > "Read and Interpolate", choose the .ip file,
     select the fields and the cell zones, press Interpolate.
     (Because the points are the cell centroids of the same mesh, the
     interpolation is essentially a one-to-one copy.)
  4. Contours of "User Defined Scalars..." > Scalar-0 ... Scalar-4.

  ASSUMPTION / CHECK: the field names that Fluent expects for user scalars
  are written as "uds-0-scalar", "uds-1-scalar", ... If your Fluent version
  uses different names, list them with the TUI command
        display/contour   (then press <Enter> at the "contours of>" prompt)
  and pass them with  --ip-names name0,name1,name2,name3,name4 .
  (If you prefer User-Defined Memory, allocate 5 UDMs and use
  --ip-names udm-0,udm-1,udm-2,udm-3,udm-4 .)

-------------------------------------------------------------------------------
USAGE EXAMPLES
-------------------------------------------------------------------------------

    python quanta_risk.py room.cas.h5 room.dat.h5
    python quanta_risk.py room.cas.h5 room.dat.h5 --png
    python quanta_risk.py room.cas.h5 room.dat.h5 --virus SARS-CoV-1 --time 120
    python quanta_risk.py room.cas.h5 room.dat.h5 --source-zone part-cabeza_alumno.25
    python quanta_risk.py room.cas.h5 room.dat.h5 --no-masks --emission 10
    python quanta_risk.py --list-viruses
    python quanta_risk.py room.cas.h5 --list-zones

In VS Code: open the folder, select a Python interpreter that has numpy,
scipy, h5py and matplotlib, and either run from the terminal as above or add
a launch.json configuration with "args": ["room.cas.h5", "room.dat.h5", "--png"].

Requirements:  python >= 3.9, numpy, scipy, h5py, matplotlib (only for --png)
               pip install numpy scipy h5py matplotlib

-------------------------------------------------------------------------------
MAIN ASSUMPTIONS  (search the code for "ASSUMPTION" to find each one)
-------------------------------------------------------------------------------

 A1  Isothermal, constant-density air (as in the paper). Volumetric fluxes are
     obtained as (mass flux)/rho.
 A2  Turbulent diffusivity D = nu_t/Sc_t plus a small laminar contribution
     nu/Sc_lam (Sc_lam = 1) so that the diffusivity never vanishes.
 A3  First-order upwind convection and orthogonal-only diffusion (no
     non-orthogonal correction). The paper used first order for the quanta,
     second order for the age, so the age will be slightly more diffused.
 A4  Fresh-air boundary condition: on every open boundary face where the air
     ENTERS the domain (inlets, and also backflow at outlets) a = 0, q = 0.
     Where air LEAVES, zero normal gradient. Walls: zero flux.
 A5  The quanta source is spread uniformly over the infectious person's head
     cell zone (the paper uses a point source at the head location).
 A6  Inhalation rate I = 0.49 m^3/h (sitting/resting, Buonanno et al. 2020).
     The paper does not state I explicitly; 0.49 m^3/h reproduces its 0D
     result (risk 0.0126% for the base case) and is therefore adopted.
 A7  Virus data other than SARS-CoV-2 are NOT in the paper: they are
     indicative literature values, flagged in VIRUSES below, to be checked
     before using them in class. Every parameter can be overridden from the
     command line.
 A8  Deposition on surfaces is neglected (as in the paper); it can be lumped
     into k_c with --kc if wanted (e.g. 0.62 + 0.24 = 0.86 1/h).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from dataclasses import dataclass, field, asdict

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

try:
    import h5py
except ImportError:  # pragma: no cover
    sys.exit("This script needs h5py:  pip install h5py")


# =============================================================================
# 1. VIRUS / EPIDEMIOLOGICAL DATA
# =============================================================================
#
# Units used in this table are the "customary" ones of the literature
# (hours, m^3/h); they are converted to SI inside the code.
#
#   emission_qph : quanta emission rate of ONE infectious person [quanta/h]
#   kc_ph        : biological inactivation (decay) rate in air  [1/h]
#   inhal_m3ph   : inhalation rate of the susceptible persons   [m^3/h]
#   source       : where the numbers come from
#
# A "quantum" is the dose that infects 1 - 1/e = 63.21 % of the people who
# inhale it (Wells 1955).  The value of the emission rate depends strongly on
# the activity (breathing, speaking, singing...): pick it with --emission.
#
VIRUSES = {
    "SARS-CoV-2": dict(
        emission_qph=2.3,      # paper Sec. 3.1: resting, breathing (Buonanno 2020)
        kc_ph=0.62,            # paper Sec. 2.2 (van Doremalen et al. 2020)
        inhal_m3ph=0.49,       # ASSUMPTION A6 (back-calculated from paper's 0D risk)
        source="Fueyo et al. (paper). I assumed (A6).",
    ),
    # --- The entries below are NOT in the paper (ASSUMPTION A7) -------------
    "SARS-CoV-1": dict(
        emission_qph=2.3,      # no reliable 'resting' value; kept = SARS-CoV-2.
                               # Hospital outbreak back-calculations give
                               # 10-150 q/h: use --emission to explore.
        kc_ph=0.58,            # half-life ~1.2 h in aerosol (van Doremalen 2020)
        inhal_m3ph=0.49,
        source="Literature, indicative only: decay from van Doremalen et al. "
               "(NEJM 2020); emission kept as SARS-CoV-2. VERIFY.",
    ),
    "influenza": dict(
        emission_qph=67.0,     # Rudnick & Milton (2003): 15-128 q/h
        kc_ph=1.1,             # indicative (humidity dependent)
        inhal_m3ph=0.49,
        source="Literature, indicative only (Rudnick & Milton 2003). VERIFY.",
    ),
    "measles": dict(
        emission_qph=570.0,    # Riley et al. 1978 (index case up to ~5500 q/h)
        kc_ph=1.0,             # indicative
        inhal_m3ph=0.49,
        source="Literature, indicative only (Riley et al. 1978). VERIFY.",
    ),
}

# Mask efficiencies used in the paper's base case (Sec. 3.2): surgical masks,
# conservative figures accounting for imperfect fitting.
MASK_ETA_EXHALATION = 0.5
MASK_ETA_INHALATION = 0.3


# =============================================================================
# 2. RUN PARAMETERS
# =============================================================================

@dataclass
class Params:
    """All physical and numerical parameters of a run, in SI units."""
    virus: str = "SARS-CoV-2"
    emission: float = 2.3 / 3600.0    # quanta/s emitted by the infector
    kc: float = 0.62 / 3600.0         # 1/s  virus inactivation rate
    inhal: float = 0.49 / 3600.0      # m^3/s inhalation rate
    eta_ex: float = MASK_ETA_EXHALATION
    eta_in: float = MASK_ETA_INHALATION
    t_end: float = 50 * 60.0          # s    exposure time
    dt: float = 300.0                 # s    time step (see solve_quanta_transient)
    sc_t_quanta: float = 0.8          # turbulent Schmidt number for quanta
    sc_t_age: float = 1.0             # turbulent Schmidt number for the age
    sc_lam: float = 1.0               # laminar Schmidt number (ASSUMPTION A2)
    rho: float = 1.225                # kg/m^3 (overwritten from data if available)
    mu: float = 1.7894e-5             # Pa s   laminar viscosity of air
    source_zones: list = field(default_factory=lambda: ["part-cabeza_alumno.13"])
    n_sources: int = 1                # number of infectors (one per source zone)


# =============================================================================
# 3. READING FLUENT CFF (HDF5) FILES
# =============================================================================
#
# A Fluent mesh is described by FACES. Each face knows
#   - its nodes (polygon, any number of nodes)
#   - the cell on one side, c0, and the cell on the other side, c1
#     (c1 = 0 for boundary faces, which only have c0).
# Cells are not stored as node lists for our purposes: all the geometry
# (volumes, centroids) can be computed from the faces. This is exactly what a
# finite-volume code needs, and it works for tets, hexes or polyhedra alike.
#
# In the .cas.h5 file this lives under /meshes/1/ :
#   nodes/coords/<id>               (nnodes, 3) coordinates
#   faces/nodes/<s>/nnodes, nodes   number of nodes per face + flat node list
#   faces/c0/<s>, faces/c1/<s>      neighbouring cells (1-based)
#   faces/zoneTopology/...          face zones (name, type, id range)
#   cells/zoneTopology/...          cell zones (name, id range)
# Every dataset carries attributes minId / maxId (1-based, inclusive)
# telling which entities it holds.

# Fluent face-zone type codes (same as in the classic .msh format)
FACE_ZONE_TYPES = {2: "interior", 3: "wall", 4: "pressure-inlet",
                   5: "pressure-outlet", 7: "symmetry", 8: "periodic-shadow",
                   9: "pressure-far-field", 10: "velocity-inlet",
                   12: "periodic", 14: "fan", 20: "mass-flow-inlet",
                   24: "interface", 31: "parent", 36: "outflow",
                   37: "axis"}
OPEN_BOUNDARY_TYPES = {"pressure-inlet", "pressure-outlet", "velocity-inlet",
                       "mass-flow-inlet", "outflow", "pressure-far-field"}


def _ids(ds):
    """Return (minId, maxId) attributes of a CFF dataset/group (1-based)."""
    return int(np.ravel(ds.attrs["minId"])[0]), int(np.ravel(ds.attrs["maxId"])[0])


def _read_zone_table(group):
    """Read a CFF 'zoneTopology' group into a list of dicts."""
    names = group["name"][0].decode().split(";")
    keys = [k for k in group.keys() if k not in ("name", "fields")]
    table = []
    for i, nm in enumerate(names):
        z = {k: int(group[k][i]) for k in keys}
        z["name"] = nm
        table.append(z)
    return table


@dataclass
class Mesh:
    nodes: np.ndarray            # (n_nodes, 3)
    face_nnodes: np.ndarray      # (n_faces,)
    face_nodes: np.ndarray       # flat list, 0-based node indices
    face_offsets: np.ndarray     # start of each face in face_nodes
    c0: np.ndarray               # (n_faces,) 0-based cell index
    c1: np.ndarray               # (n_faces,) 0-based cell index, -1 at boundaries
    face_zone: np.ndarray        # (n_faces,) index into face_zones
    face_zones: list             # list of dicts (name, type, ...)
    cell_zone: np.ndarray        # (n_cells,) index into cell_zones
    cell_zones: list
    n_cells: int
    n_faces: int


def read_fluent_case(path: str) -> Mesh:
    """Read the mesh from a Fluent .cas.h5 file."""
    with h5py.File(path, "r") as f:
        m = f["meshes/1"]
        n_cells = int(np.ravel(m.attrs["cellCount"])[0])
        n_faces = int(np.ravel(m.attrs["faceCount"])[0])
        n_nodes = int(np.ravel(m.attrs["nodeCount"])[0])

        # --- nodes ----------------------------------------------------------
        nodes = np.zeros((n_nodes, 3))
        for key in m["nodes/coords"]:
            ds = m["nodes/coords"][key]
            lo, hi = _ids(ds)
            nodes[lo - 1:hi] = ds[...]

        # --- face -> node connectivity --------------------------------------
        nn_all = np.zeros(n_faces, dtype=np.int64)
        chunks = []
        for key in sorted(m["faces/nodes"], key=int):
            g = m["faces/nodes"][key]
            lo, hi = _ids(g)
            nn = g["nnodes"][...].astype(np.int64)
            nn_all[lo - 1:hi] = nn
            chunks.append((lo, g["nodes"][...].astype(np.int64) - 1))
        if any(nn_all == 0):
            raise RuntimeError("Some faces have no nodes: unsupported CFF layout")
        chunks.sort()
        face_nodes = np.concatenate([c for _, c in chunks])
        face_offsets = np.concatenate([[0], np.cumsum(nn_all)[:-1]])

        # --- face -> cell connectivity ---------------------------------------
        c0 = np.zeros(n_faces, dtype=np.int64)
        c1 = np.zeros(n_faces, dtype=np.int64)
        for name, arr in (("c0", c0), ("c1", c1)):
            for key in m["faces/" + name]:
                ds = m["faces/" + name][key]
                lo, hi = _ids(ds)
                arr[lo - 1:hi] = ds[...]
        c0 -= 1           # 0-based
        c1 -= 1           # boundary faces become -1

        # --- zones -------------------------------------------------------------
        face_zones = _read_zone_table(m["faces/zoneTopology"])
        cell_zones = _read_zone_table(m["cells/zoneTopology"])
        face_zone = np.full(n_faces, -1, dtype=np.int64)
        for iz, z in enumerate(face_zones):
            z["type"] = FACE_ZONE_TYPES.get(z["zoneType"], f"type{z['zoneType']}")
            face_zone[z["minId"] - 1:z["maxId"]] = iz
        cell_zone = np.full(n_cells, -1, dtype=np.int64)
        for iz, z in enumerate(cell_zones):
            cell_zone[z["minId"] - 1:z["maxId"]] = iz

    return Mesh(nodes, nn_all, face_nodes, face_offsets, c0, c1, face_zone,
                face_zones, cell_zone, cell_zones, n_cells, n_faces)


def read_fluent_data(path: str, n_cells: int, n_faces: int):
    """
    Read cell and face fields from a Fluent .dat.h5 file.

    Layout (CFF):  /results/1/<phase>/cells/<SV_NAME>/<section>
                   /results/1/<phase>/faces/<SV_NAME>/<section>
    Each section dataset has minId/maxId attributes. Returns two dicts
    {name: array} with NaN where a field is not defined (e.g. solid zones).
    """
    cells, faces = {}, {}
    with h5py.File(path, "r") as f:
        res = f["results/1"]
        phase = res[sorted(res.keys())[0]]   # single phase: 'phase-1'
        for where, store, n in (("cells", cells, n_cells), ("faces", faces, n_faces)):
            if where not in phase:
                continue
            grp = phase[where]
            for name in grp:
                if not isinstance(grp[name], h5py.Group):
                    continue          # e.g. the 'fields' name list
                arr = None
                for sec in grp[name]:
                    ds = grp[name][sec]
                    if not isinstance(ds, h5py.Dataset):
                        continue
                    data = ds[...]
                    if data.ndim != 1:
                        continue      # multi-component fields: not needed
                    if arr is None:
                        arr = np.full(n, np.nan)
                    try:
                        lo, hi = _ids(ds)
                    except KeyError:
                        lo, hi = 1, data.size
                    arr[lo - 1:hi] = data
                if arr is not None:
                    store[name] = arr
    return cells, faces


# =============================================================================
# 4. MESH GEOMETRY  (face areas & centroids, cell volumes & centroids)
# =============================================================================

@dataclass
class Geometry:
    Af: np.ndarray        # (n_faces, 3) face area vector, oriented c0 -> c1 (outward at boundaries)
    xf: np.ndarray        # (n_faces, 3) face centroids
    vol: np.ndarray       # (n_cells,)   cell volumes
    xc: np.ndarray        # (n_cells, 3) cell centroids
    flip: np.ndarray      # (n_faces,)   +1/-1: orientation w.r.t. node ordering


def compute_geometry(mesh: Mesh) -> Geometry:
    """
    Polygonal faces are split in triangles around the node average; the area
    vector is the sum of the triangle area vectors and the centroid the
    area-weighted mean of the triangle centroids. Cells are split in pyramids
    (apex = approximate cell centre, base = each face) to obtain the volume and
    centroid. Everything is vectorised: faces are processed in groups with the
    same number of nodes.
    """
    X = mesh.nodes
    nf = mesh.n_faces
    Af = np.zeros((nf, 3))
    xf = np.zeros((nf, 3))
    for n in np.unique(mesh.face_nnodes):
        idx = np.where(mesh.face_nnodes == n)[0]
        cols = mesh.face_offsets[idx][:, None] + np.arange(n)[None, :]
        P = X[mesh.face_nodes[cols]]                 # (m, n, 3)
        c = P.mean(axis=1)                           # node average
        area = np.zeros((idx.size, 3))
        cent = np.zeros((idx.size, 3))
        asum = np.zeros(idx.size)
        for i in range(n):
            a = P[:, i] - c
            b = P[:, (i + 1) % n] - c
            tri = 0.5 * np.cross(a, b)
            tmag = np.linalg.norm(tri, axis=1)
            area += tri
            cent += tmag[:, None] * (c + P[:, i] + P[:, (i + 1) % n]) / 3.0
            asum += tmag
        Af[idx] = area
        xf[idx] = cent / np.maximum(asum, 1e-300)[:, None]

    nc = mesh.n_cells
    c0, c1 = mesh.c0, mesh.c1
    interior = c1 >= 0

    # approximate cell centres = mean of face centroids
    xc0 = np.zeros((nc, 3))
    cnt = np.zeros(nc)
    np.add.at(xc0, c0, xf)
    np.add.at(cnt, c0, 1)
    np.add.at(xc0, c1[interior], xf[interior])
    np.add.at(cnt, c1[interior], 1)
    xc0 /= cnt[:, None]

    # orient the area vectors from c0 towards c1 (outward at boundaries)
    s = np.einsum("ij,ij->i", xf - xc0[c0], Af)
    flip = np.where(s < 0, -1.0, 1.0)
    Af *= flip[:, None]

    # pyramids:  volume = (x_f - x_apex).A / 3,  centroid = apex + 3/4 (x_f - apex)
    vol = np.zeros(nc)
    mom = np.zeros((nc, 3))
    v0 = np.einsum("ij,ij->i", xf - xc0[c0], Af) / 3.0
    np.add.at(vol, c0, v0)
    np.add.at(mom, c0, v0[:, None] * (xc0[c0] + 0.75 * (xf - xc0[c0])))
    ci = c1[interior]
    v1 = -np.einsum("ij,ij->i", xf[interior] - xc0[ci], Af[interior]) / 3.0
    np.add.at(vol, ci, v1)
    np.add.at(mom, ci, v1[:, None] * (xc0[ci] + 0.75 * (xf[interior] - xc0[ci])))
    xc = mom / vol[:, None]
    if np.any(vol <= 0):
        print(f"  WARNING: {np.sum(vol <= 0)} cells with non-positive volume")
    return Geometry(Af, xf, vol, xc, flip)


# =============================================================================
# 5. FLOW FIELD: volumetric face fluxes and turbulent viscosity
# =============================================================================

def build_flow(mesh: Mesh, geo: Geometry, cdata: dict, fdata: dict, prm: Params):
    """
    Return (phi, nu_eff_quanta, nu_eff_age):
        phi : volumetric flux through every face [m^3/s], positive in the
              direction of Af (c0 -> c1, outward at boundaries)
        Gamma for quanta and age at cell centres [m^2/s]

    Preferred source of the flux: SV_FLUX (the mass flux Fluent itself used,
    which satisfies continuity to solver accuracy). Otherwise the flux is
    interpolated from the cell velocities (less conservative).
    """
    c0, c1 = mesh.c0, mesh.c1
    interior = c1 >= 0

    # --- density (ASSUMPTION A1: constant) ----------------------------------
    if "SV_DENSITY" in cdata and np.isfinite(cdata["SV_DENSITY"]).any():
        prm.rho = float(np.nanmean(cdata["SV_DENSITY"]))
    rho = prm.rho

    # --- face velocity from cell velocities (used as fallback and as a check)
    have_u = all(k in cdata for k in ("SV_U", "SV_V", "SV_W"))
    phi_interp = None
    if have_u:
        U = np.column_stack([cdata["SV_U"], cdata["SV_V"], cdata["SV_W"]])
        U = np.nan_to_num(U)
        Uf = U[c0].copy()
        # distance-weighted linear interpolation for interior faces
        d0 = np.linalg.norm(geo.xf[interior] - geo.xc[c0[interior]], axis=1)
        d1 = np.linalg.norm(geo.xf[interior] - geo.xc[c1[interior]], axis=1)
        w = (d1 / (d0 + d1))[:, None]
        Uf[interior] = w * U[c0[interior]] + (1 - w) * U[c1[interior]]
        phi_interp = np.einsum("ij,ij->i", Uf, geo.Af)

    if "SV_FLUX" in fdata and np.isfinite(fdata["SV_FLUX"]).sum() > 0.5 * mesh.n_faces:
        phi = np.nan_to_num(fdata["SV_FLUX"]) / rho
        # The sign convention of Fluent's flux relative to OUR face orientation
        # is determined empirically, by comparing with u_f . A_f:
        if phi_interp is not None:
            sgn = np.sign(np.dot(phi, phi_interp))
            if sgn < 0:
                phi = -phi
            corr = np.corrcoef(phi, phi_interp)[0, 1]
            print(f"  using SV_FLUX (orientation sign {int(sgn):+d}, "
                  f"correlation with interpolated velocity {corr:.3f})")
        else:
            # without velocities, use the node-ordering flip and
            # Fluent's convention (flux positive from c0 to c1)
            print("  using SV_FLUX (no velocities to check its sign)")
        source = "SV_FLUX"
    elif phi_interp is not None:
        phi = phi_interp
        print("  WARNING: SV_FLUX not found; face fluxes interpolated from cell "
              "velocities (not exactly mass conserving)")
        source = "interpolated velocity"
    else:
        raise RuntimeError("The data file has neither SV_FLUX nor SV_U/V/W")

    # walls carry no flux
    zone_type = np.array([z["type"] for z in mesh.face_zones])[mesh.face_zone]
    phi[(~interior) & ~np.isin(zone_type, list(OPEN_BOUNDARY_TYPES))] = 0.0

    # --- turbulent viscosity ---------------------------------------------------
    if "SV_MU_T" in cdata:
        mut = np.nan_to_num(cdata["SV_MU_T"])
        how = "SV_MU_T"
    elif "SV_K" in cdata and "SV_O" in cdata:
        # ASSUMPTION: mu_t = rho k / omega (k-omega; the SST limiter is ignored)
        mut = rho * np.nan_to_num(cdata["SV_K"]) / np.maximum(np.nan_to_num(cdata["SV_O"]), 1e-12)
        how = "rho k / omega"
    elif "SV_K" in cdata and "SV_D" in cdata:
        # ASSUMPTION: mu_t = rho C_mu k^2 / epsilon, C_mu = 0.09
        k = np.nan_to_num(cdata["SV_K"])
        mut = rho * 0.09 * k**2 / np.maximum(np.nan_to_num(cdata["SV_D"]), 1e-12)
        how = "rho C_mu k^2 / eps"
    else:
        raise RuntimeError("No turbulent viscosity (SV_MU_T) nor k/omega/eps in data")
    nut = mut / rho
    nu = prm.mu / rho
    print(f"  turbulent viscosity from {how}: nu_t/nu mean {np.mean(nut)/nu:.1f}, "
          f"max {np.max(nut)/nu:.1f}")
    gam_q = nut / prm.sc_t_quanta + nu / prm.sc_lam      # ASSUMPTION A2
    gam_a = nut / prm.sc_t_age + nu / prm.sc_lam
    return phi, gam_q, gam_a, source


# =============================================================================
# 6. FINITE-VOLUME DISCRETISATION
# =============================================================================
#
# Integrating a steady convection-diffusion equation for phi over cell P and
# applying Gauss' theorem:
#
#   sum_faces [ F_f phi_f  -  Gamma_f (grad phi)_f . A_f ]  = S_P V_P
#
# Convection, first-order upwind:  phi_f = phi_P if F_f > 0 (leaving P),
#                                  phi_f = phi_N otherwise.
# Diffusion, orthogonal two-point: (grad phi)_f . A_f ~ (phi_N - phi_P) |A|^2 / (A . d_PN)
#
# This gives a sparse linear system  L phi = b  with
#   L_PP =  sum_f [ max(F_f, 0) + D_f ]       (D_f = Gamma_f |A|^2 / (A.d))
#   L_PN = -max(-F_f, 0) - D_f
# L is an M-matrix (positive diagonal, non-positive off-diagonals, diagonally
# dominant): solutions are bounded and free of wiggles (but diffusive).
#
# Boundary faces (ASSUMPTION A4):
#   - air leaving (F > 0): zero gradient, phi_f = phi_P -> L_PP += F
#   - air entering (F < 0) through an open boundary: phi_f = 0 (fresh air)
#        convection: F * 0 = 0 ; diffusion: L_PP += D_b (D_b with d = x_f - x_P)
#   - walls: nothing (no flux).

def assemble_operator(mesh: Mesh, geo: Geometry, phi: np.ndarray, gamma: np.ndarray):
    """Assemble the steady convection-diffusion matrix L (CSR, n_cells^2)."""
    c0, c1 = mesh.c0, mesh.c1
    nc = mesh.n_cells
    interior = c1 >= 0
    A2 = np.einsum("ij,ij->i", geo.Af, geo.Af)

    # --- interior faces --------------------------------------------------------
    P, N = c0[interior], c1[interior]
    F = phi[interior]
    d = geo.xc[N] - geo.xc[P]
    Ad = np.einsum("ij,ij->i", geo.Af[interior], d)
    Ad = np.maximum(Ad, 1e-12 * np.sqrt(A2[interior]))
    gf = 2.0 * gamma[P] * gamma[N] / (gamma[P] + gamma[N])      # harmonic mean
    D = gf * A2[interior] / Ad
    out = np.maximum(F, 0.0)      # P -> N
    inn = np.maximum(-F, 0.0)     # N -> P

    diag = np.zeros(nc)
    np.add.at(diag, P, out + D)
    np.add.at(diag, N, inn + D)
    rows = np.concatenate([P, N])
    cols = np.concatenate([N, P])
    vals = np.concatenate([-inn - D, -out - D])

    # --- boundary faces --------------------------------------------------------
    zone_type = np.array([z["type"] for z in mesh.face_zones])[mesh.face_zone]
    bnd = (~interior) & np.isin(zone_type, list(OPEN_BOUNDARY_TYPES))
    Pb = c0[bnd]
    Fb = phi[bnd]
    db = geo.xf[bnd] - geo.xc[Pb]
    Adb = np.maximum(np.einsum("ij,ij->i", geo.Af[bnd], db), 1e-12 * np.sqrt(A2[bnd]))
    Db = gamma[Pb] * A2[bnd] / Adb
    coef = np.where(Fb > 0, Fb, Db)       # outflow: F ; inflow: diffusion to phi_b = 0
    np.add.at(diag, Pb, coef)

    L = sp.coo_matrix((vals, (rows, cols)), shape=(nc, nc)).tocsr()
    L = L + sp.diags(diag)
    return L.tocsr()


def solve(A, b, x0=None, tol=1e-8, label="", M=None):
    """
    Solve A x = b with BiCGSTAB preconditioned by an incomplete LU
    factorisation (ILU), falling back to GMRES if BiCGSTAB breaks down.

    - The right-hand side is normalised to unit length before calling the
      Krylov solver (the quanta source is ~1e-7 quanta/s per cell, and very
      small numbers make the breakdown tests of BiCGSTAB misfire).
    - The ILU factorisation is the expensive part; it is returned so that it
      can be reused when the same matrix is solved again (time stepping).
    - Small systems are solved with a direct (exact) sparse LU.
    Returns (x, M, iterations, relative_residual).
    """
    n = A.shape[0]
    if n < 20000:
        return spla.spsolve(A.tocsc(), b), None, 1, 0.0
    if M is None:
        t0 = time.time()
        ilu = spla.spilu(A.tocsc(), drop_tol=1e-5, fill_factor=4,
                         permc_spec="MMD_AT_PLUS_A")
        M = spla.LinearOperator(A.shape, ilu.solve)
        print(f"    [{label}] ILU preconditioner built in {time.time()-t0:.1f} s")
    scale = np.linalg.norm(b)
    if scale == 0:
        return np.zeros(n), M, 0, 0.0
    bs = b / scale
    xs = None if x0 is None else x0 / scale
    it = [0]

    def cb(_):
        it[0] += 1
    x, info = spla.bicgstab(A, bs, x0=xs, rtol=tol, atol=0.0, M=M,
                            maxiter=3000, callback=cb)
    if info != 0:
        x, info = spla.gmres(A, bs, x0=x, rtol=tol, atol=0.0, M=M, restart=60,
                             maxiter=50, callback=cb, callback_type="pr_norm")
    res = np.linalg.norm(bs - A @ x)
    if res > 10 * tol:
        print(f"    [{label}] WARNING: linear solver residual {res:.1e}")
    return x * scale, M, it[0], res


# =============================================================================
# 7. THE THREE PROBLEMS
# =============================================================================

def solve_air_age(L_age, vol):
    """Steady Eq. 3:  L a = V  (source = 1 per unit volume). Result in s."""
    x, _, it, res = solve(L_age, vol.copy(), tol=1e-7, label="age")
    print(f"    age: {it} iterations, relative residual {res:.1e}")
    return x


def quanta_source(mesh: Mesh, geo: Geometry, prm: Params):
    """
    Source vector S_P [quanta/s per cell] of the infectious persons.
    ASSUMPTION A5: each source zone (head) emits emission*(1-eta_ex), spread
    uniformly (per unit volume) over its cells.
    """
    S = np.zeros(mesh.n_cells)
    names = [z["name"] for z in mesh.cell_zones]
    for zn in prm.source_zones:
        if zn not in names:
            raise SystemExit(f"Source zone '{zn}' not found. Use --list-zones.")
        cells = mesh.cell_zone == names.index(zn)
        S[cells] += prm.emission * (1 - prm.eta_ex) * geo.vol[cells] / geo.vol[cells].sum()
    return S


def solve_quanta_steady(L_q, vol, S, prm: Params):
    """Steady Eq. 4: (L + kc V) q = S."""
    A = (L_q + sp.diags(prm.kc * vol)).tocsr()
    q, _, it, res = solve(A, S, tol=1e-7, label="q steady")
    print(f"    steady quanta: {it} iterations, relative residual {res:.1e}")
    return q


def solve_quanta_transient(L_q, vol, S, prm: Params):
    """
    Transient Eq. 4 from q = 0 with implicit (backward) Euler:

        (V/dt + B) q^n = (V/dt) q^{n-1} + S,         B = L + kc V

    and the risk with the recursive Eq. 8 at every step:

        R^n = 1 - (1 - R^{n-1}) exp[-(1-eta_in) I q^n dt]
            = 1 - exp[-(1-eta_in) I D^n],   D^n = sum_{i<=n} q^i dt  (the dose)

    WHY LARGE TIME STEPS ARE ENOUGH (a nice exercise for the students):
    adding the implicit-Euler equations of all the steps, the V q terms
    telescope and one obtains, EXACTLY and in every cell,

        V q^N + B D^N = S t_end      =>   D^N = B^{-1} (S t_end - V q^N)

    i.e. the dose (hence the risk) depends on the time step ONLY through the
    final concentration q^N. By t_end = 50 min most of the room is close to
    steady state (t_char ~ 12 min, Table 1), so even a crude q^N gives an
    accurate dose: with dt = 300 s the error in the risk is below ~1 %.
    Small dt only buys a smoother time history. The identity is checked
    numerically at the end (it also verifies the linear solver).

    Implicit Euler is unconditionally stable and keeps q >= 0 (M-matrix).
    The matrix is the same at every step, so the ILU preconditioner is built
    once and reused, and the previous solution is used as initial guess.
    Returns q(t_end), R(t_end) and the history (t, max q, quanta in room).
    """
    nsteps = max(1, int(round(prm.t_end / prm.dt)))
    dt = prm.t_end / nsteps
    B = (L_q + sp.diags(prm.kc * vol)).tocsr()
    A = (B + sp.diags(vol / dt)).tocsr()
    q = np.zeros_like(vol)
    dose = np.zeros_like(vol)           # D = integral of q dt  [quanta s / m^3]
    M = None
    hist = [(0.0, 0.0, 0.0)]
    t0 = time.time()
    for n in range(1, nsteps + 1):
        q, M, it, res = solve(A, vol / dt * q + S, x0=q, tol=1e-6,
                              label="q transient", M=M)
        dose += q * dt                  # Eq. 8 in cumulative form
        hist.append((n * dt, float(q.max()), float(np.dot(q, vol))))
        print(f"    t = {n*dt/60:6.1f} min   max q = {q.max():.3e} q/m3   "
              f"quanta in room = {np.dot(q, vol):.3e}   ({it} its, {time.time()-t0:.0f} s)")
    # check of the exact discrete identity  V q^N + B D^N = S t_end
    err = np.linalg.norm(vol * q + B @ dose - S * prm.t_end) / np.linalg.norm(S * prm.t_end)
    print(f"    dose identity check |V q + B D - S t| / |S t| = {err:.1e}")
    k_inh = (1 - prm.eta_in) * prm.inhal
    R = -np.expm1(-k_inh * dose)        # 1 - exp(-x), accurate for small risks
    return q, R, np.array(hist)


def zero_d_model(V, Q, prm: Params):
    """
    Well-mixed box model (paper Sec. 2.5).
      k      = Q/V + kc                                     (Eq. 11)
      q_st   = E (1-eta_ex) / (V k)                         (Eq. 12)
      q(t)   = q_st (1 - exp(-k t))   (q0 = 0)              (Eq. 10)
      q_avg  = q_st [1 - (1 - exp(-k t))/(k t)]             (Eq. 13, q0 = 0)
      R      = 1 - exp(-(1-eta_in) I q t)                   (Eq. 6)
    """
    E = prm.emission * prm.n_sources
    k = Q / V + prm.kc
    q_st = E * (1 - prm.eta_ex) / (V * k)
    t = prm.t_end
    q_t = q_st * (1 - math.exp(-k * t))
    q_avg = q_st * (1 - (1 - math.exp(-k * t)) / (k * t))
    kin = (1 - prm.eta_in) * prm.inhal
    return dict(V=V, Q=Q, ACH=Q / V * 3600, k=k, t_char_min=1 / k / 60,
                q_st=q_st, q_t=q_t, q_avg=q_avg,
                R_steady=-math.expm1(-kin * q_st * t),
                R_transient=-math.expm1(-kin * q_avg * t))


# =============================================================================
# 8. OUTPUT
# =============================================================================

def write_fluent_ip(path, xyz, fields: dict, names: list):
    """
    Fluent interpolation file, version 3 (ASCII):
        3                <- version
        3                <- dimension
        N                <- number of points
        M                <- number of fields
        name_1 ... name_M  (one per line)
        (x_1 ... x_N)
        (y_1 ... y_N)
        (z_1 ... z_N)
        (field_1 values)
        ...
    """
    vals = list(fields.values())
    with open(path, "w") as f:
        f.write(f"3\n3\n{xyz.shape[0]}\n{len(vals)}\n")
        for nm in names:
            f.write(nm + "\n")
        for arr in [xyz[:, 0], xyz[:, 1], xyz[:, 2]] + vals:
            f.write("(")
            np.savetxt(f, arr, fmt="%.8e")
            f.write(")\n")


def write_csv(path, xyz, fields: dict, extra_cols: dict | None = None):
    cols = {"x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2]}
    if extra_cols:
        cols.update(extra_cols)
    cols.update(fields)
    data = np.column_stack(list(cols.values()))
    np.savetxt(path, data, delimiter=",", header=",".join(cols.keys()),
               comments="", fmt="%.6e")


def head_table(mesh: Mesh, geo: Geometry, fields: dict, R0d: float, prm: Params):
    """Volume averages of every field in each head zone (cell zones whose name contains 'cabeza' or 'head')."""
    rows = []
    for iz, z in enumerate(mesh.cell_zones):
        nm = z["name"]
        if not any(k in nm.lower() for k in ("cabeza", "head")):
            continue
        c = mesh.cell_zone == iz
        w = geo.vol[c]
        r = dict(zone=nm, x=float(np.average(geo.xc[c, 0], weights=w)),
                 y=float(np.average(geo.xc[c, 1], weights=w)),
                 z=float(np.average(geo.xc[c, 2], weights=w)),
                 infector=nm in prm.source_zones)
        for k, v in fields.items():
            r[k] = float(np.average(v[c], weights=w))
        r["risk_steady_over_0D"] = r["risk_steady"] / R0d if R0d > 0 else np.nan
        rows.append(r)
    return rows


def plot_head_level(path_prefix, mesh, geo, fields, heads, z_plane, prm, dpi=150):
    """
    Contours of every field on the horizontal plane z = z_plane.

    Cell centroids within one local cell size of the plane are taken, values
    are linearly interpolated (Delaunay in x-y) onto a regular grid, and grid
    points far from any fluid cell (outside the room or inside furniture) are
    masked out. Colour map red = worse, green = better, as in the paper.
    Quanta and risk use a logarithmic scale.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from scipy.interpolate import LinearNDInterpolator
    from scipy.spatial import cKDTree

    h = np.cbrt(geo.vol)                         # local cell size
    sel = np.abs(geo.xc[:, 2] - z_plane) < 0.75 * h + 0.02
    pts = geo.xc[sel, :2]
    xmin, ymin = geo.xc[:, :2].min(0)
    xmax, ymax = geo.xc[:, :2].max(0)
    res = max(xmax - xmin, ymax - ymin) / 600
    gx, gy = np.meshgrid(np.arange(xmin, xmax, res), np.arange(ymin, ymax, res))
    # mask: distance (3D) from grid point to nearest cell centroid vs cell size
    tree = cKDTree(geo.xc)
    gpts3 = np.column_stack([gx.ravel(), gy.ravel(), np.full(gx.size, z_plane)])
    dist, inear = tree.query(gpts3)
    outside = (dist > 1.2 * h[inear]).reshape(gx.shape)

    meta = {
        "air_age":       ("Air age [min]", 1 / 60.0, False, "RdYlGn_r"),
        "quanta":        (f"Quanta concentration at t = {prm.t_end/60:.0f} min [quanta/m$^3$]", 1, True, "RdYlGn_r"),
        "risk":          (f"Probability of infection after {prm.t_end/60:.0f} min [%] (Eq. 8)", 100, True, "RdYlGn_r"),
        "quanta_steady": ("Steady-state quanta concentration [quanta/m$^3$]", 1, True, "RdYlGn_r"),
        "risk_steady":   (f"Probability of infection after {prm.t_end/60:.0f} min [%] (steady, Eq. 6)", 100, True, "RdYlGn_r"),
    }
    written = []
    for name, val in fields.items():
        title, scale, logscale, cmap = meta.get(name, (name, 1, False, "viridis"))
        interp = LinearNDInterpolator(pts, val[sel] * scale)
        G = interp(gx, gy)
        G = np.ma.masked_where(outside | ~np.isfinite(G), G)
        fig, ax = plt.subplots(figsize=(11, 6.2))
        if logscale:
            vmax = float(np.nanmax(G)) if G.count() else 1.0
            vmin = max(vmax * 1e-4, 1e-30)
            G = np.ma.masked_where(G <= 0, G)
            levels = np.logspace(np.log10(vmin), np.log10(vmax), 25)
            cs = ax.contourf(gx, gy, np.clip(G, vmin, vmax), levels=levels,
                             norm=LogNorm(vmin, vmax), cmap=cmap, extend="min")
        else:
            cs = ax.contourf(gx, gy, G, levels=25, cmap=cmap)
        cb = fig.colorbar(cs, ax=ax, shrink=0.85)
        if logscale:
            # one labelled tick per decade (contourf + LogNorm gives none by default)
            ticks = 10.0 ** np.arange(np.ceil(np.log10(vmin)), np.floor(np.log10(vmax)) + 1)
            cb.set_ticks(ticks)
            cb.set_ticklabels([f"{t:.0e}" if (t < 1e-2 or t >= 1e3) else f"{t:g}" for t in ticks])
        cb.set_label(title)
        for r in heads:
            mk, ms, col = ("*", 18, "k") if r["infector"] else ("o", 6, "0.2")
            ax.plot(r["x"], r["y"], mk, ms=ms, color=col, mfc="none" if not r["infector"] else "k")
        ax.set_aspect("equal")
        ax.set_xlabel("x [m]")
        ax.set_ylabel("y [m]")
        ax.set_title(f"{title}\nplane z = {z_plane:.2f} m (head height), {prm.virus}")
        fig.tight_layout()
        p = f"{path_prefix}_{name}.png"
        fig.savefig(p, dpi=dpi)
        plt.close(fig)
        written.append(p)
    return written


# =============================================================================
# 9. COMMAND-LINE INTERFACE AND MAIN PROGRAM
# =============================================================================

def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Air age, quanta concentration and infection risk from a "
                    "steady Fluent velocity field (Fueyo et al. methodology).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("case", nargs="?", help="Fluent case file (.cas.h5)")
    p.add_argument("data", nargs="?", help="Fluent data file (.dat.h5)")
    p.add_argument("--virus", default="SARS-CoV-2", choices=sorted(VIRUSES),
                   help="virus data set (see --list-viruses)")
    p.add_argument("--virus-file", help="JSON file with extra virus data sets "
                   "(same keys as the VIRUSES table); they can then be chosen with --virus")
    p.add_argument("--time", type=float, default=50.0, help="exposure time [min]")
    p.add_argument("--dt", type=float, default=300.0, help="time step [s]; the risk is accurate even with large steps (see solve_quanta_transient), smaller steps give a smoother history")
    p.add_argument("--emission", type=float, help="quanta emission rate [quanta/h] (overrides virus)")
    p.add_argument("--kc", type=float, help="inactivation (+deposition) rate [1/h] (overrides virus)")
    p.add_argument("--inhalation", type=float, help="inhalation rate [m3/h] (overrides virus)")
    p.add_argument("--eta-ex", type=float, default=MASK_ETA_EXHALATION, help="mask efficiency, exhalation")
    p.add_argument("--eta-in", type=float, default=MASK_ETA_INHALATION, help="mask efficiency, inhalation")
    p.add_argument("--no-masks", action="store_true", help="set both mask efficiencies to 0")
    p.add_argument("--sct", type=float, default=0.8, help="turbulent Schmidt number for quanta")
    p.add_argument("--sct-age", type=float, default=1.0, help="turbulent Schmidt number for air age")
    p.add_argument("--source-zone", action="append",
                   help="cell zone of the infectious person's head (repeat for several infectors)")
    p.add_argument("--no-transient", action="store_true",
                   help="skip the time integration (only steady quanta and Eq. 6 risk)")
    p.add_argument("--png", action="store_true", help="write PNG contour plots at head height")
    p.add_argument("--head-height", type=float,
                   help="z of the plotting plane [m] (default: mean height of the student heads)")
    p.add_argument("--outdir", default="results", help="output directory")
    p.add_argument("--prefix", default=None, help="output file prefix (default: built from virus/time)")
    p.add_argument("--ip-names", default="uds-0-scalar,uds-1-scalar,uds-2-scalar,uds-3-scalar,uds-4-scalar",
                   help="Fluent variable names for the 5 fields in the .ip file")
    p.add_argument("--no-ip", action="store_true", help="do not write the Fluent .ip file")
    p.add_argument("--no-csv", action="store_true", help="do not write the per-cell CSV file")
    p.add_argument("--list-viruses", action="store_true", help="print the virus table and exit")
    p.add_argument("--list-zones", action="store_true", help="print the zones of the case and exit")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.virus_file:
        with open(args.virus_file) as fh:
            VIRUSES.update(json.load(fh))

    if args.list_viruses:
        for k, v in VIRUSES.items():
            print(f"{k:12s} emission {v['emission_qph']:7.1f} q/h   kc {v['kc_ph']:5.2f} 1/h   "
                  f"inhalation {v['inhal_m3ph']:.2f} m3/h   [{v['source']}]")
        return
    if not args.case:
        sys.exit("A case file is needed (see --help)")

    t_start = time.time()
    print(f"Reading mesh   {args.case}")
    mesh = read_fluent_case(args.case)
    print(f"  {mesh.n_cells} cells, {mesh.n_faces} faces, {len(mesh.nodes)} nodes")
    if args.list_zones:
        print("Cell zones:")
        for z in mesh.cell_zones:
            print(f"  {z['name']:35s} {z['maxId']-z['minId']+1:9d} cells")
        print("Face zones (non-interior):")
        for z in mesh.face_zones:
            if z["type"] != "interior":
                print(f"  {z['name']:35s} {z['type']:18s} {z['maxId']-z['minId']+1:9d} faces")
        return
    if not args.data:
        sys.exit("A data file (.dat.h5) is needed (see --help)")

    # --- parameters ------------------------------------------------------------
    vd = VIRUSES[args.virus]
    prm = Params(virus=args.virus)
    prm.emission = (args.emission if args.emission is not None else vd["emission_qph"]) / 3600
    prm.kc = (args.kc if args.kc is not None else vd["kc_ph"]) / 3600
    prm.inhal = (args.inhalation if args.inhalation is not None else vd["inhal_m3ph"]) / 3600
    prm.eta_ex, prm.eta_in = (0.0, 0.0) if args.no_masks else (args.eta_ex, args.eta_in)
    prm.t_end, prm.dt = args.time * 60, args.dt
    prm.sc_t_quanta, prm.sc_t_age = args.sct, args.sct_age
    if args.source_zone:
        prm.source_zones = args.source_zone
    prm.n_sources = len(prm.source_zones)

    print("Computing geometry")
    geo = compute_geometry(mesh)
    print(f"  domain volume {geo.vol.sum():.2f} m3")

    print(f"Reading data   {args.data}")
    cdata, fdata = read_fluent_data(args.data, mesh.n_cells, mesh.n_faces)
    print(f"  cell fields: {', '.join(sorted(cdata))}")
    print(f"  face fields: {', '.join(sorted(fdata))}")
    phi, gam_q, gam_a, flux_src = build_flow(mesh, geo, cdata, fdata, prm)

    # ventilation flow rate and continuity check
    zone_type = np.array([z["type"] for z in mesh.face_zones])[mesh.face_zone]
    bnd = mesh.c1 < 0
    Q_in = -phi[bnd & (phi < 0)].sum()
    Q_out = phi[bnd & (phi > 0)].sum()
    div = np.zeros(mesh.n_cells)
    np.add.at(div, mesh.c0, phi)
    np.add.at(div, mesh.c1[~bnd], -phi[~bnd])
    print(f"  ventilation: Q_in = {Q_in:.4f} m3/s, Q_out = {Q_out:.4f} m3/s, "
          f"ACH = {Q_in/geo.vol.sum()*3600:.2f} 1/h")
    print(f"  continuity: sum|div| / Q = {np.abs(div).sum()/max(Q_in,1e-30):.2e}")

    # --- operators ---------------------------------------------------------------
    print("Assembling finite-volume operators")
    L_age = assemble_operator(mesh, geo, phi, gam_a)
    L_q = assemble_operator(mesh, geo, phi, gam_q)

    print("Solving air age (steady, Eq. 3)")
    age = solve_air_age(L_age, geo.vol)

    S = quanta_source(mesh, geo, prm)
    print(f"Solving steady quanta (Eq. 4), source {S.sum()*3600:.3f} quanta/h "
          f"in {', '.join(prm.source_zones)}")
    q_st = solve_quanta_steady(L_q, geo.vol, S, prm)
    kin = (1 - prm.eta_in) * prm.inhal
    R_st = -np.expm1(-kin * q_st * prm.t_end)                     # Eq. 6

    if args.no_transient:
        q_t, R_t, hist = q_st, R_st, None
    else:
        print(f"Solving transient quanta up to {prm.t_end/60:.0f} min (dt = {prm.dt:.0f} s) and risk (Eq. 8)")
        q_t, R_t, hist = solve_quanta_transient(L_q, geo.vol, S, prm)

    # quanta balance at steady state:  emitted = out through boundaries + decayed
    q_out = np.dot(np.maximum(phi[bnd], 0), q_st[mesh.c0[bnd]])
    q_dec = prm.kc * np.dot(q_st, geo.vol)
    print(f"  steady quanta balance: emitted {S.sum()*3600:.4f}, exhausted {q_out*3600:.4f}, "
          f"inactivated {q_dec*3600:.4f} quanta/h")

    z0 = zero_d_model(geo.vol.sum(), Q_in, prm)

    fields = {"air_age": age, "quanta": q_t, "risk": R_t,
              "quanta_steady": q_st, "risk_steady": R_st}

    # --- output ------------------------------------------------------------------
    os.makedirs(args.outdir, exist_ok=True)
    prefix = args.prefix or f"{args.virus}_{args.time:g}min"
    base = os.path.join(args.outdir, prefix)
    heads = head_table(mesh, geo, fields, z0["R_steady"], prm)

    if not args.no_ip:
        names = args.ip_names.split(",")
        if len(names) != len(fields):
            sys.exit(f"--ip-names needs {len(fields)} names")
        print(f"Writing {base}.ip")
        write_fluent_ip(base + ".ip", geo.xc, fields, names)
    if not args.no_csv:
        print(f"Writing {base}_cells.csv")
        write_csv(base + "_cells.csv", geo.xc, fields,
                  {"cell_id": np.arange(1, mesh.n_cells + 1, dtype=float),
                   "volume": geo.vol})
    if heads:
        keys = list(heads[0].keys())
        with open(base + "_heads.csv", "w") as fh:
            fh.write(",".join(keys) + "\n")
            for r in heads:
                fh.write(",".join(str(r[k]) for k in keys) + "\n")
    if hist is not None:
        np.savetxt(base + "_history.csv", hist, delimiter=",",
                   header="t_s,max_q_quanta_m3,quanta_in_room", comments="")

    # summary
    susc = [r for r in heads if not r["infector"]]
    susc.sort(key=lambda r: -r["risk"])
    lines = [
        f"quanta_risk.py run   {time.strftime('%Y-%m-%d %H:%M')}",
        f"case {args.case}   data {args.data}",
        "",
        "PARAMETERS",
        f"  virus                 {prm.virus}  ({vd['source']})",
        f"  emission              {prm.emission*3600:g} quanta/h per infector, infectors: {', '.join(prm.source_zones)}",
        f"  inactivation kc       {prm.kc*3600:g} 1/h",
        f"  inhalation rate I     {prm.inhal*3600:g} m3/h",
        f"  masks eta_ex/eta_in   {prm.eta_ex:g} / {prm.eta_in:g}",
        f"  exposure time         {prm.t_end/60:g} min, dt {prm.dt:g} s",
        f"  Sc_t quanta / age     {prm.sc_t_quanta:g} / {prm.sc_t_age:g}",
        f"  flux source           {flux_src}",
        "",
        "ROOM AND VENTILATION",
        f"  volume                {z0['V']:.1f} m3",
        f"  ventilation flow      {Q_in:.4f} m3/s  ->  ACH = {z0['ACH']:.2f} 1/h",
        f"  nominal time V/Q      {z0['V']/Q_in/60:.1f} min",
        f"  mean air age (vol.)   {np.average(age, weights=geo.vol)/60:.1f} min",
        "",
        "ZERO-DIMENSIONAL MODEL (paper Sec. 2.5)",
        f"  t_char = 1/k          {z0['t_char_min']:.1f} min",
        f"  q_st                  {z0['q_st']:.3e} quanta/m3",
        f"  risk (steady, Eq. 6)  {100*z0['R_steady']:.4f} %",
        f"  risk (time-averaged q, Eq. 13) {100*z0['R_transient']:.4f} %",
        "",
        "CFD MODEL",
        f"  room-average q(t_end) {np.average(q_t, weights=geo.vol):.3e} quanta/m3",
        f"  room-average q_st     {np.average(q_st, weights=geo.vol):.3e} quanta/m3",
        "",
        "  Most exposed susceptible persons (head-zone averages):",
        f"  {'zone':28s} {'risk Eq.8 %':>12s} {'risk Eq.6 %':>12s} {'Eq.6 / 0D':>10s} {'age min':>8s}",
    ]
    for r in susc[:10]:
        lines.append(f"  {r['zone']:28s} {100*r['risk']:12.4f} {100*r['risk_steady']:12.4f} "
                     f"{r['risk_steady_over_0D']:10.2f} {r['air_age']/60:8.1f}")
    if susc:
        lines.append(f"  average over all susceptible heads: risk {100*np.mean([r['risk'] for r in susc]):.4f} % "
                     f"(Eq. 8), {100*np.mean([r['risk_steady'] for r in susc]):.4f} % (Eq. 6)")
    lines.append(f"\nWall time {time.time()-t_start:.0f} s")
    summary = "\n".join(lines)
    with open(base + "_summary.txt", "w") as fh:
        fh.write(summary + "\n")
    print("\n" + summary)

    if args.png:
        zp = args.head_height
        if zp is None:
            hz = [r["z"] for r in heads if "profesor" not in r["zone"]] or [1.2]
            zp = float(np.mean(hz))
        print(f"\nPlotting contours at z = {zp:.2f} m")
        for pth in plot_head_level(base, mesh, geo, fields, heads, zp, prm):
            print(f"  {pth}")


if __name__ == "__main__":
    main()
