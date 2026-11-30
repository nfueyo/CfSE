# quanta_risk.py: notes on the model and its implementation

Working notes for the future presentation. They follow Fueyo, Cubero and Güemes, *Transmission Risk of Airborne Diseases Indoors Using CFD: Application to COVID-19* (Indoor Air draft, 2021). Equation numbers (Eq. n) refer to the paper.

## 1. Physical model

**Flow.** Isothermal, turbulent, steady RANS flow, computed once in Fluent. The script freezes this flow and reads the face mass fluxes `SV_FLUX` and the turbulent viscosity `SV_MU_T` from the `.dat.h5` file. This is the "solution strategy for steady flows" of Sec. 2.4: the flow is solved once and the passive scalars are solved afterwards on the frozen field.

**Air age, Eq. 3.** Da/Dt = 1 in Lagrangian form. In Eulerian, time-averaged form:

  ∇·(v a) − ∇·(Γ_a ∇a) = 1, with Γ_a = ν_t/Sc_a and Sc_a = 1.

The boundary conditions are a = 0 where fresh air enters and ∂a/∂n = 0 everywhere else.

**Quanta, Eq. 4.**

  ∂q/∂t + ∇·(v q) − ∇·(D_q ∇q) = −k_c q + S_q

- D_q = ν_t/Sc_t, with Sc_t = 0.8 (the paper's base case; its sensitivity runs used 0.5 to 1.0).
- k_c = 0.62 h⁻¹ is the inactivation rate. Surface deposition is neglected, which is conservative.
- S_q = E_q(1 − η_ex), spread over the infector's head zone. E_q = 2.3 quanta/h for resting breathing, and η_ex = 0.5 for a surgical mask.
- The draft prints the diffusion term with a "+" sign on the left-hand side, which is a typo. The code uses the correct sign.

**Dose–response, Eqs. 5–8.** A quantum is the dose that infects 1 − e⁻¹ = 63.21 % of the people who inhale it.

- Eq. 5: R = 1 − exp[−(1−η_in) I ∫₀ᵗ q dτ]
- Eq. 6 (steady, conservative): R = 1 − exp[−(1−η_in) I q_st t]
- Eq. 8 (recursive, used along the transient): Rⁿ = 1 − (1−Rⁿ⁻¹) exp[−(1−η_in) I qⁿ Δt]

The values used are η_in = 0.3 and I = 0.49 m³/h. The paper does not state I. 0.49 m³/h reproduces the paper's 0D risk of 0.0126 % (V = 480 m³, ACH = 4.85, 50 min), so it was adopted.

**0D box model, Eqs. 9–14.** These give the reference values for comparison:

- k = Q/V + k_c
- q_st = E(1−η_ex)/(V k)
- t_char = 1/k

The CFD-to-0D risk ratio, taken head by head, reproduces Fig. 3 (right) of the paper.

## 2. Numerical method (what the students re-implement)

**Mesh from faces.** Each face carries its nodes, its owner cell c0 and its neighbour cell c1 (c1 = 0 at boundaries). This is the native Fluent data structure, and it is enough for any cell shape.

- Face area vector: the polygon is split into triangles around its centre and the triangle area vectors are summed. The vector is oriented from c0 to c1, so it points outward at boundaries.
- Cell volume and centroid: the cell is split into pyramids, one per face, with the apex at the approximate centre. Each pyramid has volume (x_f − x_apex)·A_f/3.

**Finite-volume discretisation.** Integrate over cell P and apply Gauss's theorem:

  Σ_f [F_f φ_f − Γ_f (∇φ)_f·A_f] = S_P V_P

- Convection uses first-order upwind: φ_f = φ_P if F_f > 0, otherwise φ_N.
- Diffusion uses the two-point orthogonal approximation D_f = Γ_f |A_f|² / (A_f·d_PN), with Γ_f taken as the harmonic mean of the two cell values.
- The resulting matrix is L_PP = Σ max(F,0) + Σ D and L_PN = −max(−F,0) − D. It is an M-matrix, so the solution is bounded.
- Boundaries: where air leaves, zero gradient (only L_PP += F). Where air enters, including backflow, φ_b = 0 with a diffusion term to the face. Walls carry no flux.

**Time integration.** Implicit Euler: (V/Δt + B) qⁿ = (V/Δt) qⁿ⁻¹ + S, with B = L + k_c V. It is unconditionally stable and keeps q ≥ 0. The matrix is constant, so its ILU preconditioner is built only once.

**Key result: the dose identity (a good slide).** Add the implicit-Euler equations of all N steps. The V q terms telescope, and in every cell, exactly:

  V q^N + B D^N = S t_end, where D^N = Σ qⁿ Δt is the dose,

so D^N = B⁻¹(S t_end − V q^N). The dose, and therefore the risk, depends on Δt only through the final concentration q^N. By 50 min the room is close to steady state (t_char ≈ 12 min), so large steps are enough. The default is Δt = 300 s (10 steps). The identity is checked numerically at the end of each run (6·10⁻⁷).

Why this matters in practice: the mesh has cell volumes from 1·10⁻⁷ to 0.07 m³, so with Δt = 10 s the Courant number is around 100 and every step needs about 100 Krylov iterations. 300 steps took more than an hour in SciPy, while 10 steps take about 10 min.

**Risk accumulation.** Eq. 8 is accumulated in log form: ln(1−R) −= (1−η_in) I q Δt, and R = −expm1(·). This keeps full precision at risks around 10⁻⁵.

**Linear solvers.** SciPy BiCGSTAB with an ILU preconditioner (`spilu`, drop_tol 1e-5, fill 4), falling back to GMRES. The right-hand side is normalised to avoid false breakdowns. Tolerances are 1e-7 for the steady solves and 1e-6 per time step; tighter values give identical risks. Timings for one run on 945k cells (4-core cloud VM, single-threaded SciPy):

- reading and geometry: about 30 s
- air age: about 1.5 min
- steady quanta: about 1.5 min
- 10 transient steps: about 7 min
- output: about 1 min

Faster options to discuss with the students: pyamg's AIR solver (8 iterations per solve, but an expensive set-up), numba, or PETSc.

**Fluxes.** The script uses Fluent's own mass flux `SV_FLUX`, which conserves mass to the solver's convergence level (Σ|div|/Q ≈ 3·10⁻⁵ here). Its sign relative to our face orientation is checked against u_f·A_f (correlation 0.995).

**Verification built into the script:**

- Global quanta balance at steady state: emitted = exhausted + inactivated. It closes to 0.1 % on the classroom case.
- Continuity residual of the face fluxes.
- Room-mean air age compared with the nominal time V/Q: 13.7 min against 13.5 min. For a perfectly mixed room they are equal.

## 3. Output and Fluent import

- `.ip` file, Fluent interpolation format version 3: header, field names, then (x)(y)(z)(field…) blocks, with one point per cell centroid. Five UDS are needed in the case before File › Interpolate. The names `uds-N-scalar` are an assumption and can be changed with `--ip-names`.
- `_cells.csv` (all fields per cell), `_heads.csv` (risk of every student), `_history.csv` (max q and total quanta against t), and `_summary.txt`.
- PNGs (`--png`) show a horizontal plane at the mean height of the student heads, with linear interpolation of the cell values, masked outside the fluid. They use a red-is-worse colour map, as in the paper, and a log scale for q and R.

## 4. Assumptions to discuss with the students

- A1: constant density.
- A2: a laminar diffusivity ν/Sc_lam is added to ν_t/Sc_t.
- A3: first-order upwind is used for the age as well, although the paper used second order for it, so the age is slightly more diffused.
- A4: fresh air enters through every inflow face.
- A5: the source is a volume source over the head zone rather than a point source.
- A6: I = 0.49 m³/h.
- A7: virus data other than SARS-CoV-2 are indicative literature values to be checked.
- A8: no deposition, which can be lumped into k_c.

## 5. Case used for testing (classroom.cas.h5 / classroom.dat.h5)

- Fluent 2020 R2, 945,434 tetrahedra, room volume 461.6 m³.
- Pressure inlets `ventana50a–d` (p0 = 0.55 Pa), pressure outlets `puerta1/2`.
- 35 student head zones plus the teacher (`part-cabeza_*`), all fluid.
- Ventilation 0.569 m³/s, ACH 4.44 h⁻¹ (paper base case: 4.85).
- This is a different mesh from the paper's 1.8M polyhedral one, so the numbers are expected to be close but not identical.

## 6. Ideas for the presentation (later)

1. Motivation: the aerosol route and the limits of box models.
2. The quantum concept and Wells–Riley dose–response.
3. The equations, the age analogy, and the boundary conditions.
4. Frozen-flow strategy: why it is cheap.
5. FV on Fluent's face-based mesh: geometry, upwind, M-matrix.
6. Transient versus steady risk (Eq. 6 against Eq. 8) and the recursive formula.
7. Results: age, q and R maps, the risk table, and the comparison with 0D.
8. Verification and sensitivity: Sc_t, k_c, Δt, mask scenarios, other viruses.
