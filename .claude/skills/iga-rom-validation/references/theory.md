# Theory: geometrically nonlinear IGA and projection-based ROM (as implemented in this repo)

Contents
1. Kinematics and strain (Total Lagrangian)
2. Material law and its validity range
3. Internal force, B_NL and tangent stiffness
4. Newton–Raphson with load stepping
5. Reference-configuration pullback (Phase 5.3 family)
6. Implicit dynamics: Newmark + Rayleigh damping
7. POD by the method of snapshots
8. Galerkin projection
9. ECSW hyper-reduction with NNLS
10. Where each piece lives in the code

---

## 1. Kinematics and strain (Total Lagrangian)

All quantities are referred to the undeformed configuration Ω₀ (coordinates X). With displacement u = (u, v):

- Deformation gradient: F = I + ∇₀u
- Green–Lagrange strain: E = ½(FᵀF − I), i.e. in 2D

  E_xx = u,x + ½(u,x² + v,x²)
  E_yy = v,y + ½(u,y² + v,y²)
  2E_xy = (u,y + v,x) + (u,x u,y + v,x v,y)

E is exact for arbitrarily large rotations: a rigid rotation gives E = 0. That is why the formulation can describe large deflections at all.

## 2. Material law and its validity range

Saint Venant–Kirchhoff (SVK): S = D E, where S is the 2nd Piola–Kirchhoff stress and D the linear-elastic matrix
(plane stress: E/(1−ν²)·[[1,ν,0],[ν,1,0],[0,0,(1−ν)/2]]; plane strain: E/((1+ν)(1−2ν))·[[1−ν,ν,0],[ν,1−ν,0],[0,0,(1−2ν)/2]]).

**Validity:** SVK is the natural model for *large rotations with small strains*. Under large compressive strains it becomes unphysical: in uniaxial compression the force–stretch curve peaks at stretch λ = 1/√3 and then softens, so the compressed side of a strongly bent beam can "collapse" and even flip to tension. Treat results with strains above ~5% as outside the model's validity, and compare against a real material's yield strain (steel ≈ 0.12%) when judging realism.

A thick beam (L/H ≈ 5) cannot reach large rotations without large strains. Geometric-nonlinearity benchmarks therefore use slender beams (L/H ≳ 50).

## 3. Internal force, B_NL and tangent stiffness

Variation of E with respect to the nodal displacements of basis function N_a (derivatives ∂N_a/∂x =: N_a,x):

```
B_NL,a = [ (1+u,x) N_a,x        v,x N_a,x              ]
         [  u,y N_a,y          (1+v,y) N_a,y           ]
         [ (1+u,x) N_a,y + u,y N_a,x   (1+v,y) N_a,x + v,x N_a,y ]
```

- Internal force: f_int,a = ∫_Ω₀ B_NL,aᵀ S dΩ₀
- Tangent stiffness: K_t = K_mat + K_geo
  - K_mat,ab = ∫ B_NL,aᵀ D B_NL,b dΩ₀
  - K_geo,ab = ∫ (∇N_a)ᵀ [[S_xx, S_xy],[S_xy, S_yy]] (∇N_b) dΩ₀ · I₂ (same scalar on the x and y diagonal)

K_geo is the "initial stress" term. It stiffens a beam in tension and softens it in compression, and it is what makes Newton converge quadratically. If a page's Newton converges only linearly, check K_geo first.

**Check:** for a slender cantilever, the ratio nonlinear/linear tip deflection from IGA must match the elastica's ratio (scripts/cantilever-benchmark.js prints both).

## 4. Newton–Raphson with load stepping

For load fraction λ_s = s/N_steps: solve R(u) = λ_s f_ext − f_int(u) = 0 with K_t Δu = R and u ← u + Δu, warm-starting from the previous step. Look for:
- quadratic convergence (residual exponent roughly doubles per iteration, e.g. 1e2 → 1e-1 → 1e-7)
- every step reaching the tolerance; `IGANonlinearSolver.solveNonlinear` does **not** report non-convergence, it only flags NaN divergence, so check `residualHistory` yourself.

## 5. Reference-configuration pullback (Phase 5.3 family)

The notched beam Ω(μ, r) is mapped from a fixed reference beam Ω̂ (centred at Y = 0, height H):

  x = X,  y = Y (1 − 2 d(X)/H),  d(X) = r·exp(−(X−μ)² / (2σ²)),  σ = max(r, 0.4)

so J_φ = [[1, 0], [−2Y d′/H, 1 − 2d/H]], det J_φ = 1 − 2d/H, and

  ∂N/∂x = ∂N/∂X + (2Y d′/H)/det J_φ · ∂N/∂Y,  ∂N/∂y = ∂N/∂Y / det J_φ,  dΩ = det J_φ dΩ̂.

All element integrals are then evaluated on the fixed reference mesh. The DOF layout stays the same for every (μ, r), which is what lets one POD basis and one set of ECSW element indices serve all shapes. The geometry factory applies a 3σ cutoff to d(X) that the analytic pullback does not, so naive and mapped FOMs differ by ~1%. That is expected; larger gaps mean a bug.

## 6. Implicit dynamics: Newmark + Rayleigh damping

M a + C v + f_int(u) = f_ext(t), with C = α_M M + β_K K_t. Newmark average acceleration (β = ¼, γ = ½, unconditionally stable for linear problems):

  a_{n+1} = (u_{n+1} − u_n − Δt v_n)/(βΔt²) − (½−β)/β · a_n,  v_{n+1} = v_n + Δt[(1−γ)a_n + γ a_{n+1}]

Effective tangent: K_eff = K_t (1 + γβ_K/(βΔt)) + M (1/(βΔt²) + γα_M/(βΔt)).

Units matter: with E in MPa (N/mm²), a physical density is in t/mm³ (steel 7.85e-9). ρ = 1 makes the first natural frequency (ω₁ = 1.8751²√(EI/(ρA L⁴))) artificially low, which is fine for a teaching animation. Just don't present the time scale as physical.

## 7. POD by the method of snapshots

Snapshots S = [u₁ … u_ns] (columns). With ns ≪ n_dof, decompose the small correlation matrix C = SᵀS = V Λ Vᵀ. Modes φ_k = S v_k / ‖S v_k‖ (equivalently /√λ_k), energy fraction Σ_{k≤m} λ_k / Σ λ_k.

What matters more than the energy number:
- **What the snapshots contain.** They must cover the operating regime, including the load range, both directions, and the nonlinear (axial-shortening) content. Snapshots at 1/100 of the operating load produce a near-linear basis that misses the nonlinear coupling.
- **Validate out of sample.** A basis trained on the very trajectory it is tested on will look nearly perfect. Test at other amplitudes, frequencies and shapes.
- Zero the clamped DOFs in Φ (Dirichlet conditions are satisfied by construction).

## 8. Galerkin projection

u ≈ Φ q. Reduced operators: M_r = ΦᵀMΦ, K_r = ΦᵀK_tΦ, f_r = Φᵀ(f_ext − f_int(Φq)). The same Newmark/Newton loop then runs on q (size k). Galerkin error = projection error of the basis. If Galerkin is already wrong, fix the basis before touching hyper-reduction.

## 9. ECSW hyper-reduction with NNLS

Galerkin still assembles every element. ECSW (Energy-Conserving Sampling and Weighting; Farhat, Avery, Chapman & Cortial, IJNME 2014) replaces the sum over all elements by a weighted sum over a few:

  Φᵀ f_int(Φq) ≈ Σ_{e ∈ Ẽ} w_e Φ_eᵀ f_e(Φ_e q),  w_e > 0

Training: for each snapshot s and element e, form g_{e,s} = Φᵀ f_e(u_s) ∈ ℝᵏ. Stack column e of G over all snapshots, and set b = G·1 (the exact reduced force). Then solve

  min ‖G w − b‖₂  s.t.  w ≥ 0, stopping when ‖G w − b‖ ≤ τ‖b‖

with Lawson–Hanson NNLS (Lawson & Hanson 1974). Its active set *is* the sampled mesh Ẽ; sparsity comes from stopping early.

Why the weights must be the NNLS weights and positive:
- Positive weights make the reduced system a weighted sum of element energies. It stays symmetric and keeps the energy structure; that's the "energy-conserving" part.
- Replacing them by uniform weights plus a global scale factor fitted to one mode (as the old 5.3b code did) matches that one stiffness number but gets the internal forces wrong in every other direction. That produced 30–90% errors.

Diagnostics to report: number of elements |Ẽ| / n_e, the fit residual ‖Gw−b‖/‖b‖, and the ECSW-vs-Galerkin gap (should be ≪ the Galerkin-vs-FOM gap).

## 10. Where each piece lives in the code

| Piece | File | Notes |
|---|---|---|
| TL nonlinear solver (static, Newton) | app/shared/iga/iga-nonlinear.js `IGANonlinearSolver` | plane strain by default, loads need `type: 'nodal'` |
| Linear + nonlinear 2D solver | app/shared/iga/iga-solver-2d.js `IGA2DSolver` | plane stress; used by 2c/2c1 and 5.3b's naive FOM |
| Mapped TL assembly + pullback | app/simulations/iga-sim-5.3b/src/core/solver.js `assembleMappedNonlinearForceAndStiffness` | §3 + §5 |
| Newmark dynamics, ROM solve | same file, `stepDynamics` | §6, §8 |
| POD + ECSW training | same file, `trainECSW`, `computePOD`, `solveNNLS` | §7, §9 |
| 3D ECSW theory and debugging | .agents/skills/ecsw-3d-implementation/SKILL.md | separate skill for Phase 6 |
