---
name: ecsw-3d-implementation
description: Comprehensive workflow, step-by-step debug protocol, and mathematical guide for implementing 3D Isogeometric Analysis (IGA) with Energy-Conserving Sampling and Weighting (ECSW) hyper-reduction.
---

# 3D ECSW Hyper-Reduction for Isogeometric Analysis (IGA)

This skill documents the complete step-by-step mathematical formulation, audit diagnostic protocol, and software architecture for building 3D ECSW (Energy-Conserving Sampling and Weighting) hyper-reduction in web-based IGA simulators.

---

## Step-by-Step ECSW Algorithm & Debugging Protocol

### Step 1: Snapshot Collection & POD Basis (SVD)
1. Solve Full Order Model (FOM) under $N_s$ varying load cases or parameter configurations: $\mathbf{U}_{snap} = [\mathbf{u}^{(1)}, \mathbf{u}^{(2)}, \dots, \mathbf{u}^{(N_s)}] \in \mathbb{R}^{N_{dof} \times N_s}$.
2. Perform Singular Value Decomposition (SVD): $\mathbf{U}_{snap} = \mathbf{U}_{svd} \mathbf{\Sigma} \mathbf{V}_{svd}^T$.
3. Truncate to $k$ dominant singular values to form reduced basis $\mathbf{\Phi} \in \mathbb{R}^{N_{dof} \times k}$.
4. **Diagnostic Check:** Verify orthonormality $\mathbf{\Phi}^T \mathbf{\Phi} = \mathbf{I}_{k \times k}$ and check singular value decay $\sigma_1 / \sigma_k$.

### Step 2: Projection Matrix Assembly ($\mathbf{G}$ Matrix)
1. For each element $e \in \{1, \dots, E\}$ and snapshot $s \in \{1, \dots, N_s\}$, compute element internal force vector $\mathbf{f}_{int, e}^{(s)}$.
2. Project onto reduced basis: $\mathbf{g}_{e, s} = \mathbf{\Phi}^T \mathbf{f}_{int, e}^{(s)} \in \mathbb{R}^k$.
3. Stack into matrix $\mathbf{G} \in \mathbb{R}^{(k \cdot N_s) \times E}$, where column $e$ is $\mathbf{G}_e = [\mathbf{g}_{e,1}^T, \dots, \mathbf{g}_{e,N_s}^T]^T$.
4. Target vector: $\mathbf{c} = \mathbf{G} \cdot \mathbf{1}_{E \times 1}$.
5. **Diagnostic Check:** Log matrix dimensions $(k \cdot N_s) \times E$ and target norm $\|\mathbf{c}\|_2$.

### Step 3: Greedy OMP / NNLS Sparse Weight Optimization
1. Initialize residual $\mathbf{r}_0 = \mathbf{c}$, active set $\mathcal{E}_0 = \emptyset$.
2. Loop $m = 1, 2, \dots, m_{max}$:
   - Select candidate element: $e^* = \arg\max_{e \notin \mathcal{E}_{m-1}} \frac{|\mathbf{G}_e^T \mathbf{r}_{m-1}|}{\|\mathbf{G}_e\|_2}$.
   - Add to active set: $\mathcal{E}_m = \mathcal{E}_{m-1} \cup \{e^*\}$.
   - Solve non-negative sub-problem: $\min_{\mathbf{w}_{\mathcal{E}_m} \ge 0} \|\mathbf{G}_{\mathcal{E}_m} \mathbf{w}_{\mathcal{E}_m} - \mathbf{c}\|_2^2$.
   - Update residual: $\mathbf{r}_m = \mathbf{c} - \mathbf{G}_{\mathcal{E}_m} \mathbf{w}_{\mathcal{E}_m}$.
   - Relative Error: $\varepsilon_{rel} = \frac{\|\mathbf{r}_m\|_2}{\|\mathbf{c}\|_2}$.
3. **Diagnostic Check:** Log each iteration $m$, selected element $e^*$, weight $w_{e^*}$, residual norm $\|\mathbf{r}_m\|_2$, and relative force error percentage.

### Step 4: Online Hyper-ROM Assembly & Solve
1. Assemble reduced stiffness matrix using **only** active elements $e \in \mathcal{E}_{ECSW}$:
   $$\mathbf{K}_{ECSW} = \sum_{e \in \mathcal{E}_{ECSW}} w_e (\mathbf{\Phi}_e^T \mathbf{K}_e \mathbf{\Phi}_e) \in \mathbb{R}^{k \times k}$$
2. Project external force: $\mathbf{f}_{ECSW} = \mathbf{\Phi}^T \mathbf{f}_{ext} \in \mathbb{R}^k$.
3. Solve $k \times k$ system: $\mathbf{K}_{ECSW} \mathbf{q} = \mathbf{f}_{ECSW}$.
4. Reconstruct 3D field: $\mathbf{u}_{3D} = \mathbf{\Phi} \mathbf{q}$.
5. **Diagnostic Check:** Compare online solve time vs FOM solve time, calculate displacement relative error $\|\mathbf{u}_{ECSW} - \mathbf{u}_{FOM}\| / \|\mathbf{u}_{FOM}\|$.
