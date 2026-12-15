# Encoding radial correlations in multimode fibers

*Customizing the spatial memory effect through transmission matrices and wavefront shaping*

MATLAB research code accompanying Section 23, **Encoding radial correlations in multimode fibers with wavefront shaping**, by Sarp Feykun Şener, Mert Ercan and Hasan Yılmaz, in [Roadmap on computational methods in optical imaging and holography [invited]](https://doi.org/10.1007/s00340-024-08280-3), *Applied Physics B* **130**, 166 (2024).

## Motivation

Light transmitted through a multimode fiber forms a complex speckle pattern because its guided modes accumulate different propagation phases. A small change in the incident wavefront can substantially change the transmitted field, making it difficult to scan an image or focus across the output facet without recalculating the input wavefront.

The optical memory effect describes correlations between output fields when a known spatial transformation is applied to an input field. Circular multimode fibers naturally exhibit rotational correlations due to their geometry, but their radial translation correlations are limited. This restricts the range over which an input displacement can produce a predictable displacement at the output.

Instead of relying on the intrinsic memory effect of the medium, this work uses the fiber transmission matrix to construct input wavefronts with a customized radial correlation. The target displacement is chosen in advance, and the corresponding input field is obtained from a memory operator. In particular, the method can produce high correlation at a prescribed displacement even after the output has decorrelated at intermediate displacements.

![Conventional versus shaped illumination of a multimode fiber](figures/radial_memory_concept.webp)

*Conceptual illustration: a conventional incident field produces poorly correlated output speckles under radial translation, while a suitably shaped incident field can preserve or recover the translated speckle pattern. Figure 46 from Şener, Ercan and Yılmaz, Section 23 of the 2024 Roadmap [1], reproduced without modification under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).*

## Physical principle

### 1. Transmission matrix of the fiber

The complex input and output fields are related by a linear transmission matrix $T$:

$$|E_{\mathrm{out}}\rangle=T|E_{\mathrm{in}}\rangle.$$

We model a straight, ideal circular step-index fiber within the scalar, weak-guidance approximation. Its guided LP modes are found from the continuity conditions at the core-cladding interface. Each mode has a transverse profile $\psi_{lm}(r,\phi)$ and a longitudinal propagation constant $\beta_{lm}$. The radial dependence is expressed using Bessel functions in the core and modified Bessel functions in the cladding.

The normalized frequency is

$$V_{\mathrm{fiber}}=\frac{2\pi a}{\lambda}\sqrt{n_{\mathrm{core}}^2-n_{\mathrm{cladding}}^2},$$

where $a$ is the core radius. For each guided solution the dimensionless transverse parameters satisfy $u^2+w^2=V_{\mathrm{fiber}}^2$, and

$$\beta=\sqrt{k_0^2 n_{\mathrm{core}}^2-u^2/a^2},\qquad k_0=2\pi/\lambda.$$

The sampled mode fields form the columns of the matrix $M$. With the propagation convention used here, the transmission matrix is

$$T=MDM^\dagger,\qquad D_{nn}=e^{-i\beta_n L}.$$

Here $L$ is the fiber length. The negative phase sign follows the complex-conjugation convention of the field reconstruction.

The transmission matrix is calculated using a complete set of normalized Hadamard input patterns. Let $H$ denote the orthonormal Hadamard matrix. Each column of $H$ is projected onto the guided modes, propagated through the fiber and reconstructed in the spatial basis. The resulting output fields are collected in a matrix $T_{\mathrm{H}}$. The spatial transmission matrix is recovered as

$$T=T_{\mathrm{H}}H^\dagger.$$

This procedure is analogous to measuring a transmission matrix experimentally with Hadamard illumination.

### 2. Encoding a radial translation

Let $X(r_i)$ translate the incident wavefront, and $X^\dagger(r_o)$ compensate for the desired translation at the output. Comparing

$$|U_1\rangle=T|\psi\rangle,\qquad |U_2\rangle=X^\dagger(r_o)TX(r_i)|\psi\rangle$$

allows us to test whether translating the input produces the desired translation of the transmitted speckle field.

Following Eq. (18) of the roadmap [1] and the operator approach introduced for angular memory effects in [2], the underlying memory operator is

$$Q_0(r_i,r_o)=T^+X^\dagger(r_o)TX(r_i),$$

where $T^+$ denotes the Moore-Penrose pseudoinverse. In a full-column-rank setting this is $(T^\dagger T)^{-1}T^\dagger$. If an incident state is an exact eigenstate of $Q_0$ and the relevant transmission map is invertible, the translated, compensated output is proportional to the original output. More generally, projection and transmission losses can prevent exact proportionality.

The present simulation uses equal input and output displacement magnitudes, along one fixed transverse direction. Its discrete shift convention is $T_j=P_jTP_j^\dagger$, with $P_j$ a circular shift by $j$ pixels along the first image dimension. In the notation above this corresponds to $X=P_j^\dagger$.

### 3. Modal projection and eigenstate selection

After constructing the spatial transmission matrix, the unshifted and shifted matrices are projected onto the sampled fiber-mode basis:

$$T_{1M}=M^\dagger TM,\qquad T_{2M}(j)=M^\dagger P_jTP_j^\dagger M.$$

The memory operator is then evaluated in this modal basis:

$$Q_0=T_{1M}^+T_{2M}(j_{\mathrm{target}}).$$

We diagonalize the Hermitian, phase-selected part of this operator:

$$Q=\frac{e^{i\varphi}Q_0+e^{-i\varphi}Q_0^\dagger}{2},\qquad Qv_n=q_n v_n.$$

The incident field corresponding to eigenvector $v_n$ is reconstructed as $Mv_n$. The default is $\varphi=0$. The Hermitian operator is a real-overlap optimization in the unitary, orthonormal limit. Its eigenstates need not be eigenstates of the non-Hermitian $Q_0$, and its eigenvalue is not generally equal to the normalized field correlation. The actual correlation is therefore evaluated separately.

Eigenstates are sorted by ascending eigenvalue. Set `v = 130` in the main script to select the representative eigenstate shown here, or `v = []` to select the largest eigenvalue. The largest eigenvalue is not necessarily the best choice for every objective: extending the correlation range and recovering correlation at a specific displacement are different tasks. Inspect the correlation curve, the target overlap and the modal participation before selecting an eigenstate. Index 130 is an illustrative choice, not a universal optimum.

### 4. Field correlation and participation number

For a chosen eigenvector $v_n$, the simulation calculates

$$U_1=T_{1M}v_n,\qquad U_2(j)=T_{2M}(j)v_n,$$

and the normalized field overlap

$$C(j)=\frac{|U_1^\dagger U_2(j)|}{\|U_1\|\,\|U_2(j)\|}.$$

Here $C=1$ means identical normalized fields up to a global phase, while $C=0$ means orthogonal fields in the projected coefficient space. This is a **complex field correlation**, not an intensity correlation. It is evaluated in the projected modal-coefficient space, which can differ from the full spatial-field overlap on a finite grid. A normalized random complex modal input provides a reference curve.

The participation number (PN) describes how broadly an eigenstate is distributed across the modal basis:

$$\mathrm{PN}_n=\frac{\left(\sum_k |v_{kn}|^2\right)^2}{\sum_k |v_{kn}|^4}.$$

A single occupied mode gives PN = 1; equal modal weights over $m$ modes give PN = $m$. For a random complex normalized coefficient vector, PN is typically near $m/2$ at large $m$. A high PN does not imply a high correlation: the eigenstate diagnostics plot shows both quantities separately.

## MATLAB files and workflow

The main script calls four supporting functions for fiber-mode calculation and memory encoding.

| MATLAB file | Purpose |
|---|---|
| [`radial_memory_effect.m`](radial_memory_effect.m) | **Main entry point.** Sets fiber and simulation parameters, constructs the spatial transmission matrix using Hadamard input patterns, calls the mode generator and memory encoder, and produces all figures. |
| [`encode_radial_memory.m`](encode_radial_memory.m) | Core memory-encoding algorithm. Builds shifted transmission matrices, constructs the operator, diagonalizes it and evaluates correlation versus translation for a selected eigenstate and random input. Can also be used independently with a supplied transmission matrix. |
| [`generate_fiber_modes.m`](generate_fiber_modes.m) | Reconstructs and normalizes the sampled complex LP mode fields from the guided solutions, returning the mode profiles and propagation constants. |
| [`solve_lp_modes.m`](solve_lp_modes.m) | Finds guided modes by scanning the characteristic equation and refining bracketed roots with `fzero`. Returns radial order, angular order, transverse parameters and propagation constants. |
| [`fiber_characteristic_equation.m`](fiber_characteristic_equation.m) | Evaluates the scalar step-index characteristic equation used by the root solver. |

The execution order is:

```text
radial_memory_effect.m
    ├── generate_fiber_modes.m
    │   └── solve_lp_modes.m
    │       └── fiber_characteristic_equation.m
    └── encode_radial_memory.m
        └── memory operator → eigenstates → correlation
```

## Running the simulation

Open the repository folder in MATLAB, then open and run **`radial_memory_effect.m`**. The script is organized into eight sections with explanatory comments. Use **Run Section** to explore intermediate results after running the preceding sections.

MATLAB R2020a or later is recommended for the plotting and export commands. No additional toolbox is intended to be required. The Hadamard calculation requires a supported Hadamard matrix order (the default N = 4096 is supported). The full complex spatial transmission matrix occupies 256 MiB at the default grid size, and the calculation requires additional working memory.

### Main parameters

All settings are grouped at the top of the main script. Lengths are expressed in micrometers unless otherwise indicated.

| Parameter | Default | Description |
|---|---:|---|
| `N` | 4096 | Total spatial pixels, corresponding to a 64 × 64 grid |
| `n_Core`, `n_Cladding` | 1.468, 1.451 | Core and cladding refractive indices |
| `core_radius` | 25 µm | Fiber core radius |
| `lambda` | 1 µm | Optical wavelength |
| `fiber_L` | 100,000 µm | Fiber length (10 cm) |
| `pixel_size` | 1 µm | Grid sampling interval |
| `include_negative_l` | `false` | Nonnegative angular orders; `true` adds degenerate negative-order partners |
| `jlist` | `0:10` | Translation values in integer pixels; include zero for reference plots |
| `shift_val` | `1` | Encoded displacement, in pixels (not a MATLAB index) |
| `v` | `130` | Selected eigenstate in ascending eigenvalue order; `[]` selects the largest eigenvalue |
| `param` | `0` | Phase in the Hermitian memory operator, in radians |
| `save_figures` | `false` | Enable PNG export to `figures/`; filenames include the target displacement |

For correlation recovery beyond the small-displacement range, change `shift_val` to `5` and run the main script again. If changing the mode count, select a valid eigenvector index or use `v = []`.

### Using the encoder separately

```matlab
% T: a dense N-by-N transmission matrix; M: N-by-m modal field matrix
% Encode a displacement of 5 pixels and scan from 0 to 10 pixels.
opts = struct('eigen_index',130,'return_full_T2',false);
[Q,T2,C,result] = encode_radial_memory(T,M,5,0:10,true,opts);
```

The example assumes at least 130 modes. With `return_full_T2=false`, `T2` is empty and `result.T2M` contains the projected matrices. Set the option to `true` only if you require full spatial matrices, since these can be large. The main script constructs the full spatial transmission matrix `T1` and passes it to the encoder. Each shifted spatial matrix is processed individually, so the complete stack need not be stored. The `result` structure also includes the eigenvectors, sorted eigenvalues, selected index, random reference curve and reconstructed output fields.

## Numerical results and figures

### Radial correlation: extended range and recovery

![Two representative radial correlation curves](figures/radial_correlation_comparison.webp)

For the target $r/a=0.04$ (one pixel), the encoded eigenstate retains a high overlap at small translations and exhibits a broader correlation envelope than the random input. For the target $r/a=0.20$ (five pixels), the field overlap first falls to approximately 0.16 at $r/a=0.08$ before recovering to 0.80 at the target. The corresponding encoded correlations at the one- and five-pixel targets are approximately 0.95 and 0.80, respectively. Orange markers indicate the encoded displacements. The lines connect the sampled integer-pixel translations; they do not represent additional calculated intermediate points.

### Speckle decorrelation and recovery

![Output field intensity at reference, intermediate and target displacements](figures/output_speckles_target_5px.webp)

The top row shows the reconstructed, output-shift-compensated speckle intensity for eigenstate 130 encoded at five pixels. The bottom row shows the random input for the same displacements. The encoded-state correlation drops from 1.00 to 0.16 at the intermediate shift and recovers to 0.80 at the target; the random input instead drops from 1.00 to 0.29 and then 0.10. Each row has a common relative-intensity normalization across shifts. The colorbars are independent between rows, so the images do not constitute an absolute optical power comparison between input states.

### Eigenstate spectrum and modal participation

![Memory operator eigenvalues and participation versus target correlation](figures/eigenstate_diagnostics_target_5px.webp)

For the five-pixel target, the left panel shows the Hermitian operator spectrum in ascending eigenvalue order, highlighting eigenstate 130. The right panel relates each eigenstate's participation number to its field correlation at the target, with color indicating the operator eigenvalue. The selected eigenstate has an eigenvalue of approximately 0.71, a target correlation of 0.80, and a participation number near 55. The scatter shows that large absolute correlations can occur for both positive and negative eigenvalues and that participation number alone does not determine correlation. This is because the absolute field overlap is insensitive to an overall phase, whereas the Hermitian operator selects a phase-sensitive score.

These are the supplied final result figures for the illustrated parameter settings. The correlation comparison combines two targets; the MATLAB main script generates the figures for one target at a time. The random reference may differ between runs or implementations. The diagnostics image uses a narrower participation-number axis than the default MATLAB plot. Set `save_figures = true` to export the script's figures. These examples demonstrate the behavior reported in the roadmap without claiming an exact reproduction of its Figure 47.

## Model assumptions and numerical conventions

- **Modal basis:** The default includes 159 modes with nonnegative angular order. Setting `include_negative_l = true` includes the other degenerate angular branch, yielding 307 scalar modes for these parameters, without polarization degeneracy.
- **Spatial sampling:** The normalized displacement is $r/a=j\,\Delta x/a$, with pixel spacing $\Delta x$ and core radius $a$. The default one- and five-pixel displacements correspond to $r/a=0.04$ and $0.20$. The published examples have different displacement labels; the illustrative results here are not exact reproductions of Figure 47.
- **Boundary conditions:** Translations use circular shifts. The finite computational aperture and root-search margin near cutoff can affect the results. Grid sampling, wraparound and mode convergence should be considered when varying the fiber parameters.
- **Physical model:** The default simulation describes an ideal scalar step-index fiber, without explicit bending, disorder or polarization coupling. The memory encoder also accepts a supplied dense transmission matrix.

## Attribution

Research code: Sarp Feykun Şener, ECOS Lab, Bilkent University, UNAM (2023). The publication credits the [MMF-simulation](https://github.com/szuyul/MMF-simulation) project by S. Y. Lee for fiber-mode simulation tools.

## A faster numerical formulation

When revisiting this work several years after writing the original MATLAB code, with the help of ChatGPT (GPT), I realized that the transmission-matrix calculation could be substantially simplified. The original implementation follows the experimental procedure of sending a complete set of Hadamard patterns through the fiber. In a numerical simulation, however, the modal fields and propagation constants are already known, so this procedure is not necessary.

Let $M$ be the matrix of sampled fiber modes, $D=\operatorname{diag}(e^{-i\beta_n L})$ the diagonal propagation matrix, and $H$ the normalized Hadamard matrix. Propagating the Hadamard input patterns gives $T_{\mathrm H}=MDM^\dagger H$. Since $HH^\dagger=I$, the spatial transmission matrix can be obtained directly:

$$T=T_{\mathrm H}H^\dagger=MDM^\dagger.$$

In MATLAB:

```matlab
D = diag(exp(-1i*beta_arr(:)*fiber_L));
T1 = M*D*M';
```

The calculation can be reduced further because the memory operator in this simulation is evaluated in the modal basis. Defining the Gram matrix $G=M^\dagger M$ gives

$$T_{1M}=M^\dagger TM=GDG.$$

Similarly, for the circular translation operator $P_j$, defining $A_j=M^\dagger P_jM$ gives

$$T_{2M}(j)=M^\dagger P_jTP_j^\dagger M=A_jDA_j^\dagger.$$

The translated matrices can therefore be computed by shifting the mode profiles rather than the full spatial transmission matrix:

```matlab
D = diag(exp(-1i*beta_arr(:)*fiber_L));
G = M'*M;
T1M = G*D*G;

pixel_indices = reshape(1:N, sqrt(N), sqrt(N));
T2M = complex(zeros(size(M,2), size(M,2), numel(jlist)));

for j = 1:numel(jlist)
    p = circshift(pixel_indices, [jlist(j), 0]);
    A = M'*M(p(:),:);
    T2M(:,:,j) = A*D*A';
end
```

For the default simulation ($N=4096$ spatial pixels and 159 modes), each projected matrix contains 25,281 elements instead of 16,777,216 in the full spatial matrix, approximately 664 times fewer. A complex double-precision matrix of these sizes requires about 0.39 MiB and 256 MiB, respectively. These are storage comparisons, not measured execution-speed improvements.

This is an algebraically equivalent formulation for the ideal modal propagation model used here, up to numerical roundoff. In particular, retaining $G$ avoids assuming that the sampled modes are perfectly orthonormal. The shortcut relies on the known modal factorization of $T$ and cannot in general be applied directly to an arbitrary experimentally measured transmission matrix.

The scripts in this repository retain the original Hadamard-based transmission-matrix construction. The alternative above is provided for readers interested in a more computationally efficient implementation; it is not an active option in the supplied scripts.

## Selected references

1. S. F. Şener, M. Ercan and H. Yılmaz, “Encoding radial correlations in multimode fibers with wavefront shaping,” Section 23 in J. Rosen *et al.*, [Roadmap on computational methods in optical imaging and holography [invited]](https://doi.org/10.1007/s00340-024-08280-3), *Applied Physics B* **130**, 166 (2024).
2. H. Yılmaz, M. Kühmayer, C. W. Hsu, S. Rotter and H. Cao, [Customizing the Angular Memory Effect for Scattering Media](https://doi.org/10.1103/PhysRevX.11.031010), *Physical Review X* **11**, 031010 (2021).
