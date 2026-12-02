# `d3_def.x` User Guide

`d3_def.x` computes the defect contribution to the phonon self-energy from the harmonic force constants of a host crystal and a defective supercell. This guide covers the inputs and outputs specific to `d3_def.x`. For input card syntax, `QPOINTS` coordinate conventions, and force-constant conversion tools, see the [Thermal2 manual](https://anharmonic.github.io/thermal2/#qpoints).

## Preparing `mat2R` and `mat2D`

Both inputs contain **second-order force constants** in the Thermal2 format read by `read_fc2`. Supply force constants in Ry/bohr² before applying the mass factors $1/\sqrt{M_iM_j}$. Each file includes structural information, atomic species, and masses. Use the converter output directly to preserve the expected units.

| Parameter | Typical filename | Contents |
|---|---|---|
| `file_mat2` | `mat2R` | Periodic force constants of the pristine host, expressed in the primitive cell. Each lattice vector on the reference grid has a `3*nat × 3*nat` block. |
| `file_mat3` | `mat2D` | **Complete** force constants of the defective supercell. The supercell grid is `1,1,1`, with one `3*nat_sc × 3*nat_sc` block. |

Thermal2 shares the name `file_mat3` across several programs. In `d3_def.x` it refers to a second **harmonic** input file. Supply the complete supercell matrix, since the program constructs the defect perturbation by subtracting the periodic host reference. [Reading the inputs and constructing the perturbation](../thermal2/PROGRAM_def.f90#L33)

### Pristine host

1. Run the electronic calculation for the reference cell with `pw.x`, then use `ph.x` to compute harmonic dynamical matrices on a uniform, unshifted $q$ grid. Set `ldisp=.true.` and specify `nq1`, `nq2`, and `nq3`. Keep the grid information file and all the dynamical matrix files.
2. Convert the dynamical matrices to **periodic** force constants with `d3_q2r.x -f 0`. `d3_def.x` recenters the host force constants after reading them. Use a reference grid dense enough for the intended calculation. If the grid in `mat2R` differs from `sc_grid`, the program interpolates the host reference onto the supercell grid.

```bash
d3_q2r.x -d host.dyn -o mat2R -f 0
```

`host.dyn` is the `fildyn` prefix used in the `ph.x` calculation. [ph.x input reference](https://www.quantum-espresso.org/Doc/INPUT_PH.html) · [d3_q2r.x options](../thermal2/PROGRAM_q2r.f90#L68)

### Defective supercell

1. Build the supercell by replicating the three lattice vectors defined in `mat2R` according to `sc_grid`. The program assumes diagonal replication in the basis of the host lattice vectors. Keep the supercell aligned with the host and use the same origin. A typical setup relaxes the atomic positions around the defect while keeping the supercell lattice vectors fixed to the replicated host.
2. Introduce **one defect**. For a substitution, label the impurity as an atomic species distinct from the host atom it replaces. For a vacancy, remove one atom. For an inclusion, add one atom. The program distinguishes these cases by the atom count and identifies the defect using atomic positions and species. After relaxation, the atomic positions must still allow an unambiguous mapping onto the host lattice.
3. Compute the full dynamical matrix at $\Gamma$ for the **defective supercell**. In `ph.x`, you can set `ldisp=.true.` and `nq1=1, nq2=1, nq3=1` to generate the grid information expected by `d3_q2r.x`. Compute the entire matrix, including blocks that couple atoms far from the defect.
4. Convert the result with `d3_q2r.x -f 0` and set `file_mat3` to the resulting file. The program applies centering to the perturbation constructed from the two inputs.

```bash
d3_q2r.x -d defect.dyn -o mat2D -f 0
```

For a two-atom host cell and `sc_grid=4,4,4`, the pristine supercell has 128 atoms. The corresponding `mat2D` contains 128 atoms for a substitution, 127 for a vacancy, or 129 for a single inclusion. Its internal grid is `1,1,1` in all three cases. The atomic ordering may differ between the two files because the program maps atoms by position. If you obtain the force constants from finite differences, export them in the same periodic Thermal2 format with consistent structural data and units. [Atomic mapping](../thermal2/quter_defect.f90#L74) · [Example inputs](../Examples/def/)

## The `&definput` namelist

### Method and observable

| Parameter | Values and meaning |
|---|---|
| `mode` | `'1b'` selects first Born, `'fb'` selects Full Born with the scattering matrix $T$, and `'dca'` selects self-consistent DCA. You can combine methods, for example `'fb dca'`. |
| Contributions selected by `mode` | In `fb` and `dca`, append `mass` to keep only the mass contrast or `fc` to keep only the force-constant perturbation. Use at most one of these qualifiers, for example `'fb dca fc'`. With neither qualifier, the calculation includes both contributions. The `1b` branch uses the force-constant perturbation. |
| `calculation` | `'self'` writes the diagonal self-energy, `'selfmat'` writes the full DCA self-energy matrix, `'lw'` computes on-shell linewidths, `'spf-def'` computes the spectral function, `'dos'` computes the density of states, and `'test'` runs the diagnostic case. |
| `conc` | Fraction of eligible sites occupied by defects, between 0 and 1. For example, `0.10` denotes 10% of eligible sites. Set this explicitly for a defect calculation. The default is zero. |

Use `mode='dca'` with `calculation='selfmat'`. For `'dos'`, use an output grid that samples the Brillouin zone. For the momentum dependence along a direction, specify a path in `QPOINTS`. [Method selection](../thermal2/PROGRAM_def.f90#L201) · [DCA outputs](../thermal2/dca.f90#L707) · [Full Born outputs](../thermal2/defect.f90#L490)

### Grids, frequencies, and acoustic sum rules

| Parameter | Meaning |
|---|---|
| `sc_grid` | Three replication factors for the **defective supercell**. If omitted, the program uses the original grid stored in `mat2R`. Set it explicitly when the supercell differs from that grid. |
| `nk` | Three positive integers for the internal phonon integration grid. For DCA, each component must be a multiple of the corresponding component of `dca_grid`. |
| `n_omega` | Number of frequencies. The default is 1. For a value greater than 1, the program samples uniformly from zero to the maximum phonon frequency on the integration grid used by the method. Different methods can therefore report slightly different frequency grids. |
| `e0` | Frequency in `cm⁻¹` when `n_omega=1`. The default is zero. For `lw` with `fb` or `dca`, use at least two frequencies for on-shell interpolation. |
| `asr2` | Acoustic sum rule applied to the **periodic host reference**. The default is `'no'`. The example uses `'diff'`. |
| `asr3` | Translational acoustic sum rule applied to the **harmonic defect perturbation after centering**. `'local'` (default) restricts the correction to couplings present after symmetrization. `'project'` uses a global projection and can introduce additional couplings. DCA applies this correction to the centered defect potential at each equivalent site. |

`sc_grid` specifies the geometry of the input supercell. `nk` controls the integration for the host Green's function, `dca_grid` defines the DCA cluster, and `QPOINTS` specifies where to evaluate the output. [Frequency grid](../thermal2/thtetra.f90#L129) · [Defect acoustic sum rule](../thermal2/asr_def.f90)

### DCA-specific parameters

| Parameter | Values and meaning |
|---|---|
| `dca_grid` | Three positive integers defining the cluster dimensions. Choose a mesh compatible with the crystal symmetries used by the program so that it contains all points in each required symmetry star. |
| `n_samples` | Total number of disorder configurations, distributed across MPI ranks. If omitted or nonpositive, the default is 100 for one rank and three times the number of ranks for parallel runs. |
| `dca_mixing` | `'broyden'` (default) checks the dissipative sign on the cluster and limits or rejects steps that violate it. `'broyden-unsafe'` uses Broyden without that check. `'linear'` uses linear mixing. All three methods start each frequency from $\Sigma=-i\eta I$, with $\eta=1\ \mathrm{cm}^{-2}$. |
| `dca_interpolation` | `'fourier'` (default) reconstructs the $q$ dependence using Wigner–Seitz weights and can introduce violations between cluster nodes. `'fejer'` uses nonnegative scalar weights on the full matrices, reproduces the nodal values, and preserves the dissipative sign when the cluster matrices satisfy the constraint. |
| `isotope_scattering` | `.true.` enables sampling of natural isotopic masses for the host and impurity in DCA for substitutional defects. The default is `.false.`. To include the resulting mass contribution, use `mode='dca'` or `mode='dca mass'`. |
| `impurity_element` | One- or two-letter chemical symbol used to look up the impurity's isotopic abundances. The default uses the species label in the defective force-constant file. Set this explicitly if that label is blank or custom. |

DCA requires `product(dca_grid) * N_eq * conc >= 1`, where `N_eq` is the number of eligible sites in the primitive cell, including the reference defect site. Below this threshold, the program reports that the expected number of defects per configuration is less than one. Use Full Born for this case. The DCA sampler rounds the target number of defects across all configurations to the nearest integer. [DCA setup and sampling](../thermal2/dca.f90#L258)

### Shared parameters

`use_symm` (default `.true.`) controls symmetry reduction for regular output grids. DCA also performs its own internal symmetrization. Use `delta_approx='tetra'` for tetrahedron integration. The namelist also accepts `prefix` and `outdir`. See [Reading the results](#reading-the-results) for the location and names of the program's main output files.

## Example comparing Full Born and DCA

Save the following block as `input.compare.DEF` in [`Examples/def`](../Examples/def/), next to the supplied `mat2R-si` and `mat2D-P-sub` files. This small example compares the two methods using the force-constant contribution alone.

```fortran
&definput
  calculation = 'self'
  mode = 'fb dca fc'
  file_mat2 = 'mat2R-si'
  file_mat3 = 'mat2D-P-sub'
  asr2 = 'diff'
  asr3 = 'project'
  sc_grid = 4, 4, 4
  nk = 6, 6, 6
  dca_grid = 2, 2, 2
  conc = 0.10
  n_samples = 2
  dca_mixing = 'broyden'
  dca_interpolation = 'fejer'
  n_omega = 2
/
QPOINTS crystal
2
-0.1  0.0  0.0   1
 0.1  0.0  0.0  50
```

```bash
../../thermal2/d3_def.x -in input.compare.DEF
```

To run with MPI, prepend `mpirun -np N` to the command. The path contains 51 points, and the small grids and sample count make this a quick test. For production results, check convergence separately with respect to `sc_grid`, `nk`, `dca_grid`, and `n_samples`. Each change to `sc_grid` requires a matching defective force-constant file.

## Reading the results

- **`self-{1b,fb,dca}.dat`** gives the frequency in `cm⁻¹`, the index of the $q$ point, and the real and imaginary parts of the diagonal self-energy for each phonon branch, in `cm⁻²`.
- **`selfmat-dca.dat`** is produced by `calculation='selfmat'`. It lists the frequency, the $q$ index, the indices of the two phonon modes, and the real and imaginary parts of the matrix element in the phonon basis.
- **`spf-*.dat`, `lw-*.dat`, and `dos-*.dat`** contain the spectral function, on-shell linewidths, and density of states, respectively. `spf-*-ndiag.dat` contains the **spectral function** computed from the full self-energy matrix.
- **`causality-fb.dat` and `causality-dca.dat`** report the largest eigenvalue of $(\Sigma-\Sigma^\dagger)/(2i)$ for each $(q,\omega)$, together with the tolerance and status. `POSITIVE` flags a violation of the dissipative sign constraint. Check the log for frequencies at which DCA did not converge. At those frequencies the output gives the last available iterate.

The main output files have fixed names and are written to the working directory. Run calculations in separate directories to retain results for comparison. [Self-energy output and diagnostics](../thermal2/defect.f90#L962)
