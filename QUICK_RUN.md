# QUICK RUN GUIDE

Everything you need to go from zero to running all 7 experiments.
For deep theory and code explanations, see `README.md`.

---

## STEP 1 — Install Dependencies (do this once)

```bash
# Ubuntu / Debian / WSL
sudo apt update
sudo apt install -y gcc g++ make libfftw3-dev libgsl-dev gnuplot

# Arch Linux
sudo pacman -S gcc fftw gsl gnuplot

# macOS (Homebrew)
brew install fftw gsl gnuplot
```

Verify everything is installed:
```bash
gcc --version          # should print a version number
gnuplot --version      # should print a version number
ls /usr/include/fftw3.h        # should exist (Ubuntu)
ls /usr/include/gsl/gsl_linalg.h  # should exist (Ubuntu)
```

---

## STEP 2 — Go to the project folder

```bash
cd /home/tmdt-admin/Downloads/numsim
```

All commands below assume you are **already inside this folder**.

---

## STEP 3 — Run the Prerequisites First (optional but recommended)

These three scripts teach all C concepts used in the exercises.
Run them, read the output, and skim the source file comments.

```bash
# Prereq 1: C basics (structs, pointers, malloc, file I/O)
gcc -O2 -o _p1 src/0_prereq_c_basics.c -lm && ./_p1

# Prereq 2: Leap-frog integrator and N-body gravity
gcc -O2 -o _p2 src/0_prereq_leapfrog_nbody.c -lm && ./_p2

# Prereq 3: DFT from scratch and Laplace/SOR solver
gcc -O2 -o _p3 src/0_prereq_fft_laplace.c -lm && ./_p3

# Cleanup
rm -f _p1 _p2 _p3 prereq_output.dat
```

**What to look for in output:**
- `_p1`: Section headers printed one by one. At the end, symplectic Euler energy stays near the initial value while explicit Euler drifts — this motivates the whole Lesson 1.
- `_p2`: Energy-drift column stays `< 1e-5` for both pendulum and N-body — confirms leap-frog conserves energy.
- `_p3`: DFT table shows peaks exactly at k=3 and k=13 (mirror). Laplace solver prints iteration count → converged in < 1000 iterations.

---

## EXPERIMENT 1 — Anharmonic Oscillator (Pendulum)

**Goal:** Compare 4 numerical integrators, see which one conserves energy best.

```bash
# Compile
gcc -O3 -o pendulum src/1_pendulum.c -lm

# Run — prints: time  angle  momentum  energy
./pendulum -t 10 -h 0.1
```

**Generate data for all 3 main schemes** (you must edit `src/1_pendulum.c`
line 109 to switch the active integrator, then recompile each time):

```bash
# --- Inside pendulum.c, uncomment one line at a time ---
# Line 108: init_method=init_leapfrog; update_method=update_leapfrog;
# Line 110: update_method=update_euler;
# Line 111: update_method=update_symplectic_euler;

# Generate data files for comparison (example for leap-frog)
for N in 50 80 100; do
  ./pendulum -t1 -N$N > data/leap_frog_t1_N$N
done

# Run convergence sweep
bash scripts/1_measure_h_dep.sh > data/leap_frog_h_lim.dat
```

**Visualize:**
```bash
# Update the path inside scripts/1_ex1.p to point to your data/ folder, then:
gnuplot scripts/1_ex1.p    # energy vs time, 3 schemes → figures/three_schemes.eps
gnuplot scripts/1_ex2.p    # final energy vs h → figures/three_schemes_h_lim.eps
gnuplot scripts/1_ex4.p    # phase-space area → figures/euler_area.eps
```

**✅ Results to look for:**
| What you see | What it means |
|---|---|
| Explicit Euler energy rises without bound | First-order scheme — energy is NOT conserved, system "heats up" |
| Symplectic Euler energy oscillates but stays bounded | Symplectic → energy bounded, correct long-time behaviour |
| Leap-frog energy stays even tighter than symplectic Euler | Second-order symplectic → better accuracy |
| Omelyan energy drift is smallest of all | Fourth-order → nearly exact for small h |
| In phase-space plot: Euler initial square shrinks | Euler is dissipative (non-physical area contraction) |
| In phase-space plot: Leap-frog square stays same size | Liouville's theorem: symplectic integrators preserve phase-space volume |

---

## EXPERIMENT 2 — N-Body Gravity & Bouncing Balls

**Goal:** Simulate planetary orbits and a gas of particles, observe energy conservation and thermalization.

### 2a — Sun / Earth / Moon gravity

```bash
gcc -O3 -o planets src/2_planets.c -lm
./planets > data/sem.dat        # runs for t=0..100, prints every step
```

Output columns: `t   E_total   E_kinetic   E_potential   x_sun y_sun   x_earth y_earth   x_moon y_moon`

```bash
# Plot total energy vs time
gnuplot scripts/2_ex1.p

# Plot x-positions of Sun, Earth, Moon vs time
gnuplot scripts/2_ex1_pos.p
```

**✅ Results to look for:**
- Column 2 (total energy) stays nearly constant throughout — gravity is well-conserved.
- x-positions of Earth and Moon oscillate — they are orbiting.
- Try changing initial velocities in `src/2_planets.c` (`initial_condition()`) to extreme values and watch the Moon escape.

### 2b — Bouncing Balls (Gas thermalization)

```bash
gcc -O3 -o balls src/2_balls.c -lm
./balls > data/balls.dat
# A live gnuplot animation window should open showing the balls
```

Output columns: `t   E_total   E_kinetic   E_potential   count_in_right_half   [x_i y_i for each particle]`

```bash
# Plot kinetic energy vs time (column 3)
gnuplot -e "plot 'data/balls.dat' u 1:3 w l title 'Kinetic Energy'"

# Plot mixing: how many of first-25 particles cross to right half (column 5)
gnuplot -e "plot 'data/balls.dat' u 1:5 w l title 'Particles in right half'"
```

**✅ Results to look for:**
- `count` starts near 0 (all 25 particles on left). After sufficient time it fluctuates around ~12 (half). This is **irreversibility** emerging from reversible equations.
- Mean kinetic energy settles to a constant → **thermalization / equipartition**.
- In the live animation: particles start separated by colour, then mix completely.

---

## EXPERIMENT 3 — Fast Fourier Transform

**Goal:** Understand what an FFT does and observe O(N log N) performance.

```bash
gcc --std=c99 -O2 -o test_fftw3 src/3_test_fftw3_final.c -lfftw3 -lm

# Run with different sizes and observe the time printed
./test_fftw3 -N 256
./test_fftw3 -N 4096
./test_fftw3 -N 65536
```

**Output files created in current directory:**
- `gaussian.dat` — input signal (index, value)
- `gaussian_fftw-c2c.dat` — FFT output complex-to-complex (index, Re, Im)
- `gaussian_fftw-r2c.dat` — FFT output real-to-complex (index, Re, Im)
- `double_transf.dat` — inverse FFT result (should be input × N)

```bash
# Visualize input signal
gnuplot -e "plot 'gaussian.dat' u 1:2 w l title 'Gaussian input'"

# Visualize FFT magnitude (Gaussian in frequency space)
gnuplot -e "plot 'gaussian_fftw-c2c.dat' u 1:(sqrt(\$2**2+\$3**2)) w l title '|FFT|'"

# Check inverse: compare double_transf / N with gaussian
gnuplot -e "plot 'gaussian.dat' u 1:2 w l title 'original', \
                 'double_transf.dat' u 1:(\$2/256) w l title 'inv-FFT/N'"
```

**✅ Results to look for:**
- The FFT of a Gaussian is another Gaussian (peaks at k=0 and mirrors at k=N).
- `inv-FFT/N` overlaps exactly with the original signal — round-trip works.
- Execution time scales slowly with N: going from N=256 to N=65536 (256× more data) takes only ~8× more time → confirms O(N log N).

---

## EXPERIMENT 4 — 2D Fourier Transform

**Goal:** Apply FFT to a 2D grid and understand Laplacian in Fourier space.

```bash
gcc -O2 -o fft2d src/4_usefftw_2d.c -lfftw3 -lm
./fft2d
```

**Output files:**
- `gaussian.dat` — 2D Gaussian (i, j, value)
- `khatsqr.dat` — discrete Laplacian eigenvalues (i, j, k̂²)
- `gaussian_fft.dat` — 2D FFT of the Gaussian
- `gaussian_invfft.dat` — inverse FFT result

```bash
# 3D surface plot of Gaussian — use mouse to rotate
gnuplot -e "splot 'gaussian.dat' u 1:2:3 with pm3d title '2D Gaussian'"

# k-hat squared (Laplacian eigenvalues in Fourier space)
gnuplot -e "splot 'khatsqr.dat' u 1:2:3 with pm3d title 'khat^2'"
```

**✅ Results to look for:**
- 2D Gaussian is a symmetric bell shape centred at (30, 45) as set in code.
- `khatsqr` is a saddle surface: 0 at corner (k=0,0), maximum ~8 at (N/2, N/2).
- FFT of Gaussian is also Gaussian but in frequency domain (spread ∝ 1/σ).

---

## EXPERIMENT 5 — Scalar Field Theory & Phase Transition

**Goal:** Watch a 2D field relax (thermalize) and undergo a first-order phase transition.

```bash
gcc -O3 -o scalar src/5_scalar.c -lm

# Default run: 100x100 grid, random seed, runs to t=1000
./scalar
# → creates measurement.dat in current directory

# Fixed seed for reproducibility
./scalar -S 42

# Smaller grid for speed
./scalar -l 50x50 -S 42
```

**Output:** `measurement.dat` — columns: `t   <phi>   var(phi)   energy_per_site`

```bash
# Plot average phi vs time — watch it settle into one of the two vacua
gnuplot -e "plot 'measurement.dat' u 1:2 w l title '<phi>'"

# Plot variance of phi vs time
gnuplot -e "plot 'measurement.dat' u 1:3 w l title 'var(phi)'"

# Plot energy per site vs time
gnuplot -e "plot 'measurement.dat' u 1:4 w l title 'energy'"
```

**Uncomment `field_dump()` in `src/5_scalar.c` line 259 and recompile
to get spatial snapshots, then animate:**
```bash
gnuplot scripts/5_play_movie.plt
```

**✅ Results to look for:**
- **t = 0 to 10:** `<phi>` and variance oscillate wildly — the field is in a high-energy initial state.
- **t = 10 to 30:** damping (η=0.2) is active → energy drains, `<phi>` drifts toward ≈ ±0.815.
- **t > 30:** field settles. `<phi>` ends at either ~+0.815 or ~−0.815 (the two true vacua). This is **spontaneous symmetry breaking**.
- In the movie: you will see **bubbles** of one phase nucleating and expanding — a first-order phase transition.

---

## EXPERIMENT 6 — Laplace Equation (Electrostatics)

**Goal:** Solve the electric potential between two plates (capacitor geometry).

### 6a — Dense Solver (exact, uses GSL)

```bash
gcc --std=c99 -O2 -o laplace src/6_laplace.c -lgsl -lgslcblas -lm
./laplace
# → phi.dat  (potential on 50x50 grid)
# → E.dat    (electric field vectors)
# → matrix.dat (the linear system matrix — large file)
```

### 6b — Sparse SOR Solver (iterative, no GSL)

```bash
gcc --std=c99 -O2 -o laplace_sparse src/6_laplace_sparse.c -lm
./laplace_sparse
# stderr shows: "diff=X after N iterations"
# → phi_sparse.dat, E.dat
```

### 6c — Structured Sparse SOR (pre-cached neighbour data)

```bash
gcc --std=c99 -O2 -o laplace_sparse_struct src/6_laplace_sparse_struct.c -lm
./laplace_sparse_struct
```

**Visualize:**
```bash
# Colour map of the potential (capacitor: high above, low below)
gnuplot -e "plot 'phi.dat' matrix with image"

# Electric field arrow vectors
gnuplot -e "set size ratio -1; plot 'E.dat' u 1:2:3:4 with vectors"
```

**✅ Results to look for:**
- `phi.dat` colour map: smooth gradient from +1 (top plate) to −1 (bottom plate) — uniform field inside the capacitor, fringe field at edges.
- `E.dat` arrows all point downward between the plates (from + to −), and curve outward at the edges (fringe field).
- SOR stderr: starts with diff ~0.1, drops exponentially each iteration until `< 1e-8`.
- Compare iteration counts between 6b (simple SOR) and 6c (struct SOR) to see the effect of pre-caching.

---

## EXPERIMENT 7 — Solenoid Magnetic Field

**Goal:** Compute and visualize the magnetic field of a solenoid using an iterative solver.

```bash
gcc --std=c99 -O2 -fopenmp -o solenoid src/7_solenoid.c -lm
./solenoid 2>data/solenoid_convergence.log
# → Ar.dat  (vector potential rA_phi on 100x100 grid)
# stderr → iteration count and residual per step
```

**Visualize:**
```bash
# Magnetic field line contours (the main result)
gnuplot scripts/7_solenoid.plt        # → solenoid.eps

# Zoomed-in view
gnuplot scripts/7_solenoid_zoom.plt

# Watch convergence
gnuplot -e "plot 'data/solenoid_convergence.log' u 0:1 w l title 'residual'"
```

**✅ Results to look for:**
- `solenoid.eps` contour lines: inside the solenoid they are parallel horizontal lines (uniform B field pointing along z-axis). Outside they arc back like a bar magnet dipole field.
- Convergence log: residual drops from ~1 to `< 1e-8` over a few thousand iterations. With OpenMP using multiple cores, this should be noticeably faster.
- Try changing `Solenoid_N` (number of wire loops) in `src/7_solenoid.c` — more loops → stronger, more uniform interior field.

---

## Cleanup

Remove all compiled binaries:
```bash
rm -f pendulum planets planets_box balls test_fftw3 fft2d scalar laplace \
      laplace_sparse laplace_sparse_struct solenoid
```

Remove all generated data files:
```bash
rm -f data/*.dat gaussian.dat gaussian_fftw*.dat double_transf.dat \
      input_after_execute.dat phi.dat phi_sparse.dat E.dat Ar.dat \
      matrix.dat measurement.dat field_dump_* prereq_output.dat
```
