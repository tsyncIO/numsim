/*
 * PREREQUISITE 3: Fourier Transforms & Iterative Solvers
 * ========================================================
 * This self-contained script teaches concepts behind Lessons 3-7:
 *   - Discrete Fourier Transform (DFT) from scratch
 *   - What the FFT computes and why it's faster
 *   - The Laplace equation on a 2D grid
 *   - Gauss-Seidel / SOR iterative solvers
 *
 * Compile (no extra libraries needed for the DFT section):
 *   gcc -O2 -o prereq_fft_laplace src/0_prereq_fft_laplace.c -lm
 * Run:
 *   ./prereq_fft_laplace
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>

/* ============================================================
 * SECTION A: The Discrete Fourier Transform (DFT)
 * ============================================================
 *
 * The DFT decomposes a signal x[0..N-1] into N complex amplitudes:
 *
 *   X[k] = sum_{n=0}^{N-1}  x[n] * exp(-2πi * k*n / N)
 *
 * Physical meaning:
 *   X[k] tells you "how much of frequency k is in the signal".
 *
 * Cost: O(N²) operations — for N=1000, that's 1,000,000 operations.
 * The FFT algorithm computes the SAME result in O(N log N) — for N=1000, 
 * that's only ~10,000 operations. 100× faster!
 *
 * The FFTW3 library is an optimised FFT implementation used in Lessons 3 & 4.
 */

/* Naive DFT: O(N^2), educational purposes only */
void dft(const double *in, double *out_real, double *out_imag, int N)
{
    for (int k = 0; k < N; k++) {
        out_real[k] = 0.0;
        out_imag[k] = 0.0;
        for (int n = 0; n < N; n++) {
            double angle = -2.0 * M_PI * k * n / N;
            out_real[k] += in[n] * cos(angle);
            out_imag[k] += in[n] * sin(angle);
        }
    }
}

void demo_dft(void)
{
    /* Create a simple test signal: a cosine wave at frequency k=3 */
    int N = 16;
    double *x       = malloc(N * sizeof(double));
    double *X_re    = malloc(N * sizeof(double));
    double *X_im    = malloc(N * sizeof(double));

    for (int n = 0; n < N; n++)
        x[n] = cos(2.0 * M_PI * 3 * n / N);  /* frequency-3 cosine */

    dft(x, X_re, X_im, N);

    printf("\n=== DFT Demo: cosine at frequency k=3, N=%d ===\n", N);
    printf("  %4s  %8s  %8s  %8s\n", "k", "Re(X[k])", "Im(X[k])", "|X[k]|");
    for (int k = 0; k < N; k++) {
        double mag = hypot(X_re[k], X_im[k]);
        if (mag > 0.01)   /* only print non-zero entries */
            printf("  %4d  %8.3f  %8.3f  %8.3f  <-- peak!\n",
                   k, X_re[k], X_im[k], mag);
        else
            printf("  %4d  %8.3f  %8.3f  %8.3f\n",
                   k, X_re[k], X_im[k], mag);
    }
    printf("  >>> Peaks at k=3 and k=%d (mirror). This confirms DFT works!\n",
           N - 3);

    free(x); free(X_re); free(X_im);
}

/* ============================================================
 * SECTION B: The Laplace Equation on a 2D Grid
 * ============================================================
 *
 * The Laplace equation:   ∇²φ(x,y) = 0
 *
 * On a grid with spacing Δ=1, the discrete Laplacian at site (x,y) is:
 *   ∇²φ(x,y) ≈ φ(x+1,y) + φ(x-1,y) + φ(x,y+1) + φ(x,y-1) - 4φ(x,y)
 *
 * Setting this to zero (Laplace equation) gives:
 *   φ(x,y) = [φ(x+1,y) + φ(x-1,y) + φ(x,y+1) + φ(x,y-1)] / 4
 *
 * → Each interior point is the AVERAGE of its 4 neighbours!
 *
 * Gauss-Seidel iteration: repeatedly replace φ(x,y) with this average.
 * The process converges to the true solution of Laplace's equation.
 *
 * SOR (Successive Over-Relaxation): take a "bigger step" using parameter ω:
 *   φ_new = ω * average + (1 - ω) * φ_old
 *
 * For ω=1: Gauss-Seidel.
 * For 1 < ω < 2: SOR — typically converges MUCH faster.
 * For ω close to 2: fastest convergence but risk of instability.
 */

#define GX 20   /* grid size in x */
#define GY 20   /* grid size in y */

double grid[GX][GY];   /* the potential φ(x,y) */

/* Apply boundary conditions: outer frame = +1, inner box = -1 */
void set_boundary_conditions(void)
{
    /* Outer border at +1 */
    for (int x = 0; x < GX; x++) {
        grid[x][0]    = +1.0;
        grid[x][GY-1] = +1.0;
    }
    for (int y = 0; y < GY; y++) {
        grid[0][y]    = +1.0;
        grid[GX-1][y] = +1.0;
    }
    /* Inner box at -1 */
    for (int x = GX/3; x < 2*GX/3; x++)
        for (int y = GY/3; y < 2*GY/3; y++)
            grid[x][y] = -1.0;
}

/* Returns the maximum change in φ over all interior free points */
double sor_step(double omega)
{
    double max_diff = 0.0;
    for (int x = 1; x < GX-1; x++) {
        for (int y = 1; y < GY-1; y++) {
            /* Skip boundary points (inner box already set) */
            if (x >= GX/3 && x < 2*GX/3 && y >= GY/3 && y < 2*GY/3) continue;

            double avg = 0.25 * (grid[x+1][y] + grid[x-1][y]
                               + grid[x][y+1] + grid[x][y-1]);
            double new_val = omega * avg + (1.0 - omega) * grid[x][y];
            double diff = fabs(new_val - grid[x][y]);
            if (diff > max_diff) max_diff = diff;
            grid[x][y] = new_val;
        }
    }
    return max_diff;
}

void demo_laplace_sor(void)
{
    set_boundary_conditions();

    double omega   = 1.5;   /* relaxation parameter (1=Gauss-Seidel, <2=SOR) */
    double tol     = 1e-6;
    int    max_it  = 5000;
    int    it;
    double diff;

    printf("\n=== Laplace Equation (Gauss-Seidel/SOR on %dx%d grid) ===\n",
           GX, GY);
    printf("  omega=%.2f, tolerance=%.1e\n", omega, tol);

    for (it = 0; it < max_it; it++) {
        diff = sor_step(omega);
        if (it % 200 == 0)
            printf("  Iteration %4d:  max_diff = %.2e\n", it, diff);
        if (diff < tol) break;
    }
    printf("  Converged after %d iterations (final diff = %.2e)\n", it, diff);

    /* Print a small section of the solution */
    printf("\n  Solution φ at centre strip (x=GX/2):\n");
    printf("  %4s  %8s\n", "y", "phi");
    for (int y = 0; y < GY; y++)
        printf("  %4d  %8.4f\n", y, grid[GX/2][y]);
}

int main(void)
{
    printf("=== PREREQUISITE DEMO: DFT & Laplace Solver ===\n");
    demo_dft();
    demo_laplace_sor();
    printf("\n=== Done. See comments in this file for full theory. ===\n");
    return 0;
}
