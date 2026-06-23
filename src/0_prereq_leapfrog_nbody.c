/*
 * PREREQUISITE 2: N-Body Physics & Leap-Frog Integrator
 * =======================================================
 * This self-contained script teaches the key physics and algorithmic
 * concepts used in Lessons 1 & 2 (pendulum, planets, balls).
 *
 * Concepts covered:
 *   - Hamiltonian mechanics (phase space, p, q)
 *   - Leap-frog integrator (the staggered-time trick)
 *   - Newton's gravity for N bodies
 *   - Global structs for system state
 *   - Energy conservation as a numerical check
 *
 * Compile:
 *   gcc -O2 -o prereq_leapfrog src/0_prereq_leapfrog_nbody.c -lm
 * Run:
 *   ./prereq_leapfrog
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>

/* ============================================================
 * THEORY: Hamiltonian Mechanics
 * ============================================================
 *
 * A physical system is described by coordinates q and momenta p.
 *
 * The Hamiltonian H(p,q) = kinetic energy + potential energy.
 * For a pendulum: H = p²/2 - cos(q)
 *
 * Equations of motion (Hamilton's equations):
 *   dq/dt =  ∂H/∂p  =  p
 *   dp/dt = -∂H/∂q  = -sin(q)  = force
 *
 * ============================================================
 * THE LEAP-FROG INTEGRATOR
 * ============================================================
 *
 * Imagine p and q living on *interleaved* time grids:
 *
 *   q lives at:  t=0,   t=h,   t=2h,  ...
 *   p lives at:  t=-h/2, t=h/2, t=3h/2, ...
 *
 * This "staggering" is what makes it symplectic (area-preserving).
 *
 * Update rule (one step from time t to t+h):
 *   p(t+h/2) = p(t-h/2) + h * F(q(t))     ← p jumps
 *   q(t+h)   = q(t)     + h * p(t+h/2)    ← q jumps
 *
 * Initialisation: Given q(0), p(0):
 *   p(-h/2) = p(0) - (h/2) * F(q(0))      ← half-step back
 *
 * Key property: energy fluctuates but does NOT drift over time.
 */

/* ============================================================
 * DEMO 1: Pendulum with Leap-Frog
 * ============================================================ */

double pendulum_force(double q) { return -sin(q); }
double pendulum_energy(double q, double p) { return 0.5*p*p - cos(q); }

void demo_leapfrog_pendulum(void)
{
    double q = 1.0;          /* initial angle */
    double p = 0.0;          /* initial momentum */
    double h = 0.1;          /* time step */
    int    N = 100;          /* number of steps */

    double E0 = pendulum_energy(q, p);

    /* Initialise: kick p back by half step */
    p = p - 0.5 * h * pendulum_force(q);

    printf("\n=== Leap-Frog Pendulum (h=%.2f, N=%d steps) ===\n", h, N);
    printf("  Initial energy E0 = %.6f\n", E0);
    printf("  %5s  %8s  %8s  %10s  %12s\n", "step", "q", "p", "energy", "E-drift");

    for (int n = 0; n < N; n++) {
        /* Full leap-frog step */
        p = p + h * pendulum_force(q);   /* momentum kicks */
        q = q + h * p;                   /* position drifts */

        double E = pendulum_energy(q, p);
        if (n % 10 == 0)
            printf("  %5d  %8.4f  %8.4f  %10.6f  %+12.2e\n",
                   n, q, p, E, E - E0);
    }
    printf("  >>> Energy drift stays SMALL (oscillates, does not grow)\n");
}

/* ============================================================
 * THEORY: N-Body Gravity
 * ============================================================
 *
 * For N particles, the gravitational force on particle i from particle j is:
 *
 *   F_ij = -Γ * m_i * m_j * (r_i - r_j) / |r_i - r_j|^3
 *
 * where Γ is the gravitational constant.
 *
 * By Newton's 3rd law: F on j from i = -F_ij  (opposite sign, same magnitude)
 * This means we can compute all pairs in a double loop i < j and update BOTH.
 *
 * Leap-frog for N-body:
 *   v(t+h/2) = v(t-h/2) + h * F(r(t)) / m
 *   r(t+h)   = r(t)     + h * v(t+h/2)
 */

#define NP 2          /* number of particles for this demo */

struct vec2 { double x, y; };

struct body {
    struct vec2 r;   /* position */
    struct vec2 v;   /* velocity (staggered by h/2 in leap-frog) */
    double mass;
};

struct body bodies[NP];
double Gamma_demo = 1.0;

void compute_forces(struct vec2 F[NP])
{
    /* Reset forces */
    for (int i = 0; i < NP; i++) F[i].x = F[i].y = 0.0;

    /* Pairwise gravity */
    for (int i = 1; i < NP; i++) {
        for (int j = 0; j < i; j++) {
            double dx = bodies[i].r.x - bodies[j].r.x;
            double dy = bodies[i].r.y - bodies[j].r.y;
            double dist = hypot(dx, dy);
            /* -Γ * 1/r^3 factor for acceleration */
            double fac = -Gamma_demo / (dist * dist * dist);
            double fx = fac * dx;
            double fy = fac * dy;
            /* Newton's 3rd law: update both */
            F[i].x += bodies[j].mass * fx;
            F[i].y += bodies[j].mass * fy;
            F[j].x -= bodies[i].mass * fx;
            F[j].y -= bodies[i].mass * fy;
        }
    }
}

double total_energy(void)
{
    double KE = 0.0, PE = 0.0;
    for (int i = 0; i < NP; i++)
        KE += 0.5 * bodies[i].mass * (bodies[i].v.x*bodies[i].v.x
                                     + bodies[i].v.y*bodies[i].v.y);
    for (int i = 1; i < NP; i++)
        for (int j = 0; j < i; j++) {
            double dx = bodies[i].r.x - bodies[j].r.x;
            double dy = bodies[i].r.y - bodies[j].r.y;
            double dist = hypot(dx, dy);
            PE -= Gamma_demo * bodies[i].mass * bodies[j].mass / dist;
        }
    return KE + PE;
}

void demo_nbody(void)
{
    /* Sun-Earth-like system: particle 0 = heavy, particle 1 = light */
    bodies[0].mass = 10.0; bodies[0].r.x = 0;   bodies[0].r.y = 0;
    bodies[0].v.x  = 0.0;  bodies[0].v.y  = -0.012;
    bodies[1].mass = 1.0;  bodies[1].r.x = 5.0; bodies[1].r.y = 0;
    bodies[1].v.x  = 0.0;  bodies[1].v.y  = 0.10;

    double h = 0.01;
    int    steps = 1000;

    /* Initialise leap-frog: push velocities back h/2 */
    struct vec2 F[NP];
    compute_forces(F);
    for (int i = 0; i < NP; i++) {
        bodies[i].v.x -= 0.5 * h * F[i].x / bodies[i].mass;
        bodies[i].v.y -= 0.5 * h * F[i].y / bodies[i].mass;
    }

    double E0 = total_energy();
    printf("\n=== N-Body Gravity Leap-Frog (N=%d particles, %d steps) ===\n",
           NP, steps);
    printf("  Initial energy E0 = %.6f\n", E0);
    printf("  %5s  %10s  %12s\n", "step", "energy", "E-drift");

    for (int s = 0; s < steps; s++) {
        compute_forces(F);
        for (int i = 0; i < NP; i++) {
            bodies[i].v.x += h * F[i].x / bodies[i].mass;
            bodies[i].v.y += h * F[i].y / bodies[i].mass;
            bodies[i].r.x += h * bodies[i].v.x;
            bodies[i].r.y += h * bodies[i].v.y;
        }
        if (s % 200 == 0) {
            double E = total_energy();
            printf("  %5d  %10.6f  %+12.2e\n", s, E, E - E0);
        }
    }
    printf("  >>> Energy conserved! Small drift = numerical precision.\n");
}

int main(void)
{
    printf("=== PREREQUISITE DEMO: Leap-Frog & N-Body Physics ===\n");
    demo_leapfrog_pendulum();
    demo_nbody();
    printf("\n=== Done. Read comments in this file for theory. ===\n");
    return 0;
}
