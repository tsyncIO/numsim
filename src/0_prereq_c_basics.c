/*
 * PREREQUISITE 1: C Programming Basics
 * ======================================
 * This self-contained script teaches every C concept used across all
 * exercises in this repository. Read and compile this FIRST.
 *
 * Compile:
 *   gcc -O2 -o prereq_c_basics src/0_prereq_c_basics.c -lm
 * Run:
 *   ./prereq_c_basics
 */

#include <stdio.h>   /* printf, fprintf, fopen, fclose, FILE */
#include <stdlib.h>  /* malloc, free, exit, atof, atoi, random */
#include <math.h>    /* sin, cos, sqrt, fabs, hypot, exp, M_PI */
#include <string.h>  /* memset */

/* ============================================================
 * SECTION 1: STRUCTS - bundling related data together
 * ============================================================
 * A struct is like a "blueprint" for a custom data type.
 * We define it once, then create multiple instances (variables) of it.
 *
 * Why structs?  In physics, a particle has position, velocity, mass
 * — it makes sense to group them rather than passing 5 separate variables.
 */
struct particle {
    double x;    /* position */
    double v;    /* velocity */
    double mass;
};

/* ============================================================
 * SECTION 2: FUNCTION POINTERS
 * ============================================================
 * A function pointer stores the *address* of a function, so you can
 * swap which function is called at runtime.
 *
 * Syntax: return_type (*pointer_name)(argument_types);
 *
 * Used in pendulum.c to switch integrator (Euler / Leapfrog / Omelyan)
 * without rewriting the main evolution loop.
 */
double add(double a, double b) { return a + b; }
double mul(double a, double b) { return a * b; }

/* ============================================================
 * SECTION 3: DYNAMIC MEMORY (malloc / free)
 * ============================================================
 * Stack memory is fixed size (declared at compile time).
 * Heap memory (via malloc) is allocated at runtime — use this for
 * large or variable-size arrays.
 *
 *   double *arr = malloc(sizeof(double) * N);  // allocate
 *   ...use arr[0], arr[1], ...
 *   free(arr);                                  // MUST free!
 *
 * Forgetting to free() is a "memory leak".
 */

/* ============================================================
 * SECTION 4: COMMAND-LINE ARGUMENTS with getopt
 * ============================================================
 * getopt() parses flags like  ./program -t 10 -h 0.01
 * The option string "t:h:" means:  -t takes a value, -h takes a value.
 * Inside the while loop, 'optarg' holds the string after the flag.
 * atof() converts it to double, atoi() to int.
 */

/* ============================================================
 * SECTION 5: FILE I/O
 * ============================================================
 * fopen(filename, "w") opens for writing; "r" for reading; "a" append.
 * fprintf(F, ...) writes to file F exactly like printf writes to screen.
 * fclose(F) MUST be called to flush and close the file.
 * popen("gnuplot", "w") opens a *pipe* — writes go to another program's stdin.
 */

/* ============================================================
 * SECTION 6: POINTER ARITHMETIC vs ARRAY INDEXING
 * ============================================================
 * arr[i]  is exactly the same as  *(arr + i)
 * Pointers and arrays are interchangeable in C for indexing.
 * "const" in an argument means this function promises NOT to modify it.
 */
void print_particle(const struct particle *p)
{
    /* p->x  is shorthand for  (*p).x  — dereference pointer then access field */
    printf("  x=%.4f  v=%.4f  mass=%.4f\n", p->x, p->v, p->mass);
}

/* ============================================================
 * SECTION 7: THE #DEFINE PREPROCESSOR MACRO
 * ============================================================
 * #define N 3   tells the compiler to replace every occurrence of 'N'
 * with '3' *before* compiling.  This is useful for array sizes that must
 * be known at compile time (C89/C90 requires constant array sizes).
 *
 * Used extensively in the few-body and Laplace exercises.
 */
#define DEMO_N 5

/* ============================================================
 * SECTION 8: GLOBAL VARIABLES
 * ============================================================
 * Variables declared outside any function are "global" — accessible
 * everywhere. In C, global arrays of doubles are zero-initialised by default.
 * Several exercises (planets.c, solenoid.c, laplace.c) use this to avoid
 * passing huge arrays as function arguments.
 */
double global_demo[DEMO_N]; /* automatically zero-initialised */

/* ============================================================
 * SECTION 9: ENERGY CONSERVATION — the key physical observable
 * ============================================================
 * For a pendulum: E = 0.5*p^2 - cos(q)
 * A good integrator keeps E(t) ≈ E(0) over long times.
 * We print E at every time step to monitor conservation.
 */
double pendulum_energy(double q, double p)
{
    return 0.5 * p * p - cos(q);
}

/* ============================================================
 * MINI DEMO SIMULATION: Explicit Euler integration of a pendulum
 * ============================================================
 * Equations of motion for a pendulum:
 *   dq/dt = p          (q = angle, p = angular momentum)
 *   dp/dt = -sin(q)    (force = -dV/dq  where V = -cos(q))
 *
 * Explicit Euler update (first-order, energy NOT conserved):
 *   p_new = p + h * (-sin(q))
 *   q_new = q + h * p          <- uses OLD p
 */
void demo_explicit_euler(double q0, double p0, double h, int N)
{
    double q = q0, p = p0;
    printf("\n--- Explicit Euler (h=%.3f, N=%d) ---\n", h, N);
    printf("  %5s  %8s  %8s  %10s\n", "step", "q", "p", "energy");
    for (int n = 0; n < N; n++) {
        double E = pendulum_energy(q, p);
        printf("  %5d  %8.4f  %8.4f  %10.6f\n", n, q, p, E);
        double p_new = p + h * (-sin(q));
        double q_new = q + h * p;       /* uses OLD p */
        p = p_new;
        q = q_new;
    }
}

/*
 * Symplectic Euler update (same cost, energy oscillates but stays bounded):
 *   p_new = p + h * (-sin(q))
 *   q_new = q + h * p_new      <- uses NEW p  ← THIS is the only difference!
 */
void demo_symplectic_euler(double q0, double p0, double h, int N)
{
    double q = q0, p = p0;
    printf("\n--- Symplectic Euler (h=%.3f, N=%d) ---\n", h, N);
    printf("  %5s  %8s  %8s  %10s\n", "step", "q", "p", "energy");
    for (int n = 0; n < N; n++) {
        double E = pendulum_energy(q, p);
        printf("  %5d  %8.4f  %8.4f  %10.6f\n", n, q, p, E);
        double p_new = p + h * (-sin(q));
        double q_new = q + h * p_new;   /* uses NEW p  */
        p = p_new;
        q = q_new;
    }
}

/* ============================================================
 * MAIN: runs all the demos
 * ============================================================ */
int main(int argc, char **argv)
{
    printf("=== PREREQUISITE DEMO: C Basics for Numerical Simulations ===\n\n");

    /* --- Section 1: Structs --- */
    printf("SECTION 1: Structs\n");
    struct particle ball;   /* create an instance */
    ball.x    = 1.0;
    ball.v    = 0.5;
    ball.mass = 1.0;
    print_particle(&ball);  /* pass address (&) to get a pointer */

    /* --- Section 2: Function pointers --- */
    printf("\nSECTION 2: Function Pointers\n");
    /* Declare a pointer 'op' to a function that takes 2 doubles, returns double */
    double (*op)(double, double);
    op = add;
    printf("  add(3,4) via pointer = %.1f\n", op(3, 4));
    op = mul;
    printf("  mul(3,4) via pointer = %.1f\n", op(3, 4));

    /* --- Section 3: Dynamic memory --- */
    printf("\nSECTION 3: Dynamic Memory (malloc/free)\n");
    int n = 10;
    double *arr = malloc(sizeof(double) * n);  /* allocate n doubles on the heap */
    if (!arr) { fprintf(stderr, "malloc failed!\n"); exit(1); }
    for (int i = 0; i < n; i++) arr[i] = i * 0.1;
    printf("  arr[5] = %.1f\n", arr[5]);
    free(arr);  /* always free */
    printf("  Memory freed.\n");

    /* --- Section 5: File I/O --- */
    printf("\nSECTION 5: File I/O\n");
    FILE *F = fopen("prereq_output.dat", "w");
    if (!F) { fprintf(stderr, "Could not open file!\n"); exit(1); }
    for (int i = 0; i < 5; i++)
        fprintf(F, "%d  %.4f\n", i, i * 0.1);
    fclose(F);
    printf("  Wrote prereq_output.dat (5 rows)\n");

    /* --- Section 6: Pointers vs arrays --- */
    printf("\nSECTION 6: Pointer arithmetic\n");
    int data[5] = {10, 20, 30, 40, 50};
    printf("  data[2] = %d  *(data+2) = %d  (same thing)\n", data[2], *(data+2));

    /* --- Section 9: Mini simulation --- */
    printf("\nSECTION 9: Mini Pendulum Simulation\n");
    double q0 = 1.0, p0 = 0.0, h = 0.3;
    int steps = 8;
    demo_explicit_euler(q0, p0, h, steps);
    demo_symplectic_euler(q0, p0, h, steps);
    printf("\n  >>> Notice: Symplectic Euler keeps energy close to initial value!\n");
    printf("      Explicit Euler drifts away — this is why integrator choice matters.\n");

    printf("\n=== All prerequisite demos complete. ===\n");
    return 0;
}
