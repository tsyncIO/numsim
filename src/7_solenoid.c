#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<err.h>

#define NZ 100
#define NR 100

double Solenoid_Length=0.4;
double Solenoid_Radius=0.2;
int Solenoid_N=10;

double A[NR][NZ];   /* the vector potential perpendicular to the
                       2d plane, that we are simulating */
double I[NR][NZ];   /* the current across a plaquette */
/* in C the global variables and global arrays are all initialized
 * to zero value.
 * We want to implement zero boundary for A, we will just leave
 * those zeroes there
 */

void setup()/*{{{*/
{
    /* set up of the inhomogeneous part */
    int r0=NR*Solenoid_Radius;
    double z0=NZ*0.5*(1-Solenoid_Length);
    double gap=Solenoid_N>1?Solenoid_Length*NZ/(Solenoid_N-1):NZ;
    for(int k=0;k<Solenoid_N;k++) {
        I[r0][(int)(z0)]=1; /* current flows here */
        z0+=gap;
    }
    /* A was initialized zero, we leave it like that */
}/*}}}*/

double update(int parity,double omega)/*{{{*/
{
    /* equation to be solved:
     *
     *  laplace A - A/y  = - j
     */
    double diff=0;
#pragma omp parallel for schedule(static) reduction(+:diff)
    for(int r=1;r<NR-1;r++) {
        double oor2=1./(r*r);
        for(int z=1+((1+parity+r)&1);z<NZ-1;z+=2) {
            double neighbours=A[r][z+1]+A[r][z-1]+A[r+1][z]+A[r-1][z];
            double firstorder=(A[r+1][z]-A[r-1][z])/(2*r);
            double update=(neighbours+firstorder+I[r][z])/(4.+oor2);
            diff+=fabs(update-A[r][z]);
            A[r][z]= omega*update+ (1-omega)*A[r][z];
        }
    }
    return diff;
}/*}}}*/

void write_Ar(const char *name)/*{{{*/
{
    FILE *F=fopen(name,"w");
    if(!F) err(1,"Could not create %s for an A field",name);
    for(int r=0;r<NR;r++) {
        for(int z=0;z<NR;z++)
            fprintf(F," %g",A[r][z]*r);
        fprintf(F,"\n");
    }
    fclose(F);
}/*}}}*/

void solver()/*{{{*/
{
    double tolerance=1e-8;
    double diff=1;
    double omega=1.995;
    int it=0;
    do {
        diff=update(0,omega); /* update all even sites */
        diff+=update(1,omega); /* update all odd sites */
        it++;
        fprintf(stderr,"it %d residual %g\n",it,diff);
    } while(diff>tolerance);
    fprintf(stderr,"Solver has converged after %d iterations, residual = %g\n",it,diff);
}/*}}}*/

int main(int argc,char **argv)
{
    setup();
    solver();
    write_Ar("Ar.dat");
}
