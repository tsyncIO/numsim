#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<err.h>

#define NZ 100
#define NR 100

double Solenoid_Length=0.4;
double Solenoid_Radius=0.2;
int Solenoid_N=10; //how many solenoids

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
}/*}}}*/

void write_Ar(const char *name)/*{{{*/
{
}/*}}}*/

void solver()/*{{{*/
{
}/*}}}*/

int main(int argc,char **argv)
{
    setup();
    solver();
    write_Ar("Ar.dat");
}
