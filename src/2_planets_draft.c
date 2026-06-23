#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* we define the number of particles as a compile time constant */
#define N 3

/* struct declaration (in C++ this will be a class),
 * this defines a data type, not an instance */

struct particle {
	/*
        each particle is defined by its mass, position and velocity (on x and y axis)
	store these values in a structure
	*/
};

struct system {
	/*
	describe the system at a time slice t. We have N particles that evolved for a time t, with a time step h
	*/
};

/* the system is placed here as a global variable */
struct system S;
double Gamma=1e-2;


void readout(FILE *F)/*{{{*/
{
	/*
	read the situation of the system at a given time slice.
	Compute kinetic energy, potential energy and total energy of the system. 
	Save it in a line of the file *F. Write also the positions of all (3) particles
	   */
}/*}}}*/

void equation_of_motion()/*{{{*/
{
	/*
	we evolve the system according the leap frog equations from time slice t to to the next time slice
	remember that in leap frog q(t) -> p(t+1/2) -> q(t+1) -> ...
	*/
}/*}}}*/


void initialize_leap_frog()
{
	/*
	we need to initialise our equation of motion. For the leap frog, q(t) and p(t) have to be updated asynchronously (see lesson 1)
        we start by initialising the position qx(0), qy(0) for each of the particles, with their input velocities taken as the velocities of the t=0-1/2 time step.
	*/
}

void initial_condition()/*{{{*/
{
	/*
	initialise the system structure
	Initialise the time, give a time step. 
	Give initialisation conditions for each of the particles. One is very big (the Sun), one is big (the Earth), one is small (the Moon)
	Give them small starting velocities
	 */
}

int main(int argc,char **argv)
{
    double tmax=100;
    initial_condition();
    initialize_leap_frog();
    readout(stdout);
    for(int tstep=0;S.t<tmax;tstep++) {
        equation_of_motion();
        readout(stdout);
    }
}
