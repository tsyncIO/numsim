#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* we define the number of particles as a compile time constant */
#define N 3

/* struct declaration (in C++ this will be a class),
 * this defines a data type, not an instance */

struct particle {
    double qx; 
    double qy;
    double vx;
    double vy;
    double mass;
};

struct system {
    struct particle P[N];
    double t;
    double h; /* time step */
};

/* the system is placed here as a global variable */
struct system S;
double Gamma=1e-2;
double L=10.;

void readout(FILE *F)/*{{{*/
{
    double kinetic_energy=0;
    double potential_energy=0;
    for(int i=0;i<N;i++) {
        kinetic_energy+=0.5*S.P[i].mass*(S.P[i].vx*S.P[i].vx+S.P[i].vy*S.P[i].vy);
    }
    for(int i=1;i<N;i++) for(int j=0;j<i;j++) {
        double dx=S.P[i].qx-S.P[j].qx;
        double dy=S.P[i].qy-S.P[j].qy;
        double distance=hypot(dx,dy);
        //printf("%d %d distance=%g (%g,%g) vs (%g,%g)\n",i,j,distance, S.P[i].qx,S.P[i].qy,S.P[j].qx,S.P[j].qy);
        potential_energy-=S.P[i].mass*S.P[j].mass/distance;
    }
    potential_energy*=Gamma;
    double energy=kinetic_energy+potential_energy;
    fprintf(F,"%g %g %g %g",
            S.t,energy,kinetic_energy,potential_energy);
    for(int i=0;i<N;i++)
        fprintf(F," %g %g",S.P[i].qx,S.P[i].qy);
    fprintf(F,"\n");
}/*}}}*/

void equation_of_motion()/*{{{*/
{
    const double h=S.h;
    for(int i=1;i<N;i++) for(int j=0;j<i;j++) {
        double dx=S.P[i].qx-S.P[j].qx;
        double dy=S.P[i].qy-S.P[j].qy;
        double distance=hypot(dx,dy);
        double hfij_factor=-Gamma*h/(distance*distance*distance);
        double hfij_x=hfij_factor*dx;
        double hfij_y=hfij_factor*dy;
        S.P[i].vx+=S.P[j].mass*hfij_x;
        S.P[i].vy+=S.P[j].mass*hfij_y;
        S.P[j].vx-=S.P[i].mass*hfij_x;
        S.P[j].vy-=S.P[i].mass*hfij_y;
    }
    for(int i=0;i<N;i++) {
        S.P[i].qx+=h*S.P[i].vx;
        S.P[i].qy+=h*S.P[i].vy;
	//walls: L border
	if (S.P[i].qx>L){
		S.P[i].qx=2*L-S.P[i].qx;
		S.P[i].vx=-S.P[i].vx;
	}
	if (S.P[i].qy>L){
		S.P[i].qy=2*L-S.P[i].qy;
		S.P[i].vy=-S.P[i].vy;
	}
	//walls: 0 border
	if (S.P[i].qx<0){
		S.P[i].qx=-S.P[i].qx;
		S.P[i].vx=-S.P[i].vx;
	}
	if (S.P[i].qy<0){
		S.P[i].qy=-S.P[i].qy;
		S.P[i].vy=-S.P[i].vy;
	}
    }
    S.t+=h;
}/*}}}*/

void initial_condition()/*{{{*/
{
    S.t=0;
    S.h=0.01;
    // Sun
    S.P[0].mass=10; //10
    S.P[0].vx=0;
    S.P[0].vy=-0.012;
    S.P[0].qx=0;
    S.P[0].qy=0;
    // Earth
    S.P[1].mass=1; //1
    S.P[1].vx=0;
    S.P[1].vy=0.1;
    S.P[1].qx=5;
    S.P[1].qy=0;
    // Moon
    S.P[2].mass=0.1; //0.1
    S.P[2].vx=0;
    S.P[2].vy=0.2;
    S.P[2].qx=5.5;
    S.P[2].qy=0;
}/*}}}*/

void initialize_leap_frog()
{
    /* set coordinates forward by half a step */
    double hhalf=0.5*S.h;
    for(int i=0;i<N;i++) {
        S.P[i].qx += hhalf *S.P[i].vx;
        S.P[i].qy += hhalf *S.P[i].vy;
    }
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
