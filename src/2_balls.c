#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <unistd.h>

/* we define the number of particles as a compile time constant */
#define N 50
// 50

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
double Gamma=0.1; //0.1
double Diameter=0.5;
double L=10; /* box size */

void readout(FILE *F)/*{{{*/
{
    double diasq=Diameter*Diameter;
    double oodiasq=1./diasq;
    double kinetic_energy=0;
    double potential_energy=0;
    for(int i=0;i<N;i++) {
        kinetic_energy+=0.5*S.P[i].mass*(S.P[i].vx*S.P[i].vx+S.P[i].vy*S.P[i].vy);
    }
    for(int i=1;i<N;i++) for(int j=0;j<i;j++) {
        double dx=S.P[i].qx-S.P[j].qx;
        double dy=S.P[i].qy-S.P[j].qy;
        if(dx*dx+dy*dy<diasq*8) {
            double distance=hypot(dx,dy);
            //potential_energy-=1/distance; //grav syst
            potential_energy+=exp(-0.5*distance*distance*oodiasq); //repulsion between balls
        }
    }
    potential_energy*=Gamma;
    double energy=kinetic_energy+potential_energy;
    //count number of the first N/2 particles that are in the right half
    int count=0;
    for (int i=0; i<N/2; i++)
	    count+=S.P[i].qx>L/2?1:0;
    fprintf(F,"%g %g %g %g %d",
            S.t,energy,kinetic_energy,potential_energy,count);

    for(int i=0;i<N;i++)
        fprintf(F," %g %g",S.P[i].qx,S.P[i].qy);
    fprintf(F,"\n");
}/*}}}*/

void gnuplot_visualization(FILE *F)/*{{{*/
{
    fprintf(F,"p '-' u 1:2:(%g):3 with circles lc var\n",Diameter*0.5);
    for(int i=0;i<N;i++)
        fprintf(F,"%g %g %d\n",S.P[i].qx,S.P[i].qy,i<N/2?1:2);
    fprintf(F,"e\n");
}/*}}}*/

FILE *gnuplot_init()/*{{{*/
{
    FILE *G=popen("gnuplot","w");
    fprintf(G,"set style fill solid\n");
    fprintf(G,"set xrange [%g:%g]\n",0.,L);
    fprintf(G,"set yrange [%g:%g]\n",0.,L);
    return G;
}/*}}}*/

void equation_of_motion()/*{{{*/
{
    const double h=S.h;
    double diasq=Diameter*Diameter;
    double oodiasq=1./diasq;
    for(int i=1;i<N;i++) for(int j=0;j<i;j++) {
        double dx=S.P[i].qx-S.P[j].qx;
        double dy=S.P[i].qy-S.P[j].qy;
        if(dx*dx+dy*dy<diasq*8) {
            double distance=hypot(dx,dy);
            //double hfij_factor=Gamma*h/(distance*distance*distance); planetary syst
            double hfij_factor=Gamma*h*exp(-0.5*distance*distance*oodiasq)*oodiasq;
            double hfij_x=hfij_factor*dx;
            double hfij_y=hfij_factor*dy;
            S.P[i].vx+=hfij_x;
            S.P[i].vy+=hfij_y;
            S.P[j].vx-=hfij_x;
            S.P[j].vy-=hfij_y;
        }
    }
    for(int i=0;i<N;i++) {
        S.P[i].qx+=h*S.P[i].vx;
        S.P[i].qy+=h*S.P[i].vy;
        /* walls */
        if(S.P[i].qx>L) { 
            S.P[i].qx=2*L-S.P[i].qx;
            S.P[i].vx=-S.P[i].vx;
        }
        if(S.P[i].qy>L) { 
            S.P[i].qy=2*L-S.P[i].qy;
            S.P[i].vy=-S.P[i].vy;
        }
        if(S.P[i].qx<0) { 
            S.P[i].qx=-S.P[i].qx;
            S.P[i].vx=-S.P[i].vx;
        }
        if(S.P[i].qy<0) { 
            S.P[i].qy=-S.P[i].qy;
            S.P[i].vy=-S.P[i].vy;
        }
    }
    S.t+=h;
}/*}}}*/


double my_random()
{
    return random()*4.65661287307739e-10;
}

void initial_condition()/*{{{*/
{
    S.t=0;
    S.h=0.01;
    double vmag=0.1;
    srandom(time(NULL));
    for(int i=0;i<N;i++) {
        S.P[i].mass=1.;
        S.P[i].vx=(my_random()-0.5)*vmag;
        S.P[i].vy=(my_random()-0.5)*vmag;
        S.P[i].qx=(L/2)*my_random()+(i<N/2?0:L/2.); //first N/2 particles in 1 half, other N/2 particles in the other
        //S.P[i].qx=L*my_random(); //random x position
        S.P[i].qy=L*my_random();
    }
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
    double tmax=1000;
    initial_condition();
    initialize_leap_frog();
    readout(stdout);
    FILE *G=gnuplot_init();
    for(int tstep=0;S.t<tmax;tstep++) {
        equation_of_motion();
        readout(stdout);
        if((tstep%100)==0) {
           gnuplot_visualization(G);
           usleep(5000);
        }
    }
    fprintf(G,"pause -1\n");
    pclose(G);
}
