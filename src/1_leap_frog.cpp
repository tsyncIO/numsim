#include <cstdio>
#include <vector>
#include <cmath>
#include <getopt.h>
#include <cstdlib>
#include <iostream>
#include <fstream>

struct coord
{
	double p,q;
	double t;
};

void init(std::vector<coord> & coords, struct coord x0, double h,int n=0); //x0: initial point in phase space
void update(std::vector<coord> & coords,int n, int n1, double h); //1 step of evolution
double force(struct coord x);
double energy(struct coord x);
void print_coord(struct coord x);
void evolution(struct coord x0, double tmax, double h);

int main(int argc, char ** argv)
{
	//default starting point
	struct coord default_x0={1,0.,0.};
	//default user option
	double tmax=10;
	double h=0.01;
	//select user option from command line
	//example of command: ./pendulum -t1 -N50
	// or ./pendulum -p0.5 -t1 -h0.2
	int o;
	while((o=getopt(argc,argv,"t:h:p:q:N:"))!=-1) switch(o) {
		case 't': tmax=atof(optarg); break;
		case 'h': h=atof(optarg); break;
		case 'N': h=tmax/atof(optarg); break;
		case 'p': default_x0.p=atof(optarg); break;
		case 'q': default_x0.q=atof(optarg); break;
		default: exit(EXIT_FAILURE);
	}
	if (h<=0) 
		std::cerr << "Invalid time step (-h)" << std::endl;
	if (tmax<=0) 
		std::cerr << "Invalid tmax (-t)" << std::endl;
	
	printf("parameters: tmax %g h %e \n",tmax,h);
	evolution(default_x0,tmax,h);

	return 0;
}

void init(std::vector<coord> & coords, struct coord x0, double h,int n)
{
	//q: at t=0
	//p: at t=1/2
	coords[0].p=x0.p-0.5*h*force(x0);
	coords[0].q=x0.q;
	coords[0].t=0;
}

void update(std::vector<coord> & coords,int n, int nold, double h)
{
	//q: at t
	//p: at t+h/2
	coords[n].p= coords[nold].p + h*force(coords[nold]);
	coords[n].q= coords[nold].q + h*coords[n].p;
	coords[n].t= coords[nold].t + h;
}

double force(struct coord x)
{
	// -dV/dq
	return -sin(x.q);
}

double energy(struct coord x)
{
	//1/2 p^2 + V(q)
	double p=x.p;
	double q=x.q;
	return 0.5*p*p-cos(q);
}

void print_coord(struct coord x)
{
    printf("%g %g %g %g\n",x.t,x.q,x.p,energy(x));
}

void evolution(struct coord x0,double tmax, double h)
{
	h=fabs(h);
	int nmax=1+tmax/h;
	std::vector<coord > series(nmax);
	init(series,x0,h); 
	print_coord(series[0]);
	for (int n=1;n<nmax;n++){
		update(series,n,n-1,h);
		print_coord(series[n]);
	}
}




