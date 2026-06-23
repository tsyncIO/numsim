#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <iostream>

struct coord
{
	double p,q;
	double t;
};

void init(struct coord *xnew, const struct coord *x, double h);
void update(struct coord *xnew, const struct coord *x, double h);
double force(const struct coord *x);
double energy(const struct coord *x);
void print_coord(const struct coord *x);
void evolution(struct coord *x0,double tmax, double h);

int main(int argc, char ** argv)
{
	//default starting point
	struct coord x0={1,0.,0.};
	//some choice of parameters
	double tmax=1;
	int N=50;
	double h=tmax/N;
	printf("par tmax %g N %d h %e \n",tmax,N,h);
	evolution(&x0,tmax,h);

	return 0;
}

void init(struct coord *xnew, const struct coord *x, double h)
{
	//q: at t=0
	//p: at t=1/2
	xnew->p=x->p - 0.5*h*force(x);
	xnew->q=x->q; //the pointer x bring us to a struct, that has a value in the q field. we take that value and we give it to another structure, whose address is given by xnew
	//if we do not allocate space with the "new" keyboard (inside the evolution function) this instruction won't work
	xnew->t=0;
}

void update(struct coord *xnew, const struct coord *x, double h)
{
	//q: at t
	//p: at t+h/2
	xnew->p=x->p+h*force(x);
	xnew->q=x->q+h*xnew->p;
	xnew->t=x->t+h;
}

double force(const struct coord *x)
{
	// -dV/dq
	return -sin(x->q);
}

double energy(const struct coord *x)
{
	//1/2p^2+V(q)
	double p=x->p;
	double q=x->q;
	return 0.5*p*p-cos(q);
}

void print_coord(const struct coord *x)
{
    printf("%g %g %g %g\n",x->t,x->q,x->p,energy(x));
}

void evolution(struct coord *x0,double tmax, double h)
{
	h=fabs(h);
	int nmax=1+tmax/h;
	std::vector<coord *> series(nmax,nullptr); //vector of pointers. Each pointer points to a struct coord
	series[0]=new struct coord; //we want a pointer to a struct. we need to allocate space for it first. new will give the memory address to this space
	init(series[0],x0,h);
	print_coord(series[0]);
	for (int n=1;n<nmax;n++){
		series[n]=new struct coord;
		update(series[n],series[n-1],h);
		print_coord(series[n]);
	}
}




