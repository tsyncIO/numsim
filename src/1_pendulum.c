#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <err.h>
#include <getopt.h>

struct coord
{
    double p,q;
    double t;
};

void (*update_method)(struct coord *xnew,const struct coord *x,double h);
void (*init_method)(struct coord *xnew,const struct coord *x,double h);

double force(const struct coord *x)/*{{{*/
{
    /* returns - dVdq */
    return -sin(x->q);
}/*}}}*/

double energy(const struct coord *x)/*{{{*/
{
    double p=x->p;
    double q=x->q;
    return 0.5*p*p-cos(q);
}/*}}}*/

void update_leapfrog(struct coord *xnew,const struct coord *x,double h)/*{{{*/
{
    /* x->p is understood at t-h/2
     * x->q is understood at t
     */
    xnew->p = x->p + h * force(x); 
    xnew->q = x->q + h * xnew->p;
    xnew->t = x->t + h;
}/*}}}*/

void init_leapfrog(struct coord *xnew,const struct coord *x,double h)/*{{{*/
{
    /* make p to be at time slice -1/2 */
    xnew->p = x->p - 0.5*h * force(x);
    xnew->q = x->q ;
    xnew->t = 0;
}/*}}}*/

void update_omelyan(struct coord *xnew,const struct coord *x,double h)/*{{{*/
{
    double alpha=0.1667;
    double om2a=1-2*alpha;
    xnew->p = x->p + alpha*h * force(x);
    xnew->q = x->q + (h/2.) * xnew->p;
    xnew->p = xnew->p + om2a*h * force(xnew);
    xnew->q = xnew->q + (h/2.) * xnew->p;
    xnew->p = xnew->p + alpha*h*force(xnew);
    xnew->t = x->t + h;
}/*}}}*/

void update_euler(struct coord *xnew,const struct coord *x,double h)/*{{{*/
{
    xnew->p = x->p + h * force(x);
    xnew->q = x->q + h * x->p;
    xnew->t = x->t + h;
}/*}}}*/

void init_generic(struct coord *xnew,const struct coord *x,double h)/*{{{*/
{
    xnew->p = x->p;
    xnew->q = x->q ;
    xnew->t = 0;
}/*}}}*/

void update_symplectic_euler(struct coord *xnew,const struct coord *x,double h)/*{{{*/
{
    xnew->p = x->p + h * force(x); /* force depends on q only */
    xnew->q = x->q + h * xnew->p;
    xnew->t = x->t + h;
}/*}}}*/

void print_coord(const struct coord *x)/*{{{*/
{
    printf("%g %g %g %g\n",x->t,x->q,x->p,energy(x));
}/*}}}*/

void evolution(struct coord *x0,double tmax,double h)/*{{{*/
{
    h=fabs(h);
    int nmax=1+tmax/h;
    struct coord *series=malloc(sizeof(series[0])*nmax);
    if(!series) err(1,"Could not allocate for %d coordinates",nmax);
    init_method(series,x0,h);
    print_coord(&series[0]);
    for(int n=1;n<nmax;n++) {
        update_method(&series[n],&series[n-1],h);
        print_coord(&series[n]);
    }
    free(series);
}/*}}}*/

int main(int argc,char **argv)
{
    /* default initial condition */
    struct coord x0={1,0.};
    double tmax=10;
    double h=0.01;
    double rescale=0.1;
    int o;
//    init_method=init_leapfrog; update_method=update_leapfrog;
    init_method=init_generic; update_method=update_omelyan;
//    init_method=init_generic; update_method=update_euler;
//    init_method=init_generic; update_method=update_symplectic_euler;
    while((o=getopt(argc,argv,"t:h:p:q:N:"))!=-1) switch(o) {
        case 't': tmax=atof(optarg); break;
        case 'h': h=atof(optarg); break;
        case 'N': h=tmax/atof(optarg); break;
        case 'p': x0.p=atof(optarg); break;
        case 'q': x0.q=atof(optarg); break;
        default: exit(EXIT_FAILURE);
    }
    if(h<=0) errx(1,"Invalid time step (-h)");
    if(tmax<=0) errx(1,"Invalid tmax (-t)");
    evolution(&x0,tmax,h);
}
