#include  <stdio.h>
#include  <stdlib.h>
#include  <math.h>
#include  <err.h>
#include  <getopt.h>
#include  <time.h>

 /* we define a new type of variable: a pointer to arrays of four */
typedef int (*neighbour_table_t)[4]; 

struct field
{
	//write all the parameters and observables that describe phi(x)
    /* two slices one after the other */
    double *A; /* A is the most recent, at time t */
    double *B; /* B is the previous slice, at t-dt */
    //think of leap frog: we needed to save q(t) and p(t-1/2)
    neighbour_table_t neighbour_table; //here we save which are the 4 nearest neighbours of x. we will need that to compute the laplacian (see Eq.(13) of the notes)
    int n,nx,ny; //nx, ny: box sizes. n=nx*ny
    double dt;
    double msq; //m^2
    double lambda;
    double h; //careful! it is not the time step as leap frog, it is the coefficient of the phi^1 term in the potential
    double t;
    double eta; //damping parameter
    double Tkin; //kinetic energy
    int Tkin_nmeasurement;
};

int site2index(int x,int y,int nx,int ny)/*{{{*/
{
	//write the coordinates inside the box, considering the boundary conditions
    int xx=(x+nx)%nx; //if x < nx, xx=x. if for example x=nx+2, xx=2
    int yy=(y+ny)%ny;
    return xx+yy*nx; //transform the 2d coordinates (xx,yy) in a 1d index 
}/*}}}*/

neighbour_table_t neighbour_table_init(int nx,int ny)/*{{{*/
{
    neighbour_table_t tmp_table;
    tmp_table=malloc(sizeof(int)*4*nx*ny);
    if(!tmp_table) err(1,"Allocation of neigbour table with nx=%d ny=%d has failed",nx,ny);
    for(int y=0;y<ny;y++)
        for(int x=0;x<nx;x++) {
            int i=site2index(x,y,nx,ny); //1d index i that corresponds to coordinate x,y in the box
	    //essentially we are flattening the 2d box to a linear vector
	    //for each i (a site of the box) we want to save who are the four nearest sites (in the 1d notation)
	    //it may seem trivial, but remember that we just flattened a 2d coordinates matrix to a 1d vector
	    //that means, i+1 is not necessarily be a neighbour of i
            tmp_table[i][0]=site2index(x+1,y,nx,ny); 
            tmp_table[i][1]=site2index(x,y+1,nx,ny);
            tmp_table[i][2]=site2index(x-1,y,nx,ny);
            tmp_table[i][3]=site2index(x,y-1,nx,ny);
        }
    return tmp_table;
}/*}}}*/


void field_init(struct field *phi,int nx,int ny)/*{{{*/
{

    static neighbour_table_t neighbour_table; //this keyword "static" will essentially mean that this variable will be initialised only once
    //even if we call the function again, the previous value will be stored
    //see an easy example in https://www.geeksforgeeks.org/c/static-variables-in-c/
    phi->A=malloc(sizeof(double)*nx*ny); //phi(x) at time t
    phi->B=malloc(sizeof(double)*nx*ny); //phi(x) at time t-dt
    if(!phi->A || !phi->B)
        err(1,"Allocation failure nx=%d ny=%d",nx,ny);
    //setup all the input parameters
    phi->nx=nx;
    phi->ny=ny;
    phi->n=nx*ny;
    phi->dt=0.125;
    phi->msq=-1;
    phi->lambda=1;
    phi->h=0.05;
    phi->t=0;
    phi->eta=0.;
    if(!neighbour_table) neighbour_table=neighbour_table_init(nx,ny);
    phi->neighbour_table=neighbour_table;
    phi->Tkin_nmeasurement=0.;
    phi->Tkin=0.;
}/*}}}*/

void field_destroy(struct field *phi)/*{{{*/
{
	//clean the memory: free all the pointers!
    free(phi->A);
    free(phi->B);
    phi->A=NULL;
    phi->B=NULL;
    phi->nx=0;
    phi->ny=0;
    phi->n=0;
}/*}}}*/

void field_ic_random(struct field *phi)/*{{{*/
{
    int n=phi->n;
    //double phi0=phi->msq>=0?0.:sqrt(-phi->msq/phi->lambda); //value of min. phi
    //if m^2=0, phi0=0, otherwise Eq.(5) of the notes
    for(int i=0;i<n;i++) {
        double uniform=random()/2147483647.; //value between 0 and 1
	//https://linux.die.net/man/3/srandom 
        phi->A[i]=phi->B[i]=0.815+1.63299316185545*(uniform-0.5);
    }
    phi->t=0;
}/*}}}*/

double field_laplace(const struct field *phi,int i)
{
	//Eq.(13) of the notes
    //here is where we see the advantage of the neighbour table
	// we do not need to check here which are the neighbours of index i, it was all saved in the table
    int (*ntab)[4]=phi->neighbour_table;
    return 
         phi->A[ntab[i][0]]
        +phi->A[ntab[i][1]]
        +phi->A[ntab[i][2]]
        +phi->A[ntab[i][3]]
        -4*phi->A[i];
}

double field_energy(const struct field *phi)/*{{{*/
{
    int n=phi->n;
    double kinetic_energy=0;
    double gradient_energy=0;
    double avg_x1=0;
    double avg_x2=0;
    double avg_x4=0;
    for(int i=0;i<n;i++) {
        double x=phi->A[i];
        double y=phi->B[i];
        kinetic_energy+=(x-y)*(x-y); //see Eq.(20) of the notes
        gradient_energy+=field_laplace(phi,i)*x; //see Eq.(21) of the notes
        avg_x1+=x;
        avg_x2+=x*x;
        avg_x4+=x*x*x*x;
    }
    kinetic_energy/=(2*phi->dt*phi->dt);
    gradient_energy*=-0.5;
    double potential_energy=
        +0.5*phi->msq*avg_x2
        +0.25*phi->lambda*avg_x4
        +phi->h*avg_x1; //see Eq.(4,22)
    double energy=kinetic_energy+gradient_energy+potential_energy; //see Eq.(19)
    /* returns per site energy */
    return energy/phi->n;
}/*}}}*/

double field_temperature(const struct field *phi)/*{{{*/
{
	//see Eq.(23) of the notes
    int n=phi->n;
    double kinetic_energy=0;
    for(int i=0;i<n;i++) {
        double x=phi->A[i];
        double y=phi->B[i];
        kinetic_energy+=(x-y)*(x-y);
    }
    kinetic_energy/=(2*phi->dt*phi->dt);
    return kinetic_energy/phi->n;
}/*}}}*/

void field_update(struct field *phi)/*{{{*/
{
    int n=phi->n;
    double dtsq=phi->dt*phi->dt;
    double mfac= -dtsq*phi->msq; //-dt^2 m^2
    double lfac= -dtsq*phi->lambda;
    double lapfac= dtsq;
    double hfac= -dtsq*phi->h;
    double etafac=2*phi->eta*phi->dt;
    /* leapfrog, slice A is not changed, 
     * B:t-dt will be overwritten with slice at t+dt */

    for(int i=0;i<n;i++) {
	    //see Eq.(18) of notes
        double x=phi->A[i];
        phi->B[i] = - phi->B[i] + 2*x + mfac*x + lfac*x*x*x + hfac
            + etafac*( phi->B[i]-x)
            + lapfac*field_laplace(phi,i);
    }
    phi->t+=phi->dt;
    /* swap A and B, because B is the most recent time slice now */
    double *tmp=phi->A;
    phi->A=phi->B;
    phi->B=tmp;
}/*}}}*/

void field_measure(FILE *F,struct field *phi)/*{{{*/
{
    int n=phi->n;
    double norm=1./n;
    double energy=field_energy(phi);
    double phiavg=0;
    double phisqravg=0;
    for(int i=0;i<n;i++) {
        phiavg+=phi->A[i];
        phisqravg+=phi->A[i]*phi->A[i];
    }
    phiavg*=norm;
    phisqravg*=norm;
    double phivar=phisqravg-phiavg*phiavg;
    double Tkin=phi->Tkin/phi->Tkin_nmeasurement;
    phi->Tkin=0.;
    phi->Tkin_nmeasurement=0;
    fprintf(F,"%g %g %g %g\n",phi->t,phiavg,phivar,energy);
}/*}}}*/

void field_dump(struct field *phi)
{
	//write phi(x) to a file
    char name[128];
    sprintf(name,"field_dump_%04.0f",phi->t);
    FILE *F=fopen(name,"w");
    if(!F) err(1,"Could not open the file %s",name);
    for(int y=0;y<phi->ny;y++) {
        for(int x=0;x<phi->nx;x++) {
            int i=site2index(x,y,phi->nx,phi->ny);
            fprintf(F,"%d %d %g\n",x,y,phi->A[i]);
        }
        fprintf(F,"\n");
    }
    fclose(F);
}

void measure_field_temperature(struct field *phi)
{
    phi->Tkin+=field_temperature(phi);
    phi->Tkin_nmeasurement++;
}

int main(int argc,char **argv)/*{{{*/
{
    int nx=100;
    int ny=100;
    int o;
    double tmax=1000;
    srandom(time(NULL));
    while((o=getopt(argc,argv,"l:S:"))!=-1) switch(o) {
        case 'l': sscanf(optarg,"%dx%d",&nx,&ny); break;
        case 'S': srandom(atoi(optarg)); break;
        default: exit(EXIT_FAILURE);
    }
    if(nx<2 || ny<2 || nx*ny>4000000)
        err(1,"Invalid lattice size");
    struct field phi;
    field_init(&phi,nx,ny);
    field_ic_random(&phi);
    FILE *M=fopen("measurement.dat","w");
    for(int step=0;phi.t<tmax;step++) {
        if(step==(int)(10/phi.dt)) phi.eta=0.2; //activate the damping
        if(step==(int)(30/phi.dt)) phi.eta=0.0;
        measure_field_temperature(&phi);
        if(step%8==0) { 
            field_measure(M,&phi);
            //field_dump(&phi);
        }
        field_update(&phi);
    }
    fclose(M);
    field_destroy(&phi);
}/*}}}*/

