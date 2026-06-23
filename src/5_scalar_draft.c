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

    double *A; /* A is the most recent time slice: phi(x) at time t */
    double *B; /* B is the previous slice, at t-dt */
    //think of leap frog: we needed to save q(t) and p(t-1/2)
    neighbour_table_t neighbour_table; 
    //for each x in the box, we want to save which are its four nearest neighbours in a table
    //that will turn practical to compute the laplacian (see Eq.(13) of the notes)
    int nx, ny; //box sizes
    int n; //n=nx*ny
    double dt;
    double msq; //m^2
    double lambda;
    double h; //careful! it is not the time step as leap frog, it is the coefficient of the phi^1 term in the potential
    double t;
    double eta; //damping parameter
    double Tkin; //kinetic energy
    int Tkin_nmeasurement; //number of measurements
};

int site2index(int x,int y,int nx,int ny)
{
	//x,y: 2d coordinates
	//output: a 1d index 
	//we want to flatten the 2d coordinate system in a 1d index
	//we also want to consider the boundary conditions: what happens if x >> nx or y >> ny?
}

neighbour_table_t neighbour_table_init(int nx,int ny)
{
    neighbour_table_t tmp_table;
    tmp_table=malloc(sizeof(int)*4*nx*ny);//size of the table: size of the box
    if(!tmp_table) err(1,"Allocation of neigbour table with nx=%d ny=%d has failed",nx,ny);
    //each element of the table is of new defined type neighbour_table_t, so it a pointer to an array of 4 int
    //for each element we save the positions of its 4 nearest neighbours 
    //fill the table
    return tmp_table;
}


void field_init(struct field *phi,int nx,int ny)/*{{{*/
{
 //initiate the field struct phi
}/*}}}*/

void field_destroy(struct field *phi)/*{{{*/
{
	//clean the memory: free all the pointers!
}/*}}}*/

void field_ic_random(struct field *phi)
{
	//initiate phi(0), phi(-dt) as suggested in Exercise 3
}

double field_laplace(const struct field *phi,int i)
{
	//Eq.(13) of the notes
	//compute the laplacian of phi at time t
	//i: it is a 1d index (see site2index function)
}

double field_energy(const struct field *phi)
{
	//compute Ekinetic, Egradient, Epotential (see Eqs.20-22 of the notes)
	//then the final energy (see Eq.(19))
       //divide the final energy by n to obtain the energy pro site	
}

double field_temperature(const struct field *phi)
{
	//compute the temperature (Eq.(23)) (easy once kinetic energy is computed)
	//see Eq.(23) of the notes
}

void field_update(struct field *phi)
{
	//update phi(x): compute phi(t+dt)
	//see Eq.(18) of the notes
	//tricky part: to compute phi(t+dt) we need both phi(t) and phi(t-dt)
	//that's why in the struct field we saved both time slices

	//careful! at the end of the function, we will have updated both A and B
	//A will always be the most recent time slice, B the one before
}

void field_measure(FILE *F,struct field *phi)
{
	//write to file F: t, phi average, phi variance, energy
}

void field_dump(struct field *phi)
{
	//write all the time slice to a file: phi for each site
}

void measure_field_temperature(struct field *phi)
{
    phi->Tkin+=field_temperature(phi);
    phi->Tkin_nmeasurement++;
}

int main(int argc,char **argv)/*{{{*/
{
    int nx=100; //default lattice size
    int ny=100;
    int o;
    double tmax=1000;
    srandom(time(NULL));
    while((o=getopt(argc,argv,"l:S:"))!=-1) switch(o) {
        case 'l': sscanf(optarg,"%dx%d",&nx,&ny); break; //instead of using default lattice size, we can take it as input from the command line
        case 'S': srandom(atoi(optarg)); break; //seed a new seed for the pseudo-random generators
        default: exit(EXIT_FAILURE);
    }
    if(nx<2 || ny<2 || nx*ny>4000000)
        err(1,"Invalid lattice size");
    struct field phi; //declare phi as a struct
    //phi: it is a field, phi(x). for each time, we do not need to save only one value, but a grid of values for each x in the box
    //here we would also save the theory parameters (like m, lambda, etc.)
    field_init(&phi,nx,ny); //initialise phi
    field_ic_random(&phi); //set up an initial noise as the hint in Exercise 3
    FILE *M=fopen("measurement.dat","w");
    for(int step=0;phi.t<tmax;step++) {
        if(step==(int)(10/phi.dt)) phi.eta=0.2; //activate the damping
        if(step==(int)(30/phi.dt)) phi.eta=0.0; //deactivate the damping
        measure_field_temperature(&phi); //measure the temperature
        if(step%8==0) { 
            field_measure(M,&phi); //save to file the following: phi average and variance, energy
//            field_dump(&phi); // save to file phi(x) at time t 
        }
        field_update(&phi); //update phi(x) according to the equation of motion
    }
    fclose(M);
    field_destroy(&phi); //free all the pointers that have been declared!
}/*}}}*/

