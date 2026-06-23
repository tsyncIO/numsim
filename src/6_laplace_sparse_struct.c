


#include <stdio.h>
#include <stdlib.h>
#include <err.h>
#include <math.h>

/* The define lines will make 'Nx' and 'Ny
 * synonyms for the tokes that are written after which.
 * Every time an 'Nx' appears, what stands here will be simple
 * copied there.
 */
/* There problem size */
#define Nx 100
#define Ny 100

/* We will store in this array the value 'UNKNOWN' if Phi is
 * an unknown there,
 * or a non-zero value if a bondary condition is set at that point.
 */
#define UNKNOWN -9999
double Problem[Nx][Ny]; /* this is a global variable, 
                           in this case it is a 2d array of doubles */
int N;                  /* counts the unknowns */
int Index[Nx][Ny];      /* -1 if not an unknown, 0..N-1 if unknown */
int Coord[Nx*Ny][2];    /* [0] is the x coord, [1] is the y coord */


struct site {
    double diagonal;
    double neighbour_coeff[4];
    int neighbour_index[4];
};


void problem_reset()/*{{{*/
{
    /* mark all elemements of 'Problem' as  UNKNOWN */
    for(int x=0;x<Nx;x++) for(int y=0;y<Ny;y++)
        Problem[x][y]=UNKNOWN;
    /* whatever will stay 'UNKNOWN' after setting the boundary
     * conditions will count as something that the progrum must calculate
     */
}/*}}}*/

void problem_boxes()/*{{{*/
{
    /* External box with potential +1, internal box with -1 */
    /* The outmost boundary */
    for(int x=0;x<Nx;x++) Problem[x][Ny-1]=Problem[x][0]=+1;
    for(int y=0;y<Ny;y++) Problem[0][y]=Problem[Nx-1][y]=+1;
    /* size of the inner box */
    int x1=Nx/3;
    int x2=2*Nx/3;
    int y1=Ny/3;
    int y2=2*Ny/3;
    /* we also fill the interior because we dont want a solution
     * in the interior of the inner box, so we do not want
     * the value 'UNKNOWN' to be left there. */
    for(int x=x1;x<x2;x++) for(int y=y1;y<y2;y++)
        Problem[x][y]=-1;
}/*}}}*/

void problem_capacitor()/*{{{*/
{
    int x1=Nx/3;
    int x2=2*Nx/3;
    int y1=Ny/3;
    int y2=2*Ny/3;
    /* upper surface */
    for(int x=x1;x<x2;x++) Problem[x][y1]=+1;
    for(int x=x1;x<x2;x++) Problem[x][y2]=-1;
}/*}}}*/

void problem_write(const char *name)/*{{{*/
{
    FILE *F=fopen(name,"w");
    if(!F) err(1,"Could not create the file %s",name);
    for(int x=0;x<Nx;x++) { 
        for(int y=0;y<Ny;y++) {
            fprintf(F," %g",Problem[x][y]);
        }
        fprintf(F,"\n");
    }
    fclose(F);
}/*}}}*/

void phi_write(const char *name)/*{{{*/
{
    FILE *F=fopen(name,"w");
    if(!F) err(1,"Could not create the file %s",name);
    for(int y=0;y<Ny;y++) {
        for(int x=0;x<Nx;x++) { 
            fprintf(F," %g",Problem[x][y]);
        }
        fprintf(F,"\n");
    }
    fclose(F);
}/*}}}*/

void E_write(const char *name)/*{{{*/
{
    FILE *F=fopen(name,"w");
    if(!F) err(1,"Could not create the file %s",name);
    for(int x=0;x<Nx-1;x++) { 
        for(int y=0;y<Ny-1;y++) {
            double dx=Problem[x+1][y]-Problem[x][y];
            double dy=Problem[x][y+1]-Problem[x][y];
            double len=1./hypot(dx,dy);
            fprintf(F,"%d %d %g %g\n",
                    x,y,dx*len,dy*len);
        }
        fprintf(F,"\n");
    }
    fclose(F);
}/*}}}*/

void index_build()/*{{{*/
{
    /* We are counting the number of unknowns -> N */
    /* We will use and index 0 .. N-1 the refer to the unknowns */
    /* We are building two tables:
     * Index[x][y] will give -1 if it is NOT an unknown,
     * and a number between 0 and N-1 if it is an unknown. It stores
     * its index.
     * Coord[i][0] gives the x coordinate fo the site with inidex i,
     * Coord[i][1] gives the y coordinate fo the site with inidex i
     */
    N=0;
    for(int x=0;x<Nx;x++) for(int y=0;y<Ny;y++) {
        if(Problem[x][y]!=UNKNOWN) Index[x][y]=-1;
        else {
            Coord[N][0]=x;
            Coord[N][1]=y;
            Index[x][y]=N++;
        }
    }
}/*}}}*/

double SOR_update(int dir,double omega)
{
    int imin=dir>0?0:N-1;
    int imax=dir>0?N-1:0;
    int istep=dir>0?1:-1;
    double diff=0.;
    for(int i=imin;i!=imax;i+=istep) {
        int x=Coord[i][0];
        int y=Coord[i][1];
        double d=0.25*(
                Problem[x-1][y]+
                Problem[x+1][y]+
                Problem[x][y+1]+
                Problem[x][y-1]
                );
        diff+=fabs(d-Problem[x][y]);
        Problem[x][y]=omega*d+(1-omega)*Problem[x][y];
    }
    return diff/N;
}

void SOR_solver()
{
    /* initial field: all zeros */
    for(int i=0;i<N;i++) {
        int x=Coord[i][0];
        int y=Coord[i][1];
        Problem[x][y]=0.;
    }
    double diff=1;
    double omega=0.5;
    int j=0;
    for(j=0;diff>1e-8 && j<10000;j++) {
        SOR_update(1,omega);
        diff=SOR_update(-1,omega);
    }
    fprintf(stderr,"diff=%g after %d iterations\n",diff,j);
}


int main()
{
    problem_reset();
    problem_boxes();
//    problem_capacitor();
//    problem_write("problem.debug");
    index_build();
    SOR_solver();
    phi_write("phi_sparse.dat");
    E_write("E.dat");
}
