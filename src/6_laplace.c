#include <stdio.h>
#include <stdlib.h>
#include <err.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_linalg.h>

/* The define lines will make 'Nx' and 'Ny
 * synonyms for the tokes that are written after which.
 * Every time an 'Nx' appears, what stands here will be simple
 * copied there.
 */
/* There problem size */
#define Nx 50
#define Ny 50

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

gsl_matrix *A;
gsl_vector *b;
gsl_vector *phi;        /* the solution will come here */;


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
    const double *result=gsl_vector_ptr(phi,0);
    for(int y=0;y<Ny;y++) {
        for(int x=0;x<Nx;x++) { 
            int i=Index[x][y];
            if(i==-1)
                fprintf(F," %g",Problem[x][y]);
            else
                fprintf(F," %g",result[i]);
        }
        fprintf(F,"\n");
    }
    fclose(F);
}/*}}}*/

void E_write(const char *name)/*{{{*/
{
    FILE *F=fopen(name,"w");
    if(!F) err(1,"Could not create the file %s",name);
    const double *result=gsl_vector_ptr(phi,0);
    double len=5;
    for(int x=0;x<Nx-1;x++) { 
        for(int y=0;y<Ny-1;y++) {
            int i=Index[x][y];
            int ix=Index[x+1][y];
            int iy=Index[x][y+1];
            if(i>=0 && ix>=0 && iy>=0)  {
                double dx=result[ix]-result[i];
                double dy=result[iy]-result[i];
                fprintf(F,"%d %d %g %g\n",
                        x,y,dx*len,dy*len);
            }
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
            /* site is in Omega */
            Coord[N][0]=x;
            Coord[N][1]=y;
            Index[x][y]=N++;
        }
    }
}/*}}}*/

void matrix_write(const char *name)/*{{{*/
{
    FILE *F=fopen(name,"w");
    if(!F) err(1,"Could not save the matrix under the name %s",name);
    for(int i=0;i<N;i++) {
        for(int j=0;j<N;j++)
            fprintf(F," %g",gsl_matrix_get(A,i,j));
        fprintf(F,"\n");
    }
    fclose(F);
}/*}}}*/

void matrix_build()/*{{{*/
{
    /* create new NxN matrix and set all elements to zero */
    A=gsl_matrix_calloc(N,N);
    b=gsl_vector_calloc(N);
    phi=gsl_vector_calloc(N);
    double *bptr=gsl_vector_ptr(b,0);
    for(int i=0;i<N;i++) {
        int x=Coord[i][0];
        int y=Coord[i][1];
        int neumann=0; /* Neumann b.c. in how many dirs */
        /* neighbours */
        if(x<Nx-1) { 
            /* I am not on the edge */
            if(Index[x+1][y]==-1) /* Dirichlet boundary */ 
                bptr[i]+=Problem[x+1][y];
            else /* neighbour is an unknown */ {
                gsl_matrix_set(A,Index[x+1][y],i,-1);
            }
        } else /* Neunmann boundary */ {
            neumann++;
        }
        if(y<Ny-1) { 
            /* I am not on the edge */
            if(Index[x][y+1]==-1) /* Dirichlet boundary */ 
                bptr[i]+=Problem[x][y+1];
            else /* neighbour is an unknown */ {
                gsl_matrix_set(A,Index[x][y+1],i,-1);
            }
        } else /* Neunmann boundary */ {
            neumann++;
        }
        if(x>0) { 
            /* I am not on the edge */
            if(Index[x-1][y]==-1) /* Dirichlet boundary */ 
                bptr[i]+=Problem[x-1][y];
            else /* neighbour is an unknown */ {
                gsl_matrix_set(A,Index[x-1][y],i,-1);
            }
        } else /* Neunmann boundary */ {
            neumann++;
        }
        if(y>0) { 
            /* I am not on the edge */
            if(Index[x][y-1]==-1) /* Dirichlet boundary */ 
                bptr[i]+=Problem[x][y-1];
            else /* neighbour is an unknown */ {
                gsl_matrix_set(A,Index[x][y-1],i,-1);
            }
        } else /* Neunmann boundary */ {
            neumann++;
        }
        /* diagonal */
        gsl_matrix_set(A,i,i,4-neumann);       
    }
}/*}}}*/

void matrix_solve()/*{{{*/
{
    gsl_permutation *perm=gsl_permutation_alloc(N);
    int sign=1;
    gsl_linalg_LU_decomp(A,perm,&sign);
    gsl_linalg_LU_solve(A,perm,b,phi);
    gsl_permutation_free(perm);
}/*}}}*/


int main()
{
    problem_reset();
//    problem_boxes();
    problem_capacitor();
//    problem_write("problem.debug");
    index_build();
    matrix_build();
    matrix_write("matrix.dat");
    matrix_solve();
    phi_write("phi.dat");
    E_write("E.dat");
}
