#include <complex.h>
#include <math.h>
#include <fftw3.h>
#include <err.h>
/* complex.h must be put before fftw3.h to correctly define fftw_complex */

/* hint:
 * use the following command in gnuplot to visualize 3d data:
 * splot 'data_file.dat' u 1:2:3 
 * use you mouse to rotate the image
 */

void init_gaussian(complex double *data,double meanx,double meany,double sigma,int N)/*{{{*/
{
    double sum=0.;
    for(int i=0,ii=0;i<N;i++) {
        for(int j=0;j<N;j++,ii++) {
            double dx=(i-meanx)/sigma;
            double dy=(j-meany)/sigma;
            data[ii]=exp(-0.5*(dx*dx+dy*dy));
            sum+=data[ii];
        }
    }
    double norm=1./sum;
    for(int i=0;i<N*N;i++) data[i]*=norm;
}/*}}}*/

void write_complex(const complex double *data,int N,const char *file)/*{{{*/
{
    FILE *F=fopen(file,"w");
    if(!F) err(1,"Could not create the file %s",file);
    for(int i=0,ii=0;i<N;i++)  {
        for(int j=0;j<N;j++,ii++) {
            fprintf(F,"%d %d %g %g\n",i,j,creal(data[ii]),cimag(data[ii]));
        }
        fprintf(F,"\n"); /* gnuplot will know that a line is complete
                            when reading this extra newline */
    }
    fclose(F);
}/*}}}*/

void write_real(const double *data,int N,const char *file)/*{{{*/
{
    FILE *F=fopen(file,"w");
    if(!F) err(1,"Could not create the file %s",file);
    for(int i=0,ii=0;i<N;i++)  {
        for(int j=0;j<N;j++,ii++) {
            fprintf(F,"%d %d %g\n",i,j,data[ii]);
        }
        fprintf(F,"\n"); /* gnuplot will know that a line is complete
                            when reading this extra newline */
    }
    fclose(F);
}/*}}}*/

void init_khat(double *khats,int N)/*{{{*/
{
    double norm=2*M_PI/N;
    double khat1[N];
    for(int k=0;k<N;k++) khat1[k]=2-2*cos(k*norm);
    /* take some time to understand why this works */
    for(int kx=0,k=0;kx<N;kx++)
        for(int ky=0;ky<N;ky++,k++) {
            khats[k]=khat1[kx]+khat1[ky];
        }
}/*}}}*/

void laplace_stencil(complex double *phiout,const complex double *phiin,int N)
{
    /* implement this stencil with periodic boundary conditions */
}



int main(int argc,char **argv)/*{{{*/
{
    int N=128;
    int N2=N*N;
    complex double * phi=fftw_alloc_complex(N2);
    complex double * phi_laplace=fftw_alloc_complex(N2);
    double * khatsqr=fftw_alloc_real(N2);
    init_gaussian(phi,30.,45,5,N);
    init_khat(khatsqr,N);
    write_real(khatsqr,N,"khatsqr.dat");
    write_complex(phi,N,"gaussian.dat");
    laplace_stencil(phi_laplace,phi,N);
    write_complex(phi_laplace,N,"gaussian_laplace.dat");
    fftw_plan p;/* initialize a 2d plan for with sign +1 */
    fftw_plan pinv; /* initialize a 2d plan for with sign -1 */
    double pinv_norm=1./N2;
    fftw_execute(p);
    write_complex(phi,N,"gaussian_fft.dat");
    for(int k=0;k<N2;k++) phi[k]*=-khatsqr[k];
    fftw_execute(pinv);
    for(int i=0;i<N2;i++) phi[i]*=pinv_norm;
    write_complex(phi,N,"gaussian_invfft.dat");
    fftw_free(phi);
    fftw_free(khatsqr);
    fftw_free(phi_laplace);
}/*}}}*/
