#include <complex.h>
#include <math.h>
#include <fftw3.h>
#include <err.h>
/* complex.h must be put before fftw3.h to correctly define fftw_complex */

void init_gaussian(complex double *data,double mean,double sigma,int N)/*{{{*/
{
    double sum=0.;
    for(int i=0;i<N;i++) {
        double a=exp(-pow((i-mean)/sigma,2)*0.5);
        /* make it approximately periodic */
        double b=exp(-pow((i-N-mean)/sigma,2)*0.5);
        double c=exp(-pow((i+N-mean)/sigma,2)*0.5);
        data[i]=a+b+c;
        sum+=data[i];
    }
    double norm=1./sum;
    for(int i=0;i<N;i++) data[i]*=norm;
}/*}}}*/

void write_complex(const complex double *data,int N,const char *file)/*{{{*/
{
    FILE *F=fopen(file,"w");
    if(!F) err(1,"Could not create the file %s",file);
    for(int i=0;i<N;i++) {
        fprintf(F,"%d %g %g\n",i,creal(data[i]),cimag(data[i]));
    }
    fclose(F);
}/*}}}*/

void write_real(const double *data,int N,const char *file)/*{{{*/
{
    FILE *F=fopen(file,"w");
    if(!F) err(1,"Could not create the file %s",file);
    for(int i=0;i<N;i++) {
        fprintf(F,"%d %g\n",i,data[i]);
    }
    fclose(F);
}/*}}}*/


void init_khat(double *khatsqr,int N)/*{{{*/
{
    double norm=2*M_PI/N;
    for(int k=0;k<N;k++) {
        khatsqr[k]=2-2*cos(k*norm);
    }
}/*}}}*/

void laplace_stencil(complex double *phiout,const complex double *phiin,int N)/*{{{*/
{
    for(int i=1;i<N-1;i++) {
        phiout[i]=phiin[i+1]+phiin[i-1]-2*phiin[i];
    }
    phiout[0]=phiin[1]+phiin[N-1]-2*phiin[0];
    phiout[N-1]=phiin[N-2]+phiin[0]-2*phiin[N-1];
}/*}}}*/

int main(int argc,char **argv)/*{{{*/
{
    int N=1024;
    int V=N; /* would be N*N in 2D */
    complex double * phi=fftw_alloc_complex(V);
    complex double * laplace_phi=fftw_alloc_complex(V);
    double * khatsqr=fftw_alloc_real(V);
    init_gaussian(phi,100.,10,N);
    init_khat(khatsqr,N);
    write_real(khatsqr,N,"khatsqr.dat");
    write_complex(phi,N,"gaussian.dat");
    laplace_stencil(laplace_phi,phi,N);
    write_complex(laplace_phi,N,"gaussian_laplace.dat");
    fftw_plan p=fftw_plan_dft_1d(N,phi,phi,1,FFTW_ESTIMATE);
    fftw_plan pinv=fftw_plan_dft_1d(N,phi,phi,-1,FFTW_ESTIMATE);
    double pinv_norm=1./V;
    fftw_execute(p);
    write_complex(phi,N,"gaussian_fft.dat");
    for(int k=0;k<N;k++) phi[k]*=-khatsqr[k];
    fftw_execute(pinv);
    for(int i=0;i<N;i++) phi[i]*=pinv_norm;
    write_complex(phi,N,"gaussian_back.dat");
    fftw_free(phi);
    fftw_free(khatsqr);
    fftw_free(laplace_phi);
}/*}}}*/
