#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>
#include <err.h>
#include <getopt.h>

#include "rfft.h"

void help()
{
    puts("test_fftd tests the fast fourier routine");
    puts("Use these options:");
    puts(" -N <size_of_the_array>");
}

void init_gaussian(double *data,double mean,double sigma,int N)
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
}

void write_real(const double *data,int N,const char *file)/*{{{*/
{
    FILE *F=fopen(file,"w");
    if(!F) err(1,"Could not create the file %s",file);
    for(int i=0;i<N;i++) {
        fprintf(F,"%d %g\n",i,data[i]);
    }
    fclose(F);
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

void naive_real(complex double *cdata,double *data,int N)
{
    complex double ctmp[N];
    for(int i=0;i<N;i++) {
        ctmp[i]=data[i];
    }
    rfftN(ctmp,N,1);
    for(int i=0;i<=N/2;i++) {
        cdata[i]=ctmp[i];
    }
}

int main(int argc,char ** argv)
{
    int o;
    int N=0; /* size of the array */
    while((o=getopt(argc,argv,"N:h"))!=-1) switch(o) {
        case 'N': N=atoi(optarg); break;
        case 'h': help(); exit(0); 
    }
    /* validation */
    if(N<1) errx(1,"Invalid array size: %d",N);
    double *data=malloc(sizeof(data[0])*N);
    complex double *cdata=malloc(sizeof(cdata[0])*(N/2+1));
    if(!data) errx(1,"Allocation failure");
    init_gaussian(data,10.,10,N);
    write_real(data,N,"gaussian.dat");
    naive_real(cdata,data,N);
    //rfft_real(cdata,data,N);
    write_complex(cdata,N/2+1,"gaussian_fft-naive.dat");
    free(data);
    free(cdata);
}
