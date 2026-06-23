#include <math.h>
#include <string.h>
#include <complex.h>
#include <err.h>

void rfft2(complex double *data,int stride)/*{{{*/
{
    complex double in0=data[0];
    complex double in1=data[stride];
    data[0]=in0+in1;
    data[stride]=in0-in1;
}/*}}}*/

void rfft4(complex double *data,int stride)/*{{{*/
{
    rfft2(data,2*stride);
    rfft2(data+stride,2*stride);
    complex double in0=data[0];
    complex double in1=data[stride];
    complex double in2=data[2*stride];
    complex double in3=data[3*stride]*I;
    data[0]=in0+in1;
    data[stride]=in2+in3;
    data[2*stride]=in0-in1;
    data[3*stride]=in2-in3;
}/*}}}*/

void rfft8(complex double *data,int stride)/*{{{*/
{
    static complex double omega=0.70710678118654752440+I*.70710678118654752440;
    static complex double Iomega=-0.70710678118654752440+I*.70710678118654752440;
    rfft4(data,2*stride);
    rfft4(data+stride,2*stride);
    complex double in0=data[0];
    complex double in1=data[stride];
    complex double in2=data[2*stride];
    complex double in3=data[3*stride]*omega;
    complex double in4=data[4*stride];
    complex double in5=data[5*stride]*I;
    complex double in6=data[6*stride];
    complex double in7=data[7*stride]*Iomega;
    data[0]=in0+in1;
    data[stride]=in2+in3;
    data[2*stride]=in4+in5;
    data[3*stride]=in6+in7;
    data[4*stride]=in0-in1;
    data[5*stride]=in2-in3;
    data[6*stride]=in4-in5;
    data[7*stride]=in6-in7;
}/*}}}*/

void rfftN(complex double *data,int N,int stride)/*{{{*/
{
    switch(N) {
        case 8: rfft8(data,stride); return;
        case 4: rfft4(data,stride); return;
        case 2: rfft2(data,stride); return;
        case 1: return;
    }
    if(N&1) errx(1,"Invalid size %d for %s",N,__func__);
    int Nhalf=N/2;
    rfftN(data,Nhalf,2*stride);
    rfftN(data+stride,Nhalf,2*stride);
    double phi=6.28318530717958647688/N;
    double omegar=cos(phi);
    double omegai=sin(phi);
    complex double omega=omegar+I*omegai;
    complex double omegapower=1.;
    complex double input[N]; /* tmp data */
    for(int i=0;i<N;i++) input[i]=data[i*stride];
    for(int i=0,j=0;i<N;i+=2,j++) {
        complex double in0=input[i];
        complex double in1=input[i+1]*omegapower;
        data[j*stride]=in0+in1;
        data[(j+Nhalf)*stride]=in0-in1;
        omegapower*=omega;
    }
}/*}}}*/

void rfft_real(complex double *out,const double *in, int N)/*{{{*/
{
    int n=N/2; /* out must be n+1 long */
    memcpy(out,in,sizeof(in[0])*N);
    rfftN(out,n,1);
    double phi=6.28318530717958647688/N;
    double omegar=cos(phi);
    double omegai=sin(phi);
    complex double omega=omegar+I*omegai;
    complex double omegap=0.5*I;
    complex double h0tilde=out[0];
    int nhalf=n/2;
    for(int j=1;j<nhalf;j++) {
        omegap*=omega;
        int i=n-j;
        complex double a=out[j]*(0.5-omegap)+conj(out[i])*(0.5+omegap); //eq. (63)
        complex double b=out[j]*(0.5+omegap)+conj(out[i])*(0.5-omegap); 
        out[j]=a;
        out[i]=conj(b);
    }
    /* j=N/4=n/2 is not touched, it will be automatically correct */
    out[0]=creal(h0tilde)+cimag(h0tilde);
    out[n]=creal(h0tilde)-cimag(h0tilde);
}/*}}}*/


