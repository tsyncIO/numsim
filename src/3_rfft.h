#ifndef RFFT_H
#define RFFT_H

#include <complex.h>

void rfftN(complex double *data,int N,int stride);
void rfft_real(complex double *out,const double *in, int N);

#endif
