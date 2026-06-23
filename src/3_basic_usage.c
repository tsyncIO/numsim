#include<fftw3.h>
//compile as follows:  gcc basic_usage.c -lfftw3 -o EXAMPLE
//in case of problems: it may be possible that you have to say explicitly the path where fftw3 is saved
//you can do that with the following command
//gcc basic_usage.c  -I$HOME/.local/include  -L$HOME/.local/lib  -lfftw3  -lm -o EXAMPLE

int main(void)
{
 int N;
 //declare input and output
 fftw_complex *in, *out;
 in = (fftw_complex*) fftw_malloc(sizeof(fftw_complex)*N);
 out = (fftw_complex*) fftw_malloc(sizeof(fftw_complex)*N);
 //create a plan
 fftw_plan my_plan;
 my_plan = fftw_plan_dft_1d(N, in, out, FFTW_FORWARD, FFTW_ESTIMATE);
 //do the fft
 fftw_execute(my_plan);
 //cleaning part: clean the plan and the fftw arrays
 fftw_destroy_plan(my_plan);
 fftw_free(in);
 fftw_free(out);
 return 0;
}
