#include <stdio.h>
#include <stdlib.h>
#include <complex.h> //include complex BEFORE fftw3! (they both define their complex types, they can have conflicts)
#include <math.h>
#include <err.h>
#include <string.h>
#include <getopt.h>
#include <fftw3.h>
#include <time.h>

//compile instruction
//gcc --std=c99 -O2 test_fftw3_final -o test_fftw3 -lfftw3 -lm

void help()
{
	//this function is called in the getopt lines (see the beginning of the main)
	//when the user run ./test_fftw3 -h
	//then the following lines are printed on screen
    puts("test_fftd tests the fast fourier routine");
    puts("Use these options:");
    puts(" -N <size_of_the_array>");
}

void init_periodic_gaussian(double *data,double mean,double sigma,int N)
{
	//for each data point we sum three different gaussian functions, that are shifted with respect to
	//each other in N
	//this way we obtain a periodic signal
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
	//function that take a vector of double (so, real numbers) and prints it to file
    FILE *F=fopen(file,"w");
    if(!F) err(1,"Could not create the file %s",file);
    for(int i=0;i<N;i++) {
        fprintf(F,"%d %g\n",i,data[i]);
    }
    fclose(F);
}/*}}}*/

void write_complex(const complex double *data,int N,const char *file)/*{{{*/
{
	//function that take a vector of complex numbers and prints it to file
    FILE *F=fopen(file,"w");
    if(!F) err(1,"Could not create the file %s",file);
    for(int i=0;i<N;i++) {
        fprintf(F,"%d %g %g\n",i,creal(data[i]),cimag(data[i]));
    }
    fclose(F);
}/*}}}*/

int main(int argc,char ** argv)
{
    //read the input option from command line
    //thanks to the following lines we can execute
    // ./test_fftw3 -N SIZE 
    // or ./test_fftw3 -h (it outputs the help)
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
    //write the input: in this case, a sum of gaussian curves, built to be periodic
    init_periodic_gaussian(data,10.,10,N);
    write_real(data,N,"gaussian.dat");
    
    //we now want to perform the fft on the signal produced by init_periodic_gaussian
    //we first use the dft_1d function of fftw3. It requires a complex input and it gives a complex output
    // (https://www.fftw.org/fftw3_doc/Complex-One_002dDimensional-DFTs.html)
    fftw_plan p; //create a plan
    fftw_complex * out_fftw = (fftw_complex*) fftw_malloc(sizeof(fftw_complex)*N); //create fftw output
    fftw_complex * in_fftw = (fftw_complex*) fftw_malloc(sizeof(fftw_complex)*N); //create fftw input
    //we copy our input (real numbers) in the complex vector
    for (int i=0;i<N;i++){
	    in_fftw[i]=data[i]+I*0;
    }
    //I want to measure the execution time of the fft, so I start the clock now
    clock_t start = clock();
    p = fftw_plan_dft_1d(N, in_fftw, out_fftw, FFTW_FORWARD, FFTW_ESTIMATE); //define the plan
    //https://www.fftw.org/fftw3_doc/Using-Plans.html
    //play with the options: FFTW_FORWARD vs FFTW_BACKWARD 
    // that correspond to different sign in the fft:
    //https://www.fftw.org/fftw3_doc/The-1d-Discrete-Fourier-Transform-_0028DFT_0029.html
    // 			     FFTW_ESTIMATE vs FFTW_MEASURE
    // they are related to the optimisation of the fft. FFTW_MEASURE may take some more time (especially for inputs of bigger sizes)
    fftw_execute(p); //this is the instruction that actually computes the fft
    clock_t end = clock(); //stop the clock
    float seconds = (float)(end - start)/ CLOCKS_PER_SEC; //measure the time to execute the fft
    printf("execution time for the fft: %f seconds\n",seconds);
    write_complex(out_fftw,N,"gaussian_fftw-c2c.dat");
    //is input still the same? 
    write_complex(in_fftw,N,"input_after_execute.dat");
    //in this example, it should be. But according to the options, it can be rewritten
    //(the Documentation says that explicitly for c2r transforms, for example), so it is a good idea to check

    //invert the transform
    //a check: we produce in -> out with FFTW_FORWARD option. then we apply again a fft on out, with FFTW_BACKWARD option
    fftw_complex * in2_fftw = (fftw_complex*) fftw_malloc(sizeof(fftw_complex)*N); 
    fftw_plan p_inv;
    p_inv=fftw_plan_dft_1d(N,out_fftw,in2_fftw,FFTW_BACKWARD,FFTW_ESTIMATE);
    fftw_execute(p_inv);
    write_complex(in2_fftw,N,"double_transf.dat");
    //in2_fftw is not exactly in_fftw, because the normalisation is missing. fftw3 routines do not include it.
    // but if we do in2_fftw/N, we obtain in_fftw again\

    //second option: since we have a real input, we use the fftw3 routine that is optimised for a real input
    //https://www.fftw.org/fftw3_doc/One_002dDimensional-DFTs-of-Real-Data.html
    fftw_complex * out_r2c_fftw = (fftw_complex*) fftw_malloc(sizeof(fftw_complex)*N); 
    fftw_plan p_r2c=fftw_plan_dft_r2c_1d(N,NULL,NULL,FFTW_ESTIMATE); //init plan
    fftw_execute_dft_r2c(p_r2c,data,out_r2c_fftw); //execute the fft
    write_complex(out_r2c_fftw,N,"gaussian_fftw-r2c.dat");
    //free the variables
    //it is c, so we need to take care of the memory. we allocated memory, we need to free it at the end
    fftw_free(in_fftw);
    fftw_free(out_fftw);
    fftw_free(in2_fftw);
    fftw_free(out_r2c_fftw);
    fftw_destroy_plan(p);
    fftw_destroy_plan(p_inv);
    fftw_destroy_plan(p_r2c);
    
    free(data);
    free(cdata);
}
