
#include <stdio.h>
#include <stdlib.h>
#include <math.h>



int main() 

{


int N = 16;

for(int n=0;n<N;n++)
{

double x = cos(2*M_PI*3*n/N);

printf("%8d %8.4f\n",n, x);

}




	return 0;

}
