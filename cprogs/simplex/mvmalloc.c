/*
 *  mvmalloc.c
 *
 *  Adapted from "Numerical Computation Using C" by Robert Glassey
 *
 *  Dynamically allocates memory for vectors and matrices
 *
 */

#include <stdlib.h>
#include <stdio.h>
#include <math.h>

int *intvecal(int high)
{
	int *x;

	x=(int *)calloc((unsigned)(high+1),sizeof(int));
	if (x==NULL){
		fprintf(stderr,"unable to allocate memory");
		exit(1);
	}
return(x);
}


double *vecalloc(int high)
{
	double *x;

	x=(double *)calloc((unsigned)(high+1),sizeof(double));
	if (x==NULL){
		fprintf(stderr,"unable to allocate memory");
		exit(1);
	}
	return(x);
}


double **matalloc(int rowhigh, int colhigh)
{
	int k;
	double **x;

	x=(double **) calloc((unsigned) (rowhigh+1),sizeof(double *));
	if (x==NULL){
		fprintf(stderr,"unable to allocate memory");
		exit(1);
	}

	for(k=0; k<=rowhigh; k++) {
		x[k] = (double *) calloc((unsigned) (colhigh+1), sizeof(double));

		if(x[k]==NULL){
			fprintf(stderr,"unable to allocate memory");
			exit(1);
		}
	}
	return x;
}
