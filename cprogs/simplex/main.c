
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "mvmalloc.c"
#include "mvmalloc.h"
#include "matarith.c" 
#include "matarith.h"
#include "comp_nums.c"
#include "comp_nums.h"

int main (int argc, const char * argv[]) 
{
 	
int itctr=0, optimal=0, cur_col_no, ctr, dp, i, j, m, n, J;

double **a;          /* constraint matrix a  */
double **a_trans;    /* the transpose of a */
double *b;           /* requirement vector b */
double *c;           /* objective function vector c */
int *basic_indices;  /* list of basic indices */
int *non_basic_ind;  /* list of nonbasic indices */
double *cTB;         /* basic obj fn vector */
double **Binv;		 /* the inverse of the basis matrix */
double *xB;			 /* basic feasible soln */
double *tmp;		 /* temporary vector */
double *cur_column;   /* a vector for a nonbasic column of a */
double red_cost=0.0;  /* reduced cost of a particular variable */
double *u;			  /* u = -d_B */
double *theta;        /* vector of theta ratios */
double tf;			  /* temporary float */
double z;			  /* objective function value */

FILE *fpa, *fpb, *fpc;

m = atoi(argv[1]);
n = atoi(argv[2]);

/* allocate memory for the various vectors & matrices used in main*/

a = matalloc(m, n+m);
a_trans = matalloc(n+m, m);
b = vecalloc(m); 
c = vecalloc(n+m);

basic_indices = intvecal(m);
non_basic_ind = intvecal(n);

cTB = vecalloc(m);
Binv = matalloc(m,m);
xB = vecalloc(m);
tmp = vecalloc(n);
cur_column = vecalloc(m);
u = vecalloc(m);
theta = vecalloc(m);

/*
printf("b is a pointer to a double.  Here is b : %d \n", b);
printf("Here is what b points to: %lf \n", *b);
for (i=0 ; i < m ; i++){
	printf("&b[%d]= %d\n", i, &b[i]);
}
*/

if (argc != 6){
	printf("Usage: simplex num_rows num_cols  constr_mat req_vec cost_vec");
	exit(1);
	}

if ( !(fpa=fopen(argv[3],"r"))){
	printf("Could not open file %s\n",argv[3]);
	exit(1);
	}

if ( !(fpb=fopen(argv[4],"r"))){
	printf("Could not open file %s\n",argv[4]);
	exit(1);
	}
	
if ( !(fpc=fopen(argv[5],"r"))){
	printf("Could not open file %s\n",argv[5]);
	exit(1);
	}

/* read in the constraint matrix a */

for ( i=0 ; i < m ; i++ ) {
		for( j=0 ; j < n ; j++ ) {
		/*printf("a[%d][%d]= ",i,j);*/
		fscanf(fpa,"%lf", &a[i][j]);
	}
}

/* read in requirement vector b */
for ( i=0 ; i< m ; i++ ){
	/*printf("b[%d]= ",i);*/
	fscanf(fpb,"%lf", &b[i]);	
}


/* read in objective function vector c */
for ( i=0 ; i< n ; i++ ){
	/*printf("c[%d]= ",i);*/
	fscanf(fpc,"%lf", &c[i]);
}


/* produce the identity matrix in columns n+1, n+2, ... , n+m */

for ( i = 0 ; i < m ; i++){
	a[i][n+i] = 1.0;
}

printf("====================================================\n");
printf("This program uses the revised simplex method\n");
printf("to find an optimal solution x of the linear programming problem\n\n");
printf("max [ c | 0 ] x s/t [ A | I ] x = b, x >=0, where \n\n");

printf("Constraint matrix [ A | I ] is given by:\n");
for ( i=0 ; i < m ; i++){
	for( j=0 ; j < n+m ; j++){
		printf("%lf  ",  a[i][j] );
	}
	printf("\n");
} 

printf("\n\n");
/*
a_trans = transpose(a,m,n+m);
*/

/*
printf("Here are the entries of the matrix a_transpose :\n");
for ( i=0 ; i < m+n ; i++){
	for( j=0 ; j < m ; j++){
		printf("%lf  ",  a_trans[i][j] );
	}
	printf("\n");
} 
*/


printf("The requirement vector b is given by: \n");
for ( i=0 ; i < m ; i++ ){
	printf("%lf  ", b[i]);		
}
printf("\n\n");


printf("And the full objective function vector c: \n");
for ( i=0 ; i < m+n ; i++ ){
	printf("%lf  ", c[i]);		
}
printf("\n\n");
	
/* Initial basis is the identity columns on the right 'half' of a */

for( i=0 ; i < m ; i++ ){	
	basic_indices[i] = i+n;
}

for( i=0 ; i < n ; i++){
		non_basic_ind[i] = i;
	}


/* Initialize the basis matrix as the m x m identity matrix */
for( i=0 ; i< m ; i++ ){
	Binv[i][i] = 1.0;
}

/* The rest of this will be iterated 
until the optimality condtion is achieved */

while( !optimal )
{
	itctr++;

	printf("-------------------------------------------\n");
	printf("Iteration no. %d\n\n", itctr);

	printf("current B inverse :\n");
	for( i=0 ; i< m ; i++ ){
		for( j=0 ; j< m ; j++){
			printf("%f ",Binv[i][j]);
		}
		printf("\n");
	}

	printf("\n");


	printf("List of basic column indices :   ");
	for( i=0 ; i < m ; i++){
		printf("%d ", basic_indices[i]);
	}

	printf("\n");

	
	printf("List of nonbasic column indices: ");
	for( i=0 ; i < n ; i++){
		printf("%d ", non_basic_ind[i]);
	}

	printf("\n");

	/*  current basic feasible solution */
	xB = multsmcv(Binv,b,m);


	printf("current basic feasible solution xB :  ");
	for ( i=0 ; i < m ; i++){
		printf("%lf ", xB[i]);
	}
	printf("\n");

	/* Form the basic cost vector cTB */
	for ( j=0 ; j < m ; j++){
		cTB[j] = c[ basic_indices[j] ];
	}

	printf("current basic cost vector  : \n");
	for( j=0 ; j < m ; j++){
		printf("cTB[%d] = %lf\n", j, cTB[j]);
	}
	printf("\n");
	
	z = dotprod(cTB, xB, m); /* current objective fn value */
	printf("current objective function value: %lf\n\n",z);
	
	/* Calculate the reduce costs;
	   exit when a negative reduce cost is found;
	   if none are negative, optimality has been achieved */
	
	tmp = multrvsm( cTB, Binv, m );
	
	red_cost = 0; /* initialize red_cost */
	ctr=0;        /* initialize couter */
	
    while( (red_cost >= 0) && (ctr < n) ){
		cur_col_no = non_basic_ind[ctr];
		for ( i=0 ; i<m; i++){
			cur_column[i] = a[i][cur_col_no];
		}
		red_cost = dotprod(tmp, cur_column, m) - c[cur_col_no];
		printf("Reduced cost of variable x[%d] is %lf\n", cur_col_no, red_cost);
		ctr++;
		
	}
	/* If the previous while loop exited only after finding
	all reduced costs were negative, then the optimality
	condition was achieved and the large while loop will 
	be exited; otherwise the loop exited by finding  a 
	nonbasic variable with negative reduce cost, and thus
	eligible to become basic.  In this case cur_col_no
	contains the index of the variable which will become
	basic.
	*/
	printf("ctr : %d\n",ctr);
	if( ctr >= n){
		optimal = 1;
	} 
	else {
		/* calculate u = Binv * cur_column; */
		u = multsmcv(Binv, cur_column, m);
		printf("u vector:     ");
		for (i=0 ; i < m ; i++){
			printf("%lf ", u[i]);
		}
		printf("\n");
		/* calculate theta ratios; */
		for (i=0 ; i < m ; i++){
			theta[i] = xB[i]/u[i];
		}
		printf("theta ratios: ");
		for (i=0 ; i < m ; i++){
			printf("%f ",theta[i]);
		}
		printf("\n");
		/* In order to guard against an unwanted zero creeping
		into the theta ratios list, we will go through and
		manually exclude any theta values which arise from
		a basic variable at zero divided by a negative 
		component of u */
		for( i=0 ; i<m ; i++){
			if( u[i]<0 ){
				theta[i]=-10000;
			}
		}
		
		/* determine departing variable */
		dp=0;  /* "departing position" */
			   /* loops theta vector to determine position of
				  least element; in the case of a tie, the
				  least element of least index is chosen in
				  accordance with Bland's rule */
		if( theta[0]<0 ){
			theta[0] = 100000000;
			/* Ensure that we don't pick a negative value */
		}		  
		tf= theta[0];
		for (i=1 ; i < m ; i++){
			if( theta[i]>=-0.0000001 && 
			   (theta[i] < tf || 
			       theta[i]==tf && basic_indices[i]< basic_indices[dp]) ){
				tf = theta[i];  /* smaller positive theta value found */
				dp = i;			/* dp now points to index i */
			}
		}
		printf("Departing variable : x[%d]\n", basic_indices[dp] );
		printf("Entering variable  : x[%d]\n", cur_col_no);
		printf("\n");
		
		/* update lists of basic & nonbasic variables */ 
		non_basic_ind[ctr-1]=basic_indices[dp];
		qsort(non_basic_ind, n, sizeof(int), (void *)comp_nums);
		basic_indices[dp]=cur_col_no;
		
		/* update Binv : */
		for (j=0 ; j < m ; j++){
			Binv[dp][j] = Binv[dp][j]/u[dp];
		}
		for (i=0 ; i< dp ; i++){
			for(j=0 ; j< m ; j++){
				Binv[i][j] = Binv[i][j] - u[i]*Binv[dp][j];
			}
		}
		for (i=dp+1 ; i< m ; i++){
			for(j=0 ; j< m ; j++){
				Binv[i][j] = Binv[i][j] - u[i]*Binv[dp][j];
			}
		}
		
		/* update xB */
		xB = multsmcv(Binv,b,m);
		
		/* update cTB */
		cTB[ dp ] = c[ basic_indices[dp] ];
	}
	
	
}

return(0);			
}
