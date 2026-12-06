/*
 *  matarith.h
 *
 *  Created by Andrew Sills on 4/2/05.
 *
 */


double dotprod( double *v, double *w, int n);

double **transpose( double **a, int num_rows, int num_cols);

double *multrvsm(double *cTB, double **Binv, int m);

double *multsmcv(double **Binv, double *b, int m);
