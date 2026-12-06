/*
 *  matarith.c
 *
 */


double dotprod( double *v, double *w, int n)
{
	double t=0.0;
	int i;
	for ( i=0; i < n ; i++ ){
		t += v[i] * w[i];
	}
	return(t);
}

/* multiples an m-dim row vector cTB by an m x m matrix
Binv
*/

/* multiply a row m-vector by an m x m matrix */
double *multrvsm(double *cTB, double **Binv, int m)
{
	int i,j;
	double *jth_col, *v;
	
	v = vecalloc(m);
	jth_col = vecalloc(m);
	
	for ( j=0; j < m ; j++){
		for ( i=0; i < m ; i++ ){
			jth_col[i] = Binv[i][j];
		}
		v[j] = dotprod( cTB,  jth_col, m);
	}
    return(v);
}

/* multiply an m x m matrix by a column m-vector */
double *multsmcv(double **Binv, double *b, int m)
{
	int i,j;
	double *ith_row, *v;
	
	v = vecalloc(m);
	ith_row = vecalloc(m);
	
	for( i=0; i < m ; i++){
		for( j=0 ; j < m ; j++){
			ith_row[j] = Binv[i][j];
		}
		v[i] = dotprod( ith_row, b, m);
	}
	return(v);
}


double **transpose( double **m, int num_rows, int num_cols )
{
	double **m_trans;
	int i,j;
	
	m_trans = matalloc( num_cols, num_rows );
	
	for( i=0 ; i < num_rows ; i++){
		for( j=0 ; j < num_cols ; j++ ){
			m_trans[j][i] = m[i][j];
		}
	}
	return(m_trans);
}



