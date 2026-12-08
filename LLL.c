#include <stdio.h>
#include <string.h>
#include <math.h>
/* LLL (Lenstra-Lenstra-Lovasz) implementation including Gram-Schmidt Orthogonalization. Performs lattice basis reduction on
   a given basis B = {b1,b2,...,bm} in Z^n which is part of the lattice B and a number delta(1/4,1] in R.
   It is assumed that the lattice basis B is linear independent and the reduction is done on the rows of B.*/




// Product of vector with a number summed with another vector.
void scale_vec_add(int n, double num, double *B,double *temp,double *arr_to_add){
    double sum = 0.0;
    for (int i=0 ; i<n;i++){
	temp[i] = B[i]*num + arr_to_add[i];
    }
}

// Product of vector with a number.
void scale_vec(int n, double num, double *B,double *temp){
    double sum = 0.0;
    for (int i=0 ; i<n;i++){
	temp[i] = B[i]*num;
    }
}

// Product of two vectors.
double dot(int n,double *A,double *B){
    double sum = 0.0;
    for (int i=0; i<n; i++){
	sum += A[i]*B[i];
    }
    return sum;
}

// Gram-Schmidt Orthogonalization. Given a basis B = {b1,b2,...,bm} it returns an orthogonal basis B' and the Gram-Schmidt matrix Mij. 
void GSO(int n, int m,double **B,double b_star[n][m],double **M){
    /*Inside gso basis B is read only every change is happening in b_star.
     We only change our basis in swap step inside lll function.*/

    for (int i = 0; i<n; i++){
	for (int j = 0; j<n; j++){
	    if (i==j){
		M[i][j] = 1.0;
	    }else{
		M[i][j] = 0;
	    }
	}
    }
    double prod;
    double t1[m],t3[m],temp[m];
    memset(temp, 0, m*sizeof(double));
    double A[n][m];
    for (int i=0; i<n; i++){
	for (int j=0; j<m; j++){
	    A[i][j] = B[i][j];
	}
    }
    for (int i = 0; i<n; i++){
	memcpy(t1,A[i],m*sizeof(double));
        memcpy(t3,t1,m*sizeof(double));
	//Calculates mij = t1*b_star/norm(b_star)^2, checking for division by zero.
	for (int j = i-1;j > -1;j--){
	    if (dot(m,b_star[j],b_star[j])==0.0){
		M[i][j] = 0.0;
	    }
	    else{
		M[i][j] = dot(m,t1,b_star[j])/dot(m,b_star[j],b_star[j]); 
	    }
	    // projection of b_star to t1. mij*b_star and then we substract that value from t3.
	    scale_vec(m,M[i][j],b_star[j],temp);
	    for (int k=0; k<m; k++){
		t3[k] = t3[k] - temp[k];
	    }
	}
	memcpy(b_star[i],t3,m*sizeof(double));
    }
}
void lll(double delta,int n,int m,double **B,double **M){
    double lhs,rhs;
    double b_star[n][m],c[n][n];
    //initialization
    GSO(n,m,B,b_star,M);
    
    double temp[m],temp1[m];
    memset(temp, 0, m*sizeof(double));
    for (int i=0; i<n; i++){
	for (int j=0; j<n; j++){
	    c[i][j] = 0;
	}
    }
    int i=1;
    // Size Reduction Step:
    while (i<n){
	for (int j=i-1; j>-1; j--){
	    c[i][j] = floor(M[i][j] + 0.5); //⌊x⌉ = ⌊x + 0.5⌋
	    scale_vec(m,c[i][j],B[j],temp);
	    for (int k=0; k<m; k++){
		B[i][k] = B[i][k] - temp[k];
	    }
	    // Here we call GSO to update B and M. 
	    GSO(n,m,B,b_star,M); 
    }
	//Swap step:
	lhs = dot(m,b_star[i-1],b_star[i-1]);
	scale_vec_add(m,M[i][i-1],b_star[i-1],temp1,b_star[i]);
	rhs = dot(m,temp1,temp1);
	//Lovasz condition.
	if (delta*lhs > rhs){
	    for (int j = 0; j<m; j++){
		double tmp = B[i-1][j];
		B[i-1][j] = B[i][j];
		B[i][j] = tmp;
	    }
	    //max(1,i-1)
	    i = (i-1 > 1) ? (i-1) : 1;
	    //Again we update.
	    GSO(n,m,B,b_star,M);
	}
	else{
	    i++;
	}
    }
}
