#include <stdio.h>
#include <string.h>
#include <math.h>
void scale_vec_add(int n, double num, double B[],double temp[],double arr_to_add[]){
    double sum = 0.0;
    for (int i=0 ; i<n;i++){
	temp[i] = B[i]*num + arr_to_add[i];
    }
}

void scale_vec(int n, double num, double B[],double temp[]){
    double sum = 0.0;
    for (int i=0 ; i<n;i++){
	temp[i] = B[i]*num;
    }
}
double dot(int n,double A[],double B[]){
    double sum = 0.0;
    for (int i=0; i<n; i++){
	sum += A[i]*B[i];
    }
    return sum;
}
void GSO(int n, int m,double B[n][m],double b_star[n][m],double M[n][n]){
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
    memset(temp, 0, m*sizeof(temp));
    double A[n][m];
    for (int i=0; i<n; i++){
	for (int j=0; j<m; j++){
	    A[i][j] = B[i][j];
	}
    }
    double R[n][m];
    memset(R, 0, sizeof(R));
    memcpy(R[0],A[0],m*sizeof(double));
    for (int i = 0; i<n; i++){
	memcpy(t1,A[i],m*sizeof(double));
        memcpy(t3,t1,m*sizeof(double));
	for (int j = i-1;j > -1;j--){
	    M[i][j] = dot(m,t1,R[j])/dot(m,R[j],R[j]);
	    scale_vec(m,M[i][j],R[j],temp);
	    for (int k=0; k<m; k++){
		t3[k] = t3[k] - temp[k];
	    }
	}
	memcpy(R[i],t3,m*sizeof(double));
    }
    for (int i=0; i<n; i++){
	for (int j=0; j<m; j++){
	    b_star[i][j] = R[i][j];
	}
    }
}
void lll(double delta,int n,int m,double B[n][m],double M[n][m]){
    double lhs,rhs;
    double b_star[n][m],c[n][m];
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
	    c[i][j] = floor(M[i][j] + 0.5);
	    scale_vec(m,c[i][j],B[j],temp);
	    for (int k=0; k<m; k++){
		B[i][k] = B[i][k] - temp[k];
	    }
	    GSO(n,m,B,b_star,M);
    }
	//Swap step:
	lhs = dot(m,b_star[i-1],b_star[i-1]);
	scale_vec_add(m,M[i][i-1],b_star[i-1],temp1,b_star[i]);
	rhs = dot(m,temp1,temp1);
	if (delta*lhs > rhs){
	    for (int j = 0; j<m; j++){
		double tmp = B[i-1][j];
		B[i-1][j] = B[i][j];
		B[i][j] = tmp;
	    }
	    i = (i-1 > 1) ? (i-1) : 1;
	    GSO(n,m,B,b_star,M);
	}
	else{
	    i++;
	}
    }
}

int main(){
    int n,N;
    printf("Input n for Z^n space: \n");
    scanf("%d",&N);
    printf("Input the number of vector you are going to provide: \n");
    scanf("%d",&n);
    double B[N][n];
    double Mij[N][N];
    memset(Mij,0,N*N*sizeof(double));
    double delta = (3.0/4.0);
    printf("%lf",delta);
    for (int i = 0; i < N ; i++){
	for(int j=0;j < n;j++){
	    printf("Input for vector%d in position %d\n",i,j);
	    scanf("%lf",&B[i][j]);
	}
    }
    for (int i=0; i < N; i++){
	for (int j=0; j < n;j++){
	    printf("%.2lf ",B[i][j]);
	}
	printf("\n");
    }
    lll(delta,N,n,B,Mij);
    for (int i=0; i < N; i++){
	for (int j=0; j < n;j++){
	    printf("%.2lf ",B[i][j]);
	}
	printf("\n");
    }
}
