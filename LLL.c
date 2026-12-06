#include <stdio.h>
#include <string.h>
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
void GSO(int n, int m,double B[n][m],double M[n][m]){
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
    for (int i = 0; i<=n; i++){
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
	    B[i][j] = R[i][j];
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
    double Mij[N][n];
    double delta = (3.0/4.0);
    printf("%lf",delta);
    for (int i = 0; i < N ; i++){
	for(int j=0;j < n;j++){
	    printf("Input for vector%d in position %d\n",i,j);
	    scanf("%lf",&B[i][j]);
	    Mij[i][j] = 0;
	}
    }
    for (int i=0; i < N; i++){
	for (int j=0; j < n;j++){
	    printf("%.2lf ",B[i][j]);
	}
	printf("\n");
    }
    GSO(N,n,B,Mij);
    printf("\n");
    for (int i=0; i<N; i++){
	for(int j=0; j<n; j++){
	    printf("%.2lf ",B[i][j]);
	}
	printf("\n");
    }
    printf("\n");
    for (int i=0; i<N; i++){
	for(int j=0; j<n; j++){
	    printf("%.2lf ",Mij[i][j]);
	}
	printf("\n");
    }
}
