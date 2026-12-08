/* LLL (Lenstra-Lenstra-Lovasz) implementation including Gram-Schmidt Orthogonalization. Performs lattice basis reduction on
   a given basis B = {b1,b2,...,bm} in Z^n which is part of the lattice B and a number delta(1/4,1] in R.
   It is assumed that the lattice basis B is linear independent and the reduction is done on the rows of B.*/


void lll(double delta, int n, int m, double **B,double **M);
