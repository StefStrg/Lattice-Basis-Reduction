#Cython code wrapper for C implementation of LLL.

import numpy as np
cimport numpy as cnp
from libc.stdlib cimport malloc,free

cdef extern from "LLL.h":
     void lll(double delta, int n, int m, double **B,double **M)

def LLL(B_in,double delta=0.75):
    cdef cnp.ndarray[double, ndim = 2, mode = "c"] B = np.array(B_in,dtype = np.float64,copy = True)
    cdef int n = B.shape[0], m = B.shape[1]
    cdef int i
    cdef cnp.ndarray[double , ndim = 2, mode = "c"] M = np.zeros((n,n), dtype = np.float64)

    cdef double **Bf = <double **>malloc(n*sizeof(double*))
    cdef double **Mf = <double **>malloc(n*sizeof(double*))

    for i in range(n):
        Bf[i] = &B[i,0]
        Mf[i] = &M[i,0]

    lll(delta,n,m,Bf,Mf)
    free(Bf)
    free(Mf)
    return B, M
    
