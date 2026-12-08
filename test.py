#Test file on how to call LLL from python.

import numpy as np
import LLL_wrapper
B = np.array([[-5,3,4],
             [2,1,0],
             [0,2,1]],dtype = np.float64)

Bn , M = LLL_wrapper.LLL(B,delta = 0.75)

print("Original basis:\n", B)
print("\nReduced basis:\n", Bn)
print(f"\nGram-Schmidt coefficients\n {M}")
