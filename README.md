# LLL Lattice Basis Reduction

C implementation of the Lenstra–Lenstra–Lovász (LLL) lattice basis reduction algorithm wrapped with Cython for use with NumPy.

When given a lattice we want to have vectors of short length and almost perpendicular to each other. LLL is a polynomial time reduction algorithm that, in practice, frequently finds the shortest vector (SVP) in low-rank lattices (n<35). Basically LLL is the foundational step in nearly all lattice-based algorithms, such as BKZ, enumeration or sieving which are stronger solvers of SVP and is also used to reduce the basis required by Babai's nearest plane algorithm to solve CVP.

## Requirements

* Python 3.10+
* NumPy
* Cython
* C compiler (gcc or clang)

## Build

Clone the repository and run the below from inside the repository.

```bash
python setup.py build_ext --inplace
```

### Parameters

* B_in : Input lattice basis consisting of `n` row vectors in ℤᵐ
* delta : Lovász condition parameter in (1/4, 1)

### Returns

* B: The LLL-reduced basis.
* M: Gram-Schmidt orthogonalization coefficients μᵢⱼ

See `test.py` for example use of LLL from python.
