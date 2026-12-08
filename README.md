# LLL Lattice Basis Reduction

C implementation of the Lenstra–Lenstra–Lovász (LLL) lattice basis reduction algorithm wrapped with Cython for use with NumPy.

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

* `B`: The LLL-reduced basis.
* `M`: Gram-Schmidt orthogonalization coefficients μᵢⱼ

See `test.py` for example use of LLL from python.
