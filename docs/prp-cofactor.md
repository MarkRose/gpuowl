# PRP tests of Mersenne cofactors

PRPLL can test whether the cofactor N = (2^E - 1) / F is a base-3 probable prime, where F is the product of known factors.

## GIMPS PRP-CF assignments

A `PRP=` line that ends with a quoted list of known factors, as PrimeNet assigns them, is a cofactor test:

    PRP=<AID>,1,2,696343,-1,99,0,3,5,"11141489,36009913139329"

- The line is ignored, with a message, when the product of the factors does not divide 2^E - 1, when the product has more than 8192
  bits, or when the line asks for a base other than 3 or a residue type other than 5.
- The result line has `"known-factors"`, `"residue-type":5`, and the status `P` or `C` of the cofactor. The res64 is that of
  3^(2^E - 2) mod 2^E - 1, the same as in a PRP test without known factors.
- The test, its Gerbicz check, its savefiles and its proof are those of a normal PRP test of 2^E - 1.
- P-1 does not run inside the test: it would find the known factors.

## -cofactor E

For E = p q, with p and q different primes, `prpll -cofactor <E>` tests (2^E - 1) / ((2^p - 1)(2^q - 1)). This is not GIMPS work:
there is no proof and no result line, and the verdict is in the log only. A stopped test resumes when the same command runs again.

The smallest FFT handles E from about 640000. An E that shares a factor with the FFT size has larger roundoff errors; PRPLL warns
about it, and `-fft` selects another size.

## How the test works

With M = 2^E - 1 = N F, the PRP test computes R = 3^(2^E) mod M. As 2^E = N F + 1, N is a base-3 PRP if R = 3^(F+1) mod N. N divides
a number D exactly when M divides F D, so the test is F (R - 3^(F+1)) = 0 mod M. N is never computed, and nothing is divided.

- **Known factors:** the GPU computes 3^(F+1) mod M, about log2(F) squarings. These are outside the Gerbicz check, so the CPU
  computes 3^(F+1) mod F and compares: F divides M, so the GPU's value must agree mod F.
- **-cofactor:** F + 1 = 2^(p+q) - 2^p - 2^q + 2, so the condition is R 3^(2^p) 3^(2^q) = 9 3^(2^(p+q)) mod N. Those powers are the
  residues at iterations p, q and p + q, kept with the savefiles. The product is computed twice, in different orders, and compared.

`test/cofactor` checks the CPU arithmetic (src/Cofactor.cpp) against GMP, which PRPLL itself does not need.
