// Checks of src/Cofactor.cpp against GMP, on exponents small enough to compute everything (the GPU's part too) here.
#include "Cofactor.h"
#include <gmpxx.h>
#include <cstdio>
#include <random>

static int fails = 0, checks = 0;
static void check(bool ok, const char* what, u64 E) { ++checks; if (!ok) { ++fails; printf("FAIL %s, E=%lu\n", what, (unsigned long) E); } }

static mpz_class toZ(const Words& w) { mpz_class z; mpz_import(z.get_mpz_t(), w.size(), -1, 4, 0, 0, w.data()); return z; }
static Words toW(const mpz_class& z, size_t n) { Words w(n); size_t c; mpz_export(w.data(), &c, -1, 4, 0, 0, z.get_mpz_t()); return w; }
static mpz_class powm(const mpz_class& b, const mpz_class& e, const mpz_class& m) { mpz_class r; mpz_powm(r.get_mpz_t(), b.get_mpz_t(), e.get_mpz_t(), m.get_mpz_t()); return r; }

int main() {
  std::mt19937_64 rng{1};
  gmp_randclass gr{gmp_randinit_default};
  int nPRP = 0, nComposite = 0;
  for (u64 E = 11; E < 1500; ++E) {
    size_t const n = nWords(E);
    mpz_class const M = (mpz_class{1} << E) - 1;
    for (int i = 0; i < 4; ++i) {
      mpz_class a = gr.get_z_range(M + 1), b = gr.get_z_range(M + 1), f = gr.get_z_bits(1 + rng() % 300) + 1;
      if (i == 1) { a = M; }
      if (i == 2) { b = a; }
      if (i == 3) { a = 0; }
      Words const A = toW(a, n), B = toW(b, n);
      u64 const k = 1 + rng() % (E - 1);
      check((toZ(cofactor::sub(A, B, E)) - (a - b)) % M == 0, "sub", E);
      check((toZ(cofactor::mulWords(A, toW(f, 10), E)) - a * f) % M == 0, "mulWords", E);
      check((toZ(cofactor::mulMersenne(A, k, E)) - a * ((mpz_class{1} << k) - 1)) % M == 0, "mulMersenne", E);
      check(cofactor::isZero(A, E) == (a % M == 0), "isZero", E);
      check(cofactor::isSame(A, B, E) == ((a - b) % M == 0), "isSame", E);
    }

    bool const prime = mpz_probab_prime_p(mpz_class{(unsigned long) E}.get_mpz_t(), 20);
    mpz_class const r = powm(3, mpz_class{1} << E, M);
    auto const verdict = [&](const mpz_class& N) { return powm(3, N - 1, N) == 1; };
    if (prime) {
      // Every trial factor below 2^24 (2 E k + 1)
      vector<string> fs;
      mpz_class F = 1;
      for (u64 f = 2 * E + 1; f < (1 << 24); f += 2 * E) {
        if ((M / F) % mpz_class{(unsigned long) f} == 0 && M / F != f) { fs.push_back(to_string(f)); F *= (unsigned long) f; }
      }
      if (fs.empty()) { continue; }
      string error;
      auto const P = cofactor::product(E, fs, error);
      check(P && toZ(*P) == F, "product", E);
      if (!P) { continue; }
      mpz_class const pow = powm(3, F + 1, M);
      Words const T = toW(pow, n);
      check(cofactor::isPow3Mod(T, *P), "isPow3Mod", E);
      Words bad = T;
      bad[rng() % n] ^= 1;
      check(!cofactor::isPow3Mod(bad, *P), "isPow3Mod finds a flipped bit", E);
      bool const want = verdict(M / F);
      ++(want ? nPRP : nComposite);
      check(cofactor::isPRP(toW(r, n), T, *P, E) == want, "isPRP", E);
      fs.push_back(fs[0]);
      check(!cofactor::product(E, fs, error), "a repeated factor", E);
      fs.back() = to_string(2 * E + 3);
      check(!cofactor::product(E, fs, error), "a non-factor", E);
    } else if (auto const [p, q] = cofactor::splitExponent(E); p) {
      check(p * q == E && p < q, "splitExponent", E);
      mpz_class const N = M / (((mpz_class{1} << p) - 1) * ((mpz_class{1} << q) - 1));
      auto const r2 = [&](u64 k) { return powm(3, mpz_class{1} << k, M); };
      mpz_class const left = r * r2(p) * r2(q) % M, right = 9 * r2(p + q) % M;
      Words D = cofactor::sub(toW(left, n), toW(right, n), E);
      D = cofactor::mulMersenne(cofactor::mulMersenne(D, p, E), q, E);
      if (N > 3) {
        bool const want = verdict(N);
        ++(want ? nPRP : nComposite);
        check(cofactor::isZero(D, E) == want, "pq verdict", E);
      }
    }
  }
  check(!cofactor::parseDecimal("12a") && !cofactor::parseDecimal("") && !cofactor::parseDecimal(string(3000, '9')), "parseDecimal", 0);
  printf("%d checks, %d failed; cofactors: %d PRP, %d composite\n", checks, fails, nPRP, nComposite);
  return fails != 0;
}
