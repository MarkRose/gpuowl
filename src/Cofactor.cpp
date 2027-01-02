// Copyright (C) Mihai Preda and George Woltman

#include "Cofactor.h"
#include "Primes.h"

#include <algorithm>
#include <cassert>

namespace cofactor {

namespace {

void trim(Words& a) { while (!a.empty() && !a.back()) { a.pop_back(); } }

// Montgomery arithmetic mod an odd m of n words, with numbers x held as x 2^(32n) mod m, all of n words
class Montgomery {
  Words const m;
  size_t const n;
  u32 inv;      // -1/m mod 2^32
  Words r2;     // 2^(64n) mod m

  bool geM(const Words& a) const {
    for (size_t i = n; i-- > 0;) { if (a[i] != m[i]) { return a[i] > m[i]; } }
    return true;
  }

  void subM(Words& a) const {
    u64 borrow = 0;
    for (size_t i = 0; i < n; ++i) {
      u64 const d = u64(a[i]) - m[i] - borrow;
      a[i] = u32(d);
      borrow = d >> 63;
    }
  }

public:
  Words one;

  explicit Montgomery(const Words& modulus) : m{modulus}, n{modulus.size()} {
    assert(n && m.back() && (m[0] & 1));
    u32 x = 1;
    for (int i = 0; i < 5; ++i) { x *= 2 - m[0] * x; }
    inv = 0 - x;
    Words a(n);
    a[0] = 1;
    if (geM(a)) { subM(a); }          // m = 1
    for (size_t i = 0; i < 64 * n; ++i) {
      if (i == 32 * n) { one = a; }
      a = add(a, a);
    }
    r2 = a;
  }

  // a + b mod m, for a, b < m
  Words add(const Words& a, const Words& b) const {
    Words r(n);
    u64 carry = 0;
    for (size_t i = 0; i < n; ++i) {
      carry += u64(a[i]) + b[i];
      r[i] = u32(carry);
      carry >>= 32;
    }
    if (carry || geM(r)) { subM(r); }
    return r;
  }

  // a b / 2^(32n) mod m, for b < m and any a of n words
  Words mul(const Words& a, const Words& b) const {
    Words t(n + 2);
    for (size_t i = 0; i < n; ++i) {
      u64 c = 0;
      for (size_t j = 0; j < n; ++j) {
        c += u64(a[i]) * b[j] + t[j];
        t[j] = u32(c);
        c >>= 32;
      }
      c += t[n];
      t[n] = u32(c);
      t[n + 1] = u32(c >> 32);
      u32 const q = t[0] * inv;
      c = (u64(q) * m[0] + t[0]) >> 32;
      for (size_t j = 1; j < n; ++j) {
        c += u64(q) * m[j] + t[j];
        t[j - 1] = u32(c);
        c >>= 32;
      }
      c += t[n];
      t[n - 1] = u32(c);
      t[n] = t[n + 1] + u32(c >> 32);
    }
    bool const over = t[n];
    t.resize(n);
    if (over || geM(t)) { subM(t); }
    return t;
  }

  // x of any size
  Words from(const Words& x) const {
    Words r(n);
    for (size_t i = (x.size() + n - 1) / n; i-- > 0;) {
      Words chunk(n);
      std::copy(x.begin() + i * n, x.begin() + std::min(x.size(), (i + 1) * n), chunk.begin());
      r = add(mul(r, r2), mul(chunk, r2));
    }
    return r;
  }
};

// x (of any size from nWords(E) words) mod 2^E - 1:  adds the bits from E up to the bits below
Words fold(Words x, u64 E) {
  size_t const n = nWords(E);
  u32 const top = E % 32;
  while (true) {
    Words high;
    for (size_t i = E / 32; i < x.size(); ++i) {
      u64 const w = x[i] | (i + 1 < x.size() ? u64(x[i + 1]) << 32 : 0);
      high.push_back(u32(w >> top));
    }
    trim(high);
    x.resize(n);
    if (top) { x.back() &= (u32(1) << top) - 1; }
    if (high.empty()) { return x; }
    x.resize(std::max(n, high.size()) + 1);
    u64 carry = 0;
    for (size_t i = 0; i < x.size() && (carry || i < high.size()); ++i) {
      carry += u64(x[i]) + (i < high.size() ? high[i] : 0);
      x[i] = u32(carry);
      carry >>= 32;
    }
  }
}

// 2^E - 1 - a
Words negate(Words a, u64 E) {
  for (u32& w : a) { w = ~w; }
  if (E % 32) { a.back() &= (u32(1) << (E % 32)) - 1; }
  return a;
}

Words addMod(const Words& a, const Words& b, u64 E) {
  Words r(a.size() + 1);
  u64 carry = 0;
  for (size_t i = 0; i < a.size(); ++i) {
    carry += u64(a[i]) + b[i];
    r[i] = u32(carry);
    carry >>= 32;
  }
  r.back() = u32(carry);
  return fold(std::move(r), E);
}

}

std::optional<Words> parseDecimal(const string& s) {
  // More digits than MAX_F_BITS bits can have (log10(2) < 0.302)
  if (s.empty() || s.size() > MAX_F_BITS * 302 / 1000 + 1) { return {}; }
  Words r;
  for (char const c : s) {
    if (c < '0' || c > '9') { return {}; }
    u64 carry = c - '0';
    for (u32& w : r) {
      carry += u64(w) * 10;
      w = u32(carry);
      carry >>= 32;
    }
    if (carry) { r.push_back(u32(carry)); }
  }
  if (r.size() > MAX_F_BITS / 32) { return {}; }
  return r;
}

std::optional<Words> product(u64 E, const vector<string>& factors, string& error) {
  Words F{1};
  for (const string& s : factors) {
    std::optional<Words> const f = parseDecimal(s);
    if (!f || f->empty() || (f->size() == 1 && f->front() == 1)) {
      error = "'" + s + "' is not a factor";
      return {};
    }
    Words r(F.size() + f->size());
    for (size_t i = 0; i < F.size(); ++i) {
      u64 carry = 0;
      for (size_t j = 0; j < f->size(); ++j) {
        carry += u64(F[i]) * (*f)[j] + r[i + j];
        r[i + j] = u32(carry);
        carry >>= 32;
      }
      r[i + f->size()] = u32(carry);
    }
    trim(r);
    F = r;
    if (F.size() > MAX_F_BITS / 32) {
      error = "the product of the known factors has more than " + to_string(MAX_F_BITS) + " bits";
      return {};
    }
  }
  // The product must divide 2^E - 1, not only each factor:  a factor given twice, or together with a multiple of it, does not do
  bool divides = F[0] & 1;
  if (divides) {
    Montgomery const mont{F};
    Words x = mont.one;
    for (int b = 63; b >= 0; --b) {
      x = mont.mul(x, x);
      if ((E >> b) & 1) { x = mont.add(x, x); }
    }
    divides = x == mont.one;
  }
  if (!divides) {
    error = "the product of the known factors does not divide 2^" + to_string(E) + "-1";
    return {};
  }
  return F;
}

bool isZero(const Words& a, u64 E) {
  auto const all = [&](const Words& x) { return std::ranges::all_of(x, [](u32 w) { return !w; }); };
  return all(a) || all(negate(a, E));
}

Words sub(const Words& a, const Words& b, u64 E) { return addMod(a, negate(b, E), E); }

bool isSame(const Words& a, const Words& b, u64 E) { return isZero(sub(a, b, E), E); }

Words mulWords(const Words& a, const Words& f, u64 E) {
  Words r(a.size() + f.size());
  for (size_t j = 0; j < f.size(); ++j) {
    u64 carry = 0;
    for (size_t i = 0; i < a.size(); ++i) {
      carry += u64(a[i]) * f[j] + r[i + j];
      r[i + j] = u32(carry);
      carry >>= 32;
    }
    r[j + a.size()] = u32(carry);
  }
  return fold(std::move(r), E);
}

Words mulMersenne(const Words& a, u64 k, u64 E) {
  assert(k && k < E);
  // a 2^k, with up to E + k bits, then folded
  size_t const shift = k / 32;
  u32 const bits = k % 32;
  Words r(a.size() + shift + 1);
  for (size_t i = 0; i < a.size(); ++i) {
    u64 const w = u64(a[i]) << bits;
    r[i + shift] |= u32(w);
    r[i + shift + 1] |= u32(w >> 32);
  }
  return sub(fold(std::move(r), E), a, E);
}

bool isPow3Mod(const Words& x, const Words& F) {
  Montgomery const mont{F};
  Words const three = mont.add(mont.one, mont.add(mont.one, mont.one));
  Words r = mont.one;
  for (size_t i = 32 * F.size(); i-- > 0;) {        // 3^F
    r = mont.mul(r, r);
    if ((F[i / 32] >> (i % 32)) & 1) { r = mont.mul(r, three); }
  }
  return mont.mul(r, three) == mont.from(x);
}

bool isPRP(const Words& r, const Words& pow, const Words& F, u64 E) { return isZero(mulWords(sub(r, pow, E), F, E), E); }

std::pair<u64, u64> splitExponent(u64 E) {
  for (u64 p = 2; p * p < E; ++p) {
    if (E % p == 0) { return Primes{}.isPrime(E / p) ? std::pair{p, E / p} : std::pair<u64, u64>{}; }
  }
  return {};
}

}
