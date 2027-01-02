// Copyright (C) Mihai Preda and George Woltman

// The CPU side of a PRP test of a cofactor N = M / F, where M = 2^E - 1 and F is a product of known factors.
//
// The PRP test computes R = 3^(2^E) mod M.  2^E = N F + 1, so N is a base-3 Fermat PRP (3^(N-1) = 1 mod N, and 3 does not divide
// N) exactly when R = 3^(F+1) mod N.  N divides D exactly when M = N F divides F D, so with D = R - 3^(F+1) the test is whether
// F D = 0 mod M:  N is not needed, and there is no division.

#pragma once

#include "common.h"

#include <optional>

namespace cofactor {

// The largest F (the product of the known factors), in bits
constexpr u32 MAX_F_BITS = 8192;

// A decimal number, or nothing if s is not one, or has more than MAX_F_BITS bits
std::optional<Words> parseDecimal(const string& s);

// The product of the known factors (decimal).  When they can't be used for 2^E - 1, error says why.
std::optional<Words> product(u64 E, const vector<string>& factors, string& error);

// Arithmetic mod 2^E - 1 on residues of nWords(E) words
bool isZero(const Words& a, u64 E);                  // 0 or 2^E - 1
bool isSame(const Words& a, const Words& b, u64 E);  // a = b mod 2^E - 1
Words sub(const Words& a, const Words& b, u64 E);
Words mulWords(const Words& a, const Words& f, u64 E);
Words mulMersenne(const Words& a, u64 k, u64 E);     // a (2^k - 1), 0 < k < E

// Whether x = 3^(F+1) mod F, for x computed mod a multiple of F:  checks the GPU's 3^(F+1) mod 2^E - 1
bool isPow3Mod(const Words& x, const Words& F);

// Whether M / F is a base-3 PRP:  r = 3^(2^E) mod M, pow = 3^(F+1) mod M
bool isPRP(const Words& r, const Words& pow, const Words& F, u64 E);

// E = p q with primes p < q, or {0, 0}
std::pair<u64, u64> splitExponent(u64 E);

}
