// Copyright (C) Mihai Preda and George Woltman

#if FFT_FP64

// 146 FMA + 36 ADD.  The method of fft11.cl (prime95's gwnum/zr11.mac): pair inputs k and 13-k, then each output pair j, 13-j is
// (u0 + sum_k cos(j*k*tau/13) sum_k) +- sum_k sin(j*k*tau/13) dif_k, with w = e^(2*pi*i/13).  As in fft11.cl, cbase = u0 + cos(3*tau/13) *
// sum zeroes one term per cos row (cos(3*tau/13) is the cosine nearest the middle of the range: the smallest coefficients), and the sin
// rows are scaled by sin(6*tau/13), the most accurately represented of the six sines.  A double-precision study put the round-off within
// 1.3% of the former 156 FMA version: the cos change alone costs 4% (its coefficients reach 1.09), the sin choice wins most of it back.
// Accumulation order (a double-precision study: a few percent less round-off than index order): cos terms by |coef| rank 1,0,3,2,4, sin terms smallest first.

void OVERLOAD fft13(T2 *u) {
  const double COS3 = 0.1205366802553230533491;    // cos(3*tau/13): subtracted from every cos coefficient, it zeroes one term per cos row
  const double C1_C3 = 0.7649193453978868425513;   // cos(tau/13) - cos(3*tau/13)
  const double C2_C3 = 0.4475280664758327491627;   // cos(2*tau/13) - cos(3*tau/13)
  const double C4_C3 = -0.4751415672978586793187;  // cos(4*tau/13) - cos(3*tau/13)
  const double C5_C3 = -0.8690474284264241519837;  // cos(5*tau/13) - cos(3*tau/13)
  const double C6_C3 = -1.0914784976813750805060;  // cos(6*tau/13) - cos(3*tau/13)
  const double SIN6 = 0.2393156642875577671488;    // sin(6*tau/13): factored out of the sin rows, it makes one term per row a plain add
  const double S1_S6 = 1.9418836348521040543140;   // sin(tau/13) / sin(6*tau/13)
  const double S2_S6 = 3.4389051311943062515832;   // sin(2*tau/13) / sin(6*tau/13)
  const double S3_S6 = 4.1481149052793775035225;   // sin(3*tau/13) / sin(6*tau/13)
  const double S4_S6 = 3.9070415447687313968244;   // sin(4*tau/13) / sin(6*tau/13)
  const double S5_S6 = 2.7709120513064197918008;   // sin(5*tau/13) / sin(6*tau/13)

  X2_mul_t4(u[1], u[12]);
  X2_mul_t4(u[2], u[11]);
  X2_mul_t4(u[3], u[10]);
  X2_mul_t4(u[4], u[9]);
  X2_mul_t4(u[5], u[8]);
  X2_mul_t4(u[6], u[7]);

  T2 sum = u[1] + u[2] + u[3] + u[4] + u[5] + u[6];
  T2 cbase = fmaT2(COS3, sum, u[0]);                    // u[0] + COS3 * sum: each cos row below then has one term fewer
  u[0] = u[0] + sum;

  T2 tmp213a = fmaT2(C4_C3, u[4], cbase);
  T2 tmp312a = fmaT2(C4_C3, u[2], cbase);
  T2 tmp411a = fmaT2(C4_C3, u[3], cbase);
  T2 tmp510a = fmaT2(C4_C3, u[1], cbase);
  T2 tmp69a = fmaT2(C4_C3, u[6], cbase);
  T2 tmp78a = fmaT2(C4_C3, u[5], cbase);

  tmp213a = fmaT2(C2_C3, u[2], tmp213a);
  tmp312a = fmaT2(C2_C3, u[1], tmp312a);
  tmp411a = fmaT2(C2_C3, u[5], tmp411a);
  tmp510a = fmaT2(C2_C3, u[6], tmp510a);
  tmp69a = fmaT2(C2_C3, u[3], tmp69a);
  tmp78a = fmaT2(C2_C3, u[4], tmp78a);

  tmp213a = fmaT2(C5_C3, u[5], tmp213a);
  tmp312a = fmaT2(C5_C3, u[4], tmp312a);
  tmp411a = fmaT2(C5_C3, u[6], tmp411a);
  tmp510a = fmaT2(C5_C3, u[2], tmp510a);
  tmp69a = fmaT2(C5_C3, u[1], tmp69a);
  tmp78a = fmaT2(C5_C3, u[3], tmp78a);

  tmp213a = fmaT2(C1_C3, u[1], tmp213a);
  tmp312a = fmaT2(C1_C3, u[6], tmp312a);
  tmp411a = fmaT2(C1_C3, u[4], tmp411a);
  tmp510a = fmaT2(C1_C3, u[3], tmp510a);
  tmp69a = fmaT2(C1_C3, u[5], tmp69a);
  tmp78a = fmaT2(C1_C3, u[2], tmp78a);

  tmp213a = fmaT2(C6_C3, u[6], tmp213a);
  tmp312a = fmaT2(C6_C3, u[3], tmp312a);
  tmp411a = fmaT2(C6_C3, u[2], tmp411a);
  tmp510a = fmaT2(C6_C3, u[5], tmp510a);
  tmp69a = fmaT2(C6_C3, u[4], tmp69a);
  tmp78a = fmaT2(C6_C3, u[1], tmp78a);

  T2 tmp213b = fmaT2(S1_S6, u[12], u[7]);
  T2 tmp312b = fmaT2(S1_S6, -u[7], u[10]);
  T2 tmp411b = fmaT2(S1_S6, -u[9], u[11]);
  T2 tmp510b = fmaT2(S1_S6, -u[10], -u[8]);
  T2 tmp69b = fmaT2(S1_S6, -u[8], -u[9]);
  T2 tmp78b = fmaT2(S1_S6, -u[11], u[12]);

  tmp213b = fmaT2(S5_S6, u[8], tmp213b);
  tmp312b = fmaT2(S5_S6, -u[9], tmp312b);
  tmp411b = fmaT2(S5_S6, u[7], tmp411b);
  tmp510b = fmaT2(S5_S6, -u[11], tmp510b);
  tmp69b = fmaT2(S5_S6, u[12], tmp69b);
  tmp78b = fmaT2(S5_S6, u[10], tmp78b);

  tmp213b = fmaT2(S2_S6, u[11], tmp213b);
  tmp312b = fmaT2(S2_S6, u[12], tmp312b);
  tmp411b = fmaT2(S2_S6, u[8], tmp411b);
  tmp510b = fmaT2(S2_S6, -u[7], tmp510b);
  tmp69b = fmaT2(S2_S6, u[10], tmp69b);
  tmp78b = fmaT2(S2_S6, -u[9], tmp78b);

  tmp213b = fmaT2(S4_S6, u[9], tmp213b);
  tmp312b = fmaT2(S4_S6, u[11], tmp312b);
  tmp411b = fmaT2(S4_S6, -u[10], tmp411b);
  tmp510b = fmaT2(S4_S6, u[12], tmp510b);
  tmp69b = fmaT2(S4_S6, u[7], tmp69b);
  tmp78b = fmaT2(S4_S6, u[8], tmp78b);

  tmp213b = fmaT2(S3_S6, u[10], tmp213b);
  tmp312b = fmaT2(S3_S6, -u[8], tmp312b);
  tmp411b = fmaT2(S3_S6, u[12], tmp411b);
  tmp510b = fmaT2(S3_S6, u[9], tmp510b);
  tmp69b = fmaT2(S3_S6, -u[11], tmp69b);
  tmp78b = fmaT2(S3_S6, -u[7], tmp78b);

  fma_addsub(u[1], u[12], SIN6, tmp213a, tmp213b);
  fma_addsub(u[2], u[11], SIN6, tmp312a, tmp312b);
  fma_addsub(u[3], u[10], SIN6, tmp411a, tmp411b);
  fma_addsub(u[4], u[9], SIN6, tmp510a, tmp510b);
  fma_addsub(u[5], u[8], SIN6, tmp69a, tmp69b);
  fma_addsub(u[6], u[7], SIN6, tmp78a, tmp78b);
}

#endif


/**************************************************************************/
/*            Similar to above, but for an FFT based on FP32              */
/**************************************************************************/

#if FFT_FP32

// 146 FMA + 36 ADD.  The method of fft11.cl (prime95's gwnum/zr11.mac): pair inputs k and 13-k, then each output pair j, 13-j is
// (u0 + sum_k cos(j*k*tau/13) sum_k) +- sum_k sin(j*k*tau/13) dif_k, with w = e^(2*pi*i/13).  As in fft11.cl, cbase = u0 + cos(3*tau/13) *
// sum zeroes one term per cos row (cos(3*tau/13) is the cosine nearest the middle of the range: the smallest coefficients), and the sin
// rows are scaled by sin(6*tau/13), the most accurately represented of the six sines.  A double-precision study put the round-off within
// 1.3% of the former 156 FMA version: the cos change alone costs 4% (its coefficients reach 1.09), the sin choice wins most of it back.
// Accumulation order (a double-precision study: a few percent less round-off than index order): cos terms by |coef| rank 1,0,3,2,4, sin terms smallest first.

void OVERLOAD fft13(F2 *u) {
  const float COS3 = 0.1205366802553230533491f;    // cos(3*tau/13): subtracted from every cos coefficient, it zeroes one term per cos row
  const float C1_C3 = 0.7649193453978868425513f;   // cos(tau/13) - cos(3*tau/13)
  const float C2_C3 = 0.4475280664758327491627f;   // cos(2*tau/13) - cos(3*tau/13)
  const float C4_C3 = -0.4751415672978586793187f;  // cos(4*tau/13) - cos(3*tau/13)
  const float C5_C3 = -0.8690474284264241519837f;  // cos(5*tau/13) - cos(3*tau/13)
  const float C6_C3 = -1.0914784976813750805060f;  // cos(6*tau/13) - cos(3*tau/13)
  const float SIN6 = 0.2393156642875577671488f;    // sin(6*tau/13): factored out of the sin rows, it makes one term per row a plain add
  const float S1_S6 = 1.9418836348521040543140f;   // sin(tau/13) / sin(6*tau/13)
  const float S2_S6 = 3.4389051311943062515832f;   // sin(2*tau/13) / sin(6*tau/13)
  const float S3_S6 = 4.1481149052793775035225f;   // sin(3*tau/13) / sin(6*tau/13)
  const float S4_S6 = 3.9070415447687313968244f;   // sin(4*tau/13) / sin(6*tau/13)
  const float S5_S6 = 2.7709120513064197918008f;   // sin(5*tau/13) / sin(6*tau/13)

  X2_mul_t4(u[1], u[12]);
  X2_mul_t4(u[2], u[11]);
  X2_mul_t4(u[3], u[10]);
  X2_mul_t4(u[4], u[9]);
  X2_mul_t4(u[5], u[8]);
  X2_mul_t4(u[6], u[7]);

  F2 sum = u[1] + u[2] + u[3] + u[4] + u[5] + u[6];
  F2 cbase = fmaT2(COS3, sum, u[0]);                    // u[0] + COS3 * sum: each cos row below then has one term fewer
  u[0] = u[0] + sum;

  F2 tmp213a = fmaT2(C4_C3, u[4], cbase);
  F2 tmp312a = fmaT2(C4_C3, u[2], cbase);
  F2 tmp411a = fmaT2(C4_C3, u[3], cbase);
  F2 tmp510a = fmaT2(C4_C3, u[1], cbase);
  F2 tmp69a = fmaT2(C4_C3, u[6], cbase);
  F2 tmp78a = fmaT2(C4_C3, u[5], cbase);

  tmp213a = fmaT2(C2_C3, u[2], tmp213a);
  tmp312a = fmaT2(C2_C3, u[1], tmp312a);
  tmp411a = fmaT2(C2_C3, u[5], tmp411a);
  tmp510a = fmaT2(C2_C3, u[6], tmp510a);
  tmp69a = fmaT2(C2_C3, u[3], tmp69a);
  tmp78a = fmaT2(C2_C3, u[4], tmp78a);

  tmp213a = fmaT2(C5_C3, u[5], tmp213a);
  tmp312a = fmaT2(C5_C3, u[4], tmp312a);
  tmp411a = fmaT2(C5_C3, u[6], tmp411a);
  tmp510a = fmaT2(C5_C3, u[2], tmp510a);
  tmp69a = fmaT2(C5_C3, u[1], tmp69a);
  tmp78a = fmaT2(C5_C3, u[3], tmp78a);

  tmp213a = fmaT2(C1_C3, u[1], tmp213a);
  tmp312a = fmaT2(C1_C3, u[6], tmp312a);
  tmp411a = fmaT2(C1_C3, u[4], tmp411a);
  tmp510a = fmaT2(C1_C3, u[3], tmp510a);
  tmp69a = fmaT2(C1_C3, u[5], tmp69a);
  tmp78a = fmaT2(C1_C3, u[2], tmp78a);

  tmp213a = fmaT2(C6_C3, u[6], tmp213a);
  tmp312a = fmaT2(C6_C3, u[3], tmp312a);
  tmp411a = fmaT2(C6_C3, u[2], tmp411a);
  tmp510a = fmaT2(C6_C3, u[5], tmp510a);
  tmp69a = fmaT2(C6_C3, u[4], tmp69a);
  tmp78a = fmaT2(C6_C3, u[1], tmp78a);

  F2 tmp213b = fmaT2(S1_S6, u[12], u[7]);
  F2 tmp312b = fmaT2(S1_S6, -u[7], u[10]);
  F2 tmp411b = fmaT2(S1_S6, -u[9], u[11]);
  F2 tmp510b = fmaT2(S1_S6, -u[10], -u[8]);
  F2 tmp69b = fmaT2(S1_S6, -u[8], -u[9]);
  F2 tmp78b = fmaT2(S1_S6, -u[11], u[12]);

  tmp213b = fmaT2(S5_S6, u[8], tmp213b);
  tmp312b = fmaT2(S5_S6, -u[9], tmp312b);
  tmp411b = fmaT2(S5_S6, u[7], tmp411b);
  tmp510b = fmaT2(S5_S6, -u[11], tmp510b);
  tmp69b = fmaT2(S5_S6, u[12], tmp69b);
  tmp78b = fmaT2(S5_S6, u[10], tmp78b);

  tmp213b = fmaT2(S2_S6, u[11], tmp213b);
  tmp312b = fmaT2(S2_S6, u[12], tmp312b);
  tmp411b = fmaT2(S2_S6, u[8], tmp411b);
  tmp510b = fmaT2(S2_S6, -u[7], tmp510b);
  tmp69b = fmaT2(S2_S6, u[10], tmp69b);
  tmp78b = fmaT2(S2_S6, -u[9], tmp78b);

  tmp213b = fmaT2(S4_S6, u[9], tmp213b);
  tmp312b = fmaT2(S4_S6, u[11], tmp312b);
  tmp411b = fmaT2(S4_S6, -u[10], tmp411b);
  tmp510b = fmaT2(S4_S6, u[12], tmp510b);
  tmp69b = fmaT2(S4_S6, u[7], tmp69b);
  tmp78b = fmaT2(S4_S6, u[8], tmp78b);

  tmp213b = fmaT2(S3_S6, u[10], tmp213b);
  tmp312b = fmaT2(S3_S6, -u[8], tmp312b);
  tmp411b = fmaT2(S3_S6, u[12], tmp411b);
  tmp510b = fmaT2(S3_S6, u[9], tmp510b);
  tmp69b = fmaT2(S3_S6, -u[11], tmp69b);
  tmp78b = fmaT2(S3_S6, -u[7], tmp78b);

  fma_addsub(u[1], u[12], SIN6, tmp213a, tmp213b);
  fma_addsub(u[2], u[11], SIN6, tmp312a, tmp312b);
  fma_addsub(u[3], u[10], SIN6, tmp411a, tmp411b);
  fma_addsub(u[4], u[9], SIN6, tmp510a, tmp510b);
  fma_addsub(u[5], u[8], SIN6, tmp69a, tmp69b);
  fma_addsub(u[6], u[7], SIN6, tmp78a, tmp78b);
}

#endif

/**************************************************************************/
/*          Similar to above, but for an NTT based on GF(M61^2)           */
/**************************************************************************/

#if NTT_GF61

#if PFA == 13 && PFA_W61 != 1032504562576723207u
#error PFA_W61 does not match the root hardwired here (pfaRootOfUnity in TrigBufCache.cpp)
#endif

// Radix-13 DFT, y_j = sum_k u_k w^(jk) with w = 37^((p-1)/13) (pfaRootOfUnity), for the radix-PFA of a PFA middle.  13 divides M61 - 1
// but not M31^2 - 1, so this is for the types with GF61 and without GF31 (as radix 5 and 15).  The method of the FP version above and of
// fft11.cl: pair inputs k and 13-k (X2qp makes the sums and differences), then output pair j, 13-j is
// (u0 + sum_k c_jk sum_k) +- sum_k s_jk dif_k, with c_m = (w^m + w^-m)/2 and s_m = (w^m - w^-m)/2 in Z/pZ.  base = u0 + c5 * (the sum of
// the sums) zeroes one term per cos row, and sbase = s2 * (the sum of the differences) one term per sin row:  60 multiplies by a constant
// for the rows and 2 for the bases.  Each row is a 128-bit dot product reduced once.
//
// Bounds:  with c5 as the base the five cos constants c_m - c5 sum to 1.58 M61, the lowest of the six choices, but c5 itself is 0.987 M61.
// So the base is built as u0 + (-c5) * (2 M61 - sum), with -c5 = 0.013 M61:  every cos row is then below 3.19 M61^2 and takes the cheap
// reduction (125-bit, or weakModM61x8 with Q61X8), result below 4.19 M61.  The sin rows (below 10 M61^2 with s2 as the base) use the
// 128-bit reduction of an unscaled sum, result below 3 M61, as fft11's do.  So pc + qs and pc - qs + 3 M61 stay below 7.2 M61 < 2^64.
// Checked with an exact 64/128-bit model of this code, scaled and unscaled, against a plain DFT.
void OVERLOAD fft13(GF61 *u) {
  const Z61 NC5 = 30096592087125625u;      // -c5, c5 = (w^5 + w^-5) / 2
  const Z61 C1_C5 = 175551418428680310u;   // c1 - c5
  const Z61 C2_C5 = 2957006970928998u;     // c2 - c5
  const Z61 C3_C5 = 1230898265367962989u;  // c3 - c5
  const Z61 C4_C5 = 1561403702642642231u;  // c4 - c5
  const Z61 C6_C5 = 668533672933080148u;   // c6 - c5
  const Z61 S2 = 20802010899040803u;       // s2 = (w^2 - w^-2) / 2
  const Z61 S1_S2 = 866247725336127719u;   // s1 - s2
  const Z61 S3_S2 = 1351867270915249560u;  // s3 - s2
  const Z61 S4_S2 = 1809365775487387072u;  // s4 - s2
  const Z61 S5_S2 = 854029726030981551u;   // s5 - s2
  const Z61 S6_S2 = 2063178710555120421u;  // s6 - s2
  const Z61 NS1_S2 = 1397991262079484626u; // -s1 - s2
  const Z61 NS3_S2 = 912371716500362785u;  // -s3 - s2
  const Z61 NS4_S2 = 454873211928225273u;  // -s4 - s2
  const Z61 NS5_S2 = 1410209261384630794u; // -s5 - s2
  const Z61 NS6_S2 = 201060276860491924u;  // -s6 - s2

  // Quick (unreduced) arithmetic, ranges in M61s as in math.cl.  Inputs 0..1+.
  X2qp(&u[1], &u[12]);    // u[1] = 0..2+, u[12] = 1-..3+
  X2qp(&u[2], &u[11]);    // u[2] = 0..2+, u[11] = 1-..3+
  X2qp(&u[3], &u[10]);    // u[3] = 0..2+, u[10] = 1-..3+
  X2qp(&u[4], &u[9]);     // u[4] = 0..2+, u[9] = 1-..3+
  X2qp(&u[5], &u[8]);     // u[5] = 0..2+, u[8] = 1-..3+
  X2qp(&u[6], &u[7]);     // u[6] = 0..2+, u[7] = 1-..3+

  GF61 sum = modM61q(u[1] + u[2] + u[3], 0);            // 0..6+ before the mod
  sum = modM61q(sum + u[4] + u[5] + u[6], 0);           // 0..7+ before the mod
  GF61q cbase = madq(neg(sum, 2), NC5, u[0]);           // u0 + c5 * sum, as -c5 * (2 M61 - sum):  -c5 is small, c5 is not
  u[0] = modM61q(u[0] + sum, 0);                        // 0..2+ before the mod
  GF61 dsum = modM61q(u[12] + u[11] + u[10], -2);       // the sum of the differences:  3 (1-..3+) - 2 = 1-..7+ before the mod
  dsum = modM61q(dsum + u[9] + u[8], 0);                // 2-..7+ before the mod
  dsum = dsum + u[7];                                   // 1-..4+, left unreduced:  it is only multiplied
  GF61q sbase = mulq(dsum, S2, false);                  // s2 * dsum

  GF61q tmp213a = cbase;
  GF61q tmp213b = sbase;
  tmp213a = madq(u[1], C1_C5, tmp213a);
  tmp213b = madq(u[12], S1_S2, tmp213b, false);
  tmp213a = madq(u[2], C2_C5, tmp213a);
  tmp213a = madq(u[3], C3_C5, tmp213a);
  tmp213b = madq(u[10], S3_S2, tmp213b, false);
  tmp213a = madq(u[4], C4_C5, tmp213a);
  tmp213b = madq(u[9], S4_S2, tmp213b, false);
  tmp213b = madq(u[8], S5_S2, tmp213b, false);
  tmp213a = madq(u[6], C6_C5, tmp213a);
  tmp213b = madq(u[7], S6_S2, tmp213b, false);
  GF61 pc1 = weakModM61q(tmp213a, 4), qs1 = weakModM61q(tmp213b, 8);   // below 5 M61 and 3 M61
  GF61 y1 = modM61q(pc1 + qs1, 0), y12 = modM61q(pc1 - qs1, 3);   // below 8 M61 before the mods

  GF61q tmp312a = cbase;
  GF61q tmp312b = sbase;
  tmp312a = madq(u[1], C2_C5, tmp312a);
  tmp312a = madq(u[2], C4_C5, tmp312a);
  tmp312b = madq(u[11], S4_S2, tmp312b, false);
  tmp312a = madq(u[3], C6_C5, tmp312a);
  tmp312b = madq(u[10], S6_S2, tmp312b, false);
  tmp312b = madq(u[9], NS5_S2, tmp312b, false);
  tmp312a = madq(u[5], C3_C5, tmp312a);
  tmp312b = madq(u[8], NS3_S2, tmp312b, false);
  tmp312a = madq(u[6], C1_C5, tmp312a);
  tmp312b = madq(u[7], NS1_S2, tmp312b, false);
  GF61 pc2 = weakModM61q(tmp312a, 4), qs2 = weakModM61q(tmp312b, 8);   // below 5 M61 and 3 M61
  GF61 y2 = modM61q(pc2 + qs2, 0), y11 = modM61q(pc2 - qs2, 3);   // below 8 M61 before the mods

  GF61q tmp411a = cbase;
  GF61q tmp411b = sbase;
  tmp411a = madq(u[1], C3_C5, tmp411a);
  tmp411b = madq(u[12], S3_S2, tmp411b, false);
  tmp411a = madq(u[2], C6_C5, tmp411a);
  tmp411b = madq(u[11], S6_S2, tmp411b, false);
  tmp411a = madq(u[3], C4_C5, tmp411a);
  tmp411b = madq(u[10], NS4_S2, tmp411b, false);
  tmp411a = madq(u[4], C1_C5, tmp411a);
  tmp411b = madq(u[9], NS1_S2, tmp411b, false);
  tmp411a = madq(u[5], C2_C5, tmp411a);
  tmp411b = madq(u[7], S5_S2, tmp411b, false);
  GF61 pc3 = weakModM61q(tmp411a, 4), qs3 = weakModM61q(tmp411b, 8);   // below 5 M61 and 3 M61
  GF61 y3 = modM61q(pc3 + qs3, 0), y10 = modM61q(pc3 - qs3, 3);   // below 8 M61 before the mods

  GF61q tmp510a = cbase;
  GF61q tmp510b = sbase;
  tmp510a = madq(u[1], C4_C5, tmp510a);
  tmp510b = madq(u[12], NS4_S2, tmp510b, false);
  tmp510b = madq(u[11], S5_S2, tmp510b, false);
  tmp510a = madq(u[3], C1_C5, tmp510a);
  tmp510b = madq(u[10], S1_S2, tmp510b, false);
  tmp510a = madq(u[4], C3_C5, tmp510a);
  tmp510b = madq(u[9], NS3_S2, tmp510b, false);
  tmp510a = madq(u[5], C6_C5, tmp510a);
  tmp510b = madq(u[8], S6_S2, tmp510b, false);
  tmp510a = madq(u[6], C2_C5, tmp510a);
  GF61 pc4 = weakModM61q(tmp510a, 4), qs4 = weakModM61q(tmp510b, 8);   // below 5 M61 and 3 M61
  GF61 y9 = modM61q(pc4 + qs4, 0), y4 = modM61q(pc4 - qs4, 3);   // below 8 M61 before the mods  (sines negated)

  GF61q tmp69a = cbase;
  GF61q tmp69b = sbase;
  tmp69b = madq(u[12], S5_S2, tmp69b, false);
  tmp69a = madq(u[2], C3_C5, tmp69a);
  tmp69b = madq(u[11], NS3_S2, tmp69b, false);
  tmp69a = madq(u[3], C2_C5, tmp69a);
  tmp69a = madq(u[4], C6_C5, tmp69a);
  tmp69b = madq(u[9], NS6_S2, tmp69b, false);
  tmp69a = madq(u[5], C1_C5, tmp69a);
  tmp69b = madq(u[8], NS1_S2, tmp69b, false);
  tmp69a = madq(u[6], C4_C5, tmp69a);
  tmp69b = madq(u[7], S4_S2, tmp69b, false);
  GF61 pc5 = weakModM61q(tmp69a, 4), qs5 = weakModM61q(tmp69b, 8);   // below 5 M61 and 3 M61
  GF61 y5 = modM61q(pc5 + qs5, 0), y8 = modM61q(pc5 - qs5, 3);   // below 8 M61 before the mods

  GF61q tmp78a = cbase;
  GF61q tmp78b = sbase;
  tmp78a = madq(u[1], C6_C5, tmp78a);
  tmp78b = madq(u[12], NS6_S2, tmp78b, false);
  tmp78a = madq(u[2], C1_C5, tmp78a);
  tmp78b = madq(u[11], S1_S2, tmp78b, false);
  tmp78b = madq(u[10], NS5_S2, tmp78b, false);
  tmp78a = madq(u[4], C2_C5, tmp78a);
  tmp78a = madq(u[5], C4_C5, tmp78a);
  tmp78b = madq(u[8], NS4_S2, tmp78b, false);
  tmp78a = madq(u[6], C3_C5, tmp78a);
  tmp78b = madq(u[7], S3_S2, tmp78b, false);
  GF61 pc6 = weakModM61q(tmp78a, 4), qs6 = weakModM61q(tmp78b, 8);   // below 5 M61 and 3 M61
  GF61 y7 = modM61q(pc6 + qs6, 0), y6 = modM61q(pc6 - qs6, 3);   // below 8 M61 before the mods  (sines negated)

  u[1] = y1; u[12] = y12;
  u[2] = y2; u[11] = y11;
  u[3] = y3; u[10] = y10;
  u[4] = y4; u[9] = y9;
  u[5] = y5; u[8] = y8;
  u[6] = y6; u[7] = y7;
}

#endif
