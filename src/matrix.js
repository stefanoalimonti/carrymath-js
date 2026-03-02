/**
 * Companion matrix, spectral determinant, and carry product (array-based).
 */

import { carryChainWithConv, carryDifference, carryPolynomial, convolution } from "./carry.js";
import { toDigits } from "./digits.js";
import { randomSemiprimeExact } from "./primes.js";

/**
 * Build companion matrix from polynomial coefficients.
 * Returns a 2D array.
 * @param {number[]} coeffs - little-endian polynomial coefficients
 * @returns {number[][]}
 */
export function companionMatrix(coeffs) {
  const D = coeffs.length - 1;
  if (D <= 0) return [[0]];
  const lead = coeffs[D];
  const M = Array.from({ length: D }, () => new Array(D).fill(0));
  for (let i = 0; i < D; i++) {
    M[0][i] = -coeffs[D - 1 - i] / lead;
  }
  for (let i = 1; i < D; i++) {
    M[i][i - 1] = 1;
  }
  return M;
}

/**
 * Q(x) = C(x)/(x - base) via synthetic division.
 * @param {number[]} carryPoly
 * @param {number} base
 * @returns {number[]}
 */
export function quotientPolynomial(carryPoly, base = 2) {
  const n = carryPoly.length;
  if (n <= 1) return [0];
  const q = new Array(n - 1).fill(0);
  q[n - 2] = carryPoly[n - 1];
  for (let i = n - 2; i > 0; i--) {
    q[i - 1] = carryPoly[i] + base * q[i];
  }
  const remainder = carryPoly[0] + base * q[0];
  if (remainder !== 0) {
    throw new Error(`Polynomial not divisible by (x - ${base}); remainder = ${remainder}`);
  }
  return q;
}

/**
 * Build companion matrix from a semiprime factorization.
 * @param {number} p
 * @param {number} q
 * @param {number} base
 * @param {boolean} useQuotient
 * @returns {number[][]}
 */
export function companionFromSemiprime(p, q, base = 2, useQuotient = true) {
  const cp = useQuotient ? carryPolynomial(p, q, base) : carryDifference(p, q, base);
  return companionMatrix(cp);
}

// --- Complex number helpers for spectral computation ---

function _cMul(a, b) {
  return [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
}
function _cSub(a, b) {
  return [a[0] - b[0], a[1] - b[1]];
}
function _cDiv(a, b) {
  const d = b[0] * b[0] + b[1] * b[1];
  return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d];
}
function _cAbs(a) {
  return Math.sqrt(a[0] * a[0] + a[1] * a[1]);
}

function _complexDet(matrix) {
  const n = matrix.length;
  const M = matrix.map((row) => row.map((c) => [c[0], c[1]]));
  let det = [1, 0];
  for (let col = 0; col < n; col++) {
    let maxVal = _cAbs(M[col][col]);
    let maxRow = col;
    for (let row = col + 1; row < n; row++) {
      const v = _cAbs(M[row][col]);
      if (v > maxVal) {
        maxVal = v;
        maxRow = row;
      }
    }
    if (maxRow !== col) {
      [M[col], M[maxRow]] = [M[maxRow], M[col]];
      det = _cMul(det, [-1, 0]);
    }
    if (maxVal < 1e-15) return [0, 0];
    det = _cMul(det, M[col][col]);
    for (let row = col + 1; row < n; row++) {
      const factor = _cDiv(M[row][col], M[col][col]);
      for (let j = col; j < n; j++) {
        M[row][j] = _cSub(M[row][j], _cMul(factor, M[col][j]));
      }
    }
  }
  return det;
}

/**
 * Compute |det(I - M / prime^s)|.
 * @param {number[][]} M - companion matrix
 * @param {number} prime
 * @param {number|{re:number,im:number}} s - complex parameter
 * @param {boolean} [returnComplex=false]
 * @returns {number|{re:number,im:number}}
 */
export function spectralDet(M, prime, s, returnComplex = false) {
  const D = M.length;
  const re = typeof s === "object" ? s.re : s;
  const im = typeof s === "object" ? s.im : 0;
  const logP = Math.log(prime);
  const mag = Math.pow(prime, re);
  const ps = [mag * Math.cos(im * logP), mag * Math.sin(im * logP)];

  const A = Array.from({ length: D }, (_, i) =>
    Array.from({ length: D }, (_, j) => {
      const entry = _cDiv([M[i][j], 0], ps);
      return i === j ? _cSub([1, 0], entry) : _cSub([0, 0], entry);
    }),
  );

  const det = _complexDet(A);
  return returnComplex ? { re: det[0], im: det[1] } : _cAbs(det);
}

/**
 * Averaged carry product Z_carry(s) = prod_l <|det(I - M_l/l^s)|>.
 * @param {number} N - target integer (for bit-length reference)
 * @param {number|{re:number,im:number}} s
 * @param {number[]} primes - list of primes l
 * @param {number} [base=2]
 * @param {number} [nSamples=50]
 * @returns {number}
 */
export function carryProduct(N, s, primes, base = 2, nSamples = 50) {
  const Nbig = BigInt(N);
  let bits = 0;
  let tmp = Nbig;
  while (tmp > 0n) {
    bits++;
    tmp >>= 1n;
  }

  let Z = 1.0;
  for (const pVal of primes) {
    let detSum = 0;
    let count = 0;
    for (let i = 0; i < nSamples; i++) {
      const result = randomSemiprimeExact(bits);
      if (result === null) continue;
      try {
        const rp = result.p <= Number.MAX_SAFE_INTEGER ? Number(result.p) : result.p;
        const rq = result.q <= Number.MAX_SAFE_INTEGER ? Number(result.q) : result.q;
        const M = companionFromSemiprime(rp, rq, base);
        detSum += spectralDet(M, pVal, s);
        count++;
      } catch {
        continue;
      }
    }
    if (count > 0) Z *= detSum / count;
  }
  return Z;
}

/**
 * Row of the modular multiplication table.
 * @param {number} N - modulus
 * @param {number} row - multiplier
 * @param {number} [width] - columns (default: N)
 * @returns {number[]}
 */
export function modularMatrixRow(N, row, width = null) {
  if (width === null) width = N;
  return Array.from({ length: width }, (_, k) => (row * k) % N);
}

/**
 * One-shot: semiprime factorization to sorted eigenvalues.
 * Uses QR-like iteration (pure JS, no numpy).
 * @param {number} p
 * @param {number} q
 * @param {number} [base=2]
 * @param {boolean} [useQuotient=true]
 * @returns {Array<{re: number, im: number}>} eigenvalues sorted by descending magnitude
 */
export function spectralEigenvalues(p, q, base = 2, useQuotient = true) {
  const M = companionFromSemiprime(p, q, base, useQuotient);
  const eigs = _eigenvaluesCompanion(M);
  eigs.sort((a, b) => _cAbs([b.re, b.im]) - _cAbs([a.re, a.im]));
  return eigs;
}

function _eigenvaluesCompanion(M) {
  const n = M.length;
  if (n === 1) return [{ re: M[0][0], im: 0 }];
  const coeffs = [1];
  for (let i = 0; i < n; i++) coeffs.push(-M[0][n - 1 - i]);
  return _polyRootsNumerical(coeffs);
}

function _polyRootsNumerical(coeffs) {
  const n = coeffs.length - 1;
  if (n <= 0) return [];
  if (n === 1) return [{ re: -coeffs[1] / coeffs[0], im: 0 }];
  if (n === 2) {
    const a = coeffs[0],
      b = coeffs[1],
      c = coeffs[2];
    const disc = b * b - 4 * a * c;
    if (disc >= 0) {
      const sq = Math.sqrt(disc);
      return [
        { re: (-b + sq) / (2 * a), im: 0 },
        { re: (-b - sq) / (2 * a), im: 0 },
      ];
    }
    const sq = Math.sqrt(-disc);
    return [
      { re: -b / (2 * a), im: sq / (2 * a) },
      { re: -b / (2 * a), im: -sq / (2 * a) },
    ];
  }
  const roots = [];
  const maxIter = 100;
  let currentCoeffs = [...coeffs];
  for (let r = 0; r < n; r++) {
    let x = [0.4, 0.9];
    for (let iter = 0; iter < maxIter; iter++) {
      const [fRe, fIm] = _polyEvalComplex(currentCoeffs, x);
      const [dRe, dIm] = _polyDerivEvalComplex(currentCoeffs, x);
      const dMag = dRe * dRe + dIm * dIm;
      if (dMag < 1e-30) break;
      const step = _cDiv([fRe, fIm], [dRe, dIm]);
      x = _cSub(x, step);
      if (_cAbs([fRe, fIm]) < 1e-12) break;
    }
    if (Math.abs(x[1]) < 1e-10) x[1] = 0;
    roots.push({ re: x[0], im: x[1] });
    currentCoeffs = _polyDeflate(currentCoeffs, x);
  }
  return roots;
}

function _polyEvalComplex(coeffs, z) {
  let re = coeffs[0],
    im = 0;
  for (let i = 1; i < coeffs.length; i++) {
    const [nre, nim] = _cMul([re, im], z);
    re = nre + coeffs[i];
    im = nim;
  }
  return [re, im];
}

function _polyDerivEvalComplex(coeffs, z) {
  const n = coeffs.length - 1;
  if (n === 0) return [0, 0];
  let re = coeffs[0] * n,
    im = 0;
  for (let i = 1; i < n; i++) {
    const [nre, nim] = _cMul([re, im], z);
    re = nre + coeffs[i] * (n - i);
    im = nim;
  }
  return [re, im];
}

function _polyDeflate(coeffs, root) {
  const n = coeffs.length - 1;
  const result = [coeffs[0]];
  for (let i = 1; i < n; i++) {
    const [re, im] = _cMul([result[i - 1], 0], root);
    result.push(coeffs[i] + re);
  }
  return result;
}

/**
 * Complete carry analysis bundle.
 * @param {number} p
 * @param {number} q
 * @param {number} [base=2]
 * @returns {object}
 */
export function carryAnalysis(p, q, base = 2) {
  const N = p * q;
  const g = toDigits(p, base);
  const h = toDigits(q, base);
  const f = toDigits(N, base);
  const { carries, convs } = carryChainWithConv(g, h, base);
  const cp = carryDifference(p, q, base);
  const M = companionFromSemiprime(p, q, base);
  const eigs = spectralEigenvalues(p, q, base);
  const rMax = eigs.length > 0 ? _cAbs([eigs[0].re, eigs[0].im]) : 0;

  return {
    N,
    p,
    q,
    g,
    h,
    f,
    carries,
    convolutions: convs,
    carryPoly: cp,
    companion: M,
    eigenvalues: eigs,
    spectralRadius: rMax,
    traceAnomaly: carries.length >= 2 ? carries[carries.length - 2] : 0,
  };
}
