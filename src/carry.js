/**
 * Carry chain computation for positional multiplication.
 *
 * All arithmetic uses BigInt internally for arbitrary-precision safety.
 * Digit arrays are number[] (digits are always small: 0..base-1).
 * Output arrays are number[] (carries and convolution sums are converted
 * back to Number since they are always small relative to the input).
 */

import { toDigits } from "./digits.js";

/**
 * Convolution sum at position j: sum_{i=0}^{j} g[i] * h[j-i].
 * Accumulates in BigInt; returns Number.
 * @param {number[]} g
 * @param {number[]} h
 * @param {number} j
 * @returns {number}
 */
export function convAt(g, h, j) {
  let s = 0n;
  for (let i = 0; i <= j; i++) {
    if (i < g.length && j - i < h.length) {
      s += BigInt(g[i]) * BigInt(h[j - i]);
    }
  }
  return Number(s);
}

/**
 * Full convolution of two digit sequences.
 * @param {number[]} g
 * @param {number[]} h
 * @returns {number[]}
 */
export function convolution(g, h) {
  const n = g.length + h.length - 1;
  const result = new Array(n).fill(0n);
  for (let i = 0; i < g.length; i++) {
    const gi = BigInt(g[i]);
    for (let j = 0; j < h.length; j++) {
      result[i + j] += gi * BigInt(h[j]);
    }
  }
  return result.map(Number);
}

/**
 * Compute the carry chain for positional multiplication.
 * Uses BigInt internally for exact intermediate arithmetic.
 * @param {number[]} g - digits of first factor
 * @param {number[]} h - digits of second factor
 * @param {number} base
 * @param {number} [length] - positions to compute
 * @returns {number[]} carries where carries[0] = 0
 */
export function carryChain(g, h, base = 2, length = null) {
  if (length === null) length = g.length + h.length - 1;
  const bb = BigInt(base);
  let carry = 0n;
  const carries = [0];
  for (let j = 0; j < length; j++) {
    let cv = 0n;
    for (let i = 0; i <= j; i++) {
      if (i < g.length && j - i < h.length) {
        cv += BigInt(g[i]) * BigInt(h[j - i]);
      }
    }
    carry = (cv + carry) / bb;
    carries.push(Number(carry));
  }
  return carries;
}

/**
 * Compute carry chain AND convolution sums simultaneously.
 * Uses BigInt internally for exact intermediate arithmetic.
 * @param {number[]} g
 * @param {number[]} h
 * @param {number} base
 * @returns {{ carries: number[], convs: number[] }}
 */
export function carryChainWithConv(g, h, base = 2, length = null) {
  if (length === null) length = g.length + h.length - 1;
  const bb = BigInt(base);
  let carry = 0n;
  const carries = [0];
  const convs = [];
  for (let j = 0; j < length; j++) {
    let cv = 0n;
    for (let i = 0; i <= j; i++) {
      if (i < g.length && j - i < h.length) {
        cv += BigInt(g[i]) * BigInt(h[j - i]);
      }
    }
    convs.push(Number(cv));
    carry = (cv + carry) / bb;
    carries.push(Number(carry));
  }
  return { carries, convs };
}

/**
 * Raw difference d(x) = G(x)*H(x) - F(x) = (x - base) * Q(x).
 * @param {number|bigint} p
 * @param {number|bigint} q
 * @param {number} base
 * @returns {number[]} little-endian coefficients of d(x)
 */
export function carryDifference(p, q, base = 2) {
  const pb = BigInt(p);
  const qb = BigInt(q);
  const nb = pb * qb;
  const gd = toDigits(pb, base);
  const hd = toDigits(qb, base);
  const fd = toDigits(nb, base);
  const conv = convolution(gd, hd);
  const mx = Math.max(conv.length, fd.length);
  const diff = [];
  for (let i = 0; i < mx; i++) {
    const gi = i < conv.length ? conv[i] : 0;
    const fi = i < fd.length ? fd[i] : 0;
    diff.push(gi - fi);
  }
  while (diff.length > 1 && diff[diff.length - 1] === 0) diff.pop();
  return diff;
}

/**
 * Carry polynomial Q(x) = d(x) / (x - base), where d(x) = G(x)*H(x) - F(x).
 * Uses BigInt internally for arbitrary precision with large numbers.
 * @param {number|bigint} p
 * @param {number|bigint} q
 * @param {number} base
 * @returns {number[]} little-endian coefficients of Q(x)
 */
export function carryPolynomial(p, q, base = 2) {
  const diff = carryDifference(p, q, base);
  const m = diff.length;
  if (m <= 1) return [0];
  const c = new Array(m - 1).fill(0);
  c[m - 2] = diff[m - 1];
  for (let i = m - 2; i > 0; i--) {
    c[i - 1] = diff[i] + base * c[i];
  }
  const remainder = diff[0] + base * c[0];
  if (remainder !== 0) {
    throw new Error(
      `Synthetic division remainder is ${remainder} (expected 0). ` +
        `Input: p=${p}, q=${q}, base=${base}`,
    );
  }
  return c;
}

/**
 * Carry polynomial as explicit carry values c_0, c_1, ..., c_D.
 * @param {number|bigint} p
 * @param {number|bigint} q
 * @param {number} base
 * @returns {number[]}
 */
export function carryPolynomialCoeffs(p, q, base = 2) {
  const gd = toDigits(p, base);
  const hd = toDigits(q, base);
  return carryChain(gd, hd, base);
}

/** OOP interface for carry chain analysis. */
export class CarryChain {
  /**
   * @param {number[]} g - digit sequence
   * @param {number[]} h - digit sequence
   * @param {number} base
   */
  constructor(g, h, base = 2) {
    this.g = [...g];
    this.h = [...h];
    this.base = base;
    this._carries = null;
    this._convs = null;
  }

  _compute() {
    if (this._carries !== null) return;
    const result = carryChainWithConv(this.g, this.h, this.base);
    this._carries = result.carries;
    this._convs = result.convs;
  }

  get carries() {
    this._compute();
    return this._carries;
  }
  get convolutions() {
    this._compute();
    return this._convs;
  }
  get D() {
    return this.g.length + this.h.length - 1;
  }

  get total() {
    return this.convolutions.map((v, i) => v + this.carries[i]);
  }

  get productDigits() {
    const digits = this.total.map((t) => t % this.base);
    let final = this.carries[this.carries.length - 1];
    while (final > 0) {
      digits.push(final % this.base);
      final = Math.floor(final / this.base);
    }
    return digits;
  }

  traceAnomaly() {
    return this.carries.length >= 2 ? this.carries[this.carries.length - 2] : 0;
  }

  /**
   * Create CarryChain from two integers (number or bigint).
   */
  static fromIntegers(p, q, base = 2) {
    return new CarryChain(toDigits(p, base), toDigits(q, base), base);
  }
}
