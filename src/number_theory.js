/**
 * Number-theoretic utilities: totient, primitive roots, Legendre symbol, characters.
 */

import { evalPolyMod } from "./digits.js";

/**
 * Euler's totient function phi(n).
 * @param {number} n
 * @returns {number}
 */
export function eulerTotient(n) {
  let result = n;
  let temp = n;
  let p = 2;
  while (p * p <= temp) {
    if (temp % p === 0) {
      while (temp % p === 0) temp = Math.floor(temp / p);
      result -= Math.floor(result / p);
    }
    p++;
  }
  if (temp > 1) result -= Math.floor(result / temp);
  return result;
}

function _gcd(a, b) {
  while (b) {
    [a, b] = [b, a % b];
  }
  return a;
}

/**
 * Order of a in (Z/nZ)*. Returns 0 if gcd(a,n) > 1.
 * @param {number} a
 * @param {number} n
 * @returns {number}
 */
export function multiplicativeOrder(a, n) {
  if (_gcd(a % n, n) > 1) return 0;
  let order = 1;
  let cur = a % n;
  while (cur !== 1) {
    cur = (cur * a) % n;
    order++;
    if (order > n) return 0;
  }
  return order;
}

/**
 * Find the smallest primitive root mod prime p.
 * @param {number} p
 * @returns {number|null}
 */
export function primitiveRoot(p) {
  if (p === 2) return 1;
  const phi = p - 1;
  const factors = new Set();
  let n = phi;
  let d = 2;
  while (d * d <= n) {
    while (n % d === 0) {
      factors.add(d);
      n = Math.floor(n / d);
    }
    d++;
  }
  if (n > 1) factors.add(n);

  for (let g = 2; g < p; g++) {
    let ok = true;
    for (const f of factors) {
      if (_modPow(g, Math.floor(phi / f), p) === 1) {
        ok = false;
        break;
      }
    }
    if (ok) return g;
  }
  return null;
}

function _modPow(base, exp, mod) {
  let result = 1;
  base = base % mod;
  while (exp > 0) {
    if (exp & 1) result = (result * base) % mod;
    exp >>= 1;
    base = (base * base) % mod;
  }
  return result;
}

/**
 * Legendre symbol (a/p) for odd prime p.
 * @param {number} a
 * @param {number} p
 * @returns {number} 0, 1, or -1
 */
export function legendreSymbol(a, p) {
  a = ((a % p) + p) % p;
  if (a === 0) return 0;
  return _modPow(a, (p - 1) / 2, p) === 1 ? 1 : -1;
}

/**
 * Baby-step giant-step discrete log: find k such that g^k = x mod p.
 * @param {number} x
 * @param {number} g
 * @param {number} p
 * @returns {number|null}
 */
export function discreteLog(x, g, p) {
  if (x % p === 0) return null;
  x = ((x % p) + p) % p;
  const n = p - 1;
  const m = Math.floor(Math.sqrt(n)) + 1;
  const table = new Map();
  let power = 1;
  for (let j = 0; j < m; j++) {
    table.set(power, j);
    power = (power * g) % p;
  }
  const factor = _modPow(g, n - m, p);
  let gamma = x;
  for (let i = 0; i < m; i++) {
    if (table.has(gamma)) return (i * m + table.get(gamma)) % n;
    gamma = (gamma * factor) % p;
  }
  return null;
}

/**
 * Build Dirichlet character table for prime p.
 * @param {number} p
 * @returns {{ g: number, logTable: Map<number, number>, phi: number }}
 */
export function buildCharacterTable(p) {
  const g = primitiveRoot(p);
  if (g === null) throw new Error(`No primitive root for p=${p}`);
  const phi = p - 1;
  const logTable = new Map();
  let power = 1;
  for (let k = 0; k < phi; k++) {
    logTable.set(power, k);
    power = (power * g) % p;
  }
  return { g, logTable, phi };
}

/**
 * All roots of polynomial (little-endian coeffs) in Z/mZ.
 * @param {number[]} coeffs
 * @param {number} m
 * @returns {Set<number>}
 */
export function polyRootsMod(coeffs, m) {
  const roots = new Set();
  for (let x = 0; x < m; x++) {
    if (Number(evalPolyMod(coeffs, x, m)) === 0) roots.add(x);
  }
  return roots;
}
