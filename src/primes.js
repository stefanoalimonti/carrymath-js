/**
 * Primality testing and prime generation.
 */

import { webcrypto } from "node:crypto";
const cryptoObj = typeof crypto !== "undefined" ? crypto : webcrypto;

/**
 * Modular exponentiation: base^exp mod mod.
 * @param {bigint} base
 * @param {bigint} exp
 * @param {bigint} mod
 * @returns {bigint}
 */
function modPow(base, exp, mod) {
  let result = 1n;
  base = base % mod;
  while (exp > 0n) {
    if (exp & 1n) result = (result * base) % mod;
    exp >>= 1n;
    base = (base * base) % mod;
  }
  return result;
}

/**
 * Miller-Rabin primality test.
 * @param {number|bigint} n
 * @param {number} rounds
 * @returns {boolean}
 */
export function isPrime(n, rounds = 20) {
  n = BigInt(n);
  if (n < 2n) return false;
  if (n < 4n) return true;
  if (n % 2n === 0n) return false;

  let r = 0n;
  let d = n - 1n;
  while (d % 2n === 0n) {
    r++;
    d /= 2n;
  }

  for (let i = 0; i < rounds; i++) {
    const range = n - 3n;
    const aBytes = new Uint8Array(8);
    cryptoObj.getRandomValues(aBytes);
    let a = 2n;
    for (const b of aBytes) a = a * 256n + BigInt(b);
    a = (a % range) + 2n;

    let x = modPow(a, d, n);
    if (x === 1n || x === n - 1n) continue;

    let found = false;
    for (let j = 0n; j < r - 1n; j++) {
      x = modPow(x, 2n, n);
      if (x === n - 1n) {
        found = true;
        break;
      }
    }
    if (!found) return false;
  }
  return true;
}

/**
 * Sieve of Eratosthenes.
 * @param {number} limit
 * @returns {number[]}
 */
export function sieve(limit) {
  if (limit < 2) return [];
  const isP = new Uint8Array(limit + 1).fill(1);
  isP[0] = isP[1] = 0;
  for (let i = 2; i * i <= limit; i++) {
    if (isP[i]) {
      for (let j = i * i; j <= limit; j += i) isP[j] = 0;
    }
  }
  return Array.from(isP).reduce((acc, v, i) => {
    if (v) acc.push(i);
    return acc;
  }, []);
}

/**
 * Generate a random prime with approximately `bits` bits.
 * @param {number} bits
 * @returns {bigint}
 */
export function randomPrime(bits) {
  while (true) {
    const bytes = new Uint8Array(Math.ceil(bits / 8));
    cryptoObj.getRandomValues(bytes);
    let n = 0n;
    for (const b of bytes) n = (n << 8n) | BigInt(b);
    n |= (1n << BigInt(bits - 1)) | 1n;
    n &= (1n << BigInt(bits)) - 1n;
    if (isPrime(n)) return n;
  }
}

/**
 * Generate a random prime in [lo, hi).
 * @param {number|bigint} lo
 * @param {number|bigint} hi
 * @returns {bigint}
 */
export function randomPrimeRange(lo, hi) {
  lo = BigInt(lo);
  hi = BigInt(hi);
  if (lo % 2n === 0n) lo |= 1n;
  const range = (hi - lo) / 2n;
  while (true) {
    const bytes = new Uint8Array(8);
    cryptoObj.getRandomValues(bytes);
    let r = 0n;
    for (const b of bytes) r = (r << 8n) | BigInt(b);
    const n = lo + ((r < 0n ? -r : r) % range) * 2n;
    if (n >= lo && n < hi && isPrime(n)) return n;
  }
}

function _bitLength(n) {
  if (n === 0n) return 0;
  let bits = 0;
  while (n > 0n) {
    bits++;
    n >>= 1n;
  }
  return bits;
}

/**
 * Generate a random semiprime N = p*q with `bits` total bits.
 * @param {number} bits
 * @param {boolean} [balanced=true]
 * @returns {{ N: bigint, p: bigint, q: bigint }}
 */
export function randomSemiprime(bits, balanced = true) {
  const half = Math.floor(bits / 2);
  let p, q;
  if (balanced) {
    p = randomPrime(half);
    q = randomPrime(bits - half);
  } else {
    const bytes = new Uint8Array(1);
    cryptoObj.getRandomValues(bytes);
    const pBits = Math.max(2, Math.floor(bits / 4) + (bytes[0] % Math.floor(bits / 2)));
    p = randomPrime(pBits);
    q = randomPrime(bits - pBits);
  }
  if (p > q) [p, q] = [q, p];
  return { N: p * q, p, q };
}

/**
 * Generate semiprime with EXACTLY `bits` bits. Returns null if unlucky.
 * @param {number} bits
 * @returns {{ N: bigint, p: bigint, q: bigint }|null}
 */
export function randomSemiprimeExact(bits) {
  for (let i = 0; i < 100; i++) {
    const result = randomSemiprime(bits);
    if (_bitLength(result.N) === bits) return result;
  }
  return null;
}
