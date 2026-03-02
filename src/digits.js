/**
 * Digit decomposition and polynomial evaluation.
 * All functions accept both number and bigint inputs.
 */

/**
 * Little-endian digit decomposition: n = sum(d[i] * base^i).
 * @param {number|bigint} n
 * @param {number} base
 * @returns {number[]}
 */
export function toDigits(n, base = 2) {
  n = BigInt(n);
  if (n < 0n) throw new RangeError(`toDigits requires n >= 0, got ${n}`);
  if (n === 0n) return [0];
  const digits = [];
  const b = BigInt(base);
  while (n > 0n) {
    digits.push(Number(n % b));
    n = n / b;
  }
  return digits;
}

/**
 * Reconstruct integer from little-endian digits.
 * @param {number[]} digits
 * @param {number} base
 * @returns {bigint}
 */
export function fromDigits(digits, base = 2) {
  let n = 0n;
  const b = BigInt(base);
  for (let i = digits.length - 1; i >= 0; i--) {
    n = n * b + BigInt(digits[i]);
  }
  return n;
}

/**
 * MSB-first binary digits.
 * @param {number|bigint} n
 * @returns {number[]}
 */
export function toBitsMsb(n) {
  n = BigInt(n);
  if (n === 0n) return [0];
  const bits = [];
  while (n > 0n) {
    bits.push(Number(n & 1n));
    n >>= 1n;
  }
  bits.reverse();
  return bits;
}

/**
 * Evaluate polynomial (little-endian coefficients) at x using regular numbers.
 * Suitable for small polynomials. For large values, use evalPolyBig.
 * @param {number[]} coeffs
 * @param {number} x
 * @returns {number}
 */
export function evalPoly(coeffs, x) {
  if (coeffs.length === 0) return 0;
  let result = coeffs[coeffs.length - 1];
  for (let i = coeffs.length - 2; i >= 0; i--) {
    result = result * x + coeffs[i];
  }
  return result;
}

/**
 * Evaluate polynomial at x using BigInt arithmetic (arbitrary precision).
 * @param {number[]} coeffs - little-endian coefficients
 * @param {number|bigint} x
 * @returns {bigint}
 */
export function evalPolyBig(coeffs, x) {
  x = BigInt(x);
  if (coeffs.length === 0) return 0n;
  let result = BigInt(coeffs[coeffs.length - 1]);
  for (let i = coeffs.length - 2; i >= 0; i--) {
    result = result * x + BigInt(coeffs[i]);
  }
  return result;
}

/**
 * Evaluate polynomial mod m using BigInt for correctness.
 * @param {number[]} coeffs
 * @param {number|bigint} x
 * @param {number|bigint} mod
 * @returns {bigint}
 */
export function evalPolyMod(coeffs, x, mod) {
  x = BigInt(x);
  mod = BigInt(mod);
  let val = 0n;
  let xp = 1n;
  for (const c of coeffs) {
    val = (val + BigInt(c) * xp) % mod;
    xp = (xp * x) % mod;
  }
  return ((val % mod) + mod) % mod;
}
