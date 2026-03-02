# carrymath (JavaScript)

A JavaScript library for studying the carry chain arising from positional integer multiplication.

Full-parity port of [carrymath-py](https://github.com/stefanoalimonti/carrymath-py) — provides carry polynomials, companion matrices, spectral determinants, exact enumeration, covariance computation, BFS entropy profiling, and number-theoretic utilities with arbitrary-precision BigInt support.

## Installation

```bash
npm install   # or link locally
```

Requires Node.js ≥ 18.

## Quick Start

```javascript
import { CarryChain, carryPolynomial, toDigits, evalPolyBig, fromDigits } from 'carrymath';

// Carry chain for 13 × 11 = 143 (base 2, little-endian digits)
const cc = CarryChain.fromIntegers(13, 11);
console.log(cc.carries);       // [0, 0, 0, 0, 1, 1, 1, 1]
console.log(cc.convolutions);  // [1, 1, 1, 3, 1, 1, 1]
console.log(cc.traceAnomaly()); // 1

// Verify the CRT: P(x)*Q(x) = F(x) + (x-2)*C(x)
const cp = carryPolynomial(13, 11);
const gd = toDigits(13), hd = toDigits(11), fd = toDigits(143n);
const x = 10n;
const lhs = evalPolyBig(gd, x) * evalPolyBig(hd, x);
const rhs = evalPolyBig(fd, x) + (x - 2n) * evalPolyBig(cp, x);
console.log(lhs === rhs);  // true
```

## Modules

### `digits`
Digit decomposition and polynomial evaluation. All functions accept both `number` and `bigint` inputs.

| Function | Description |
|----------|-------------|
| `toDigits(n, base=2)` | Little-endian digit decomposition |
| `fromDigits(digits, base=2)` | Reconstruct integer (returns `bigint`) |
| `toBitsMsb(n)` | MSB-first binary digits |
| `evalPoly(coeffs, x)` | Evaluate polynomial (Horner's, `number`) |
| `evalPolyBig(coeffs, x)` | Evaluate polynomial (`bigint`, arbitrary precision) |
| `evalPolyMod(coeffs, x, mod)` | Evaluate polynomial mod m (`bigint`) |

### `primes`
Primality testing and prime/semiprime generation using `crypto.getRandomValues`.

| Function | Description |
|----------|-------------|
| `isPrime(n, rounds=20)` | Miller-Rabin primality test (probabilistic) |
| `sieve(limit)` | Sieve of Eratosthenes |
| `randomPrime(bits)` | Random prime with given bit length |
| `randomPrimeRange(lo, hi)` | Random prime in [lo, hi) |
| `randomSemiprime(bits)` | Random semiprime N=pq |
| `randomSemiprimeExact(bits)` | Semiprime with exact bit count |

### `carry`
Core carry chain computation.

| Function/Class | Description |
|----------------|-------------|
| `convAt(g, h, j)` | Convolution sum at position j |
| `convolution(g, h)` | Full polynomial convolution |
| `carryChain(g, h, base=2)` | Compute full carry chain |
| `carryChainWithConv(g, h)` | Carries + convolution sums |
| `carryDifference(p, q, base=2)` | Raw difference d(x) = (x-b)C(x) |
| `carryPolynomial(p, q, base=2)` | C(x) via CRT: P(x)Q(x) = F(x) + (x-b)C(x) |
| `carryPolynomialCoeffs(p, q)` | Carry values c_0, c_1, ..., c_D |
| `CarryChain` | OOP carry chain with lazy caching |

### `matrix`
Companion matrix, spectral determinant, and carry analysis.

| Function | Description |
|----------|-------------|
| `companionMatrix(coeffs)` | Build companion matrix from polynomial |
| `quotientPolynomial(cp, base)` | Synthetic division by (x-b) |
| `companionFromSemiprime(p, q)` | Companion matrix for a factorization |
| `spectralDet(M, prime, s)` | \|det(I - M/prime^s)\| (complex arithmetic) |
| `carryProduct(N, s, primes)` | Averaged carry product Z_carry(s) |
| `modularMatrixRow(N, row)` | Row of the modular multiplication table |
| `spectralEigenvalues(p, q)` | One-shot: semiprime to sorted eigenvalues |
| `carryAnalysis(p, q)` | Full analysis bundle (digits, carries, eigenvalues, etc.) |

### `enumerate`
Exact enumeration over 2^{2K} bit configurations.

| Function | Description |
|----------|-------------|
| `enumerateExact(K)` | Exact rational expectations at window K |
| `enumerateFloat(K)` | Float-based enumeration with variance/covariance |

### `covariance`
Exact covariance computation and Lemma D verification (rational arithmetic).

| Function | Description |
|----------|-------------|
| `bulkCovariance(K)` | Cov(carry_j, conv_j) for all j |
| `offdiagonalCovariance(K)` | Cov(carry_j, g_i h_{j-i}) per-pair |
| `verifyLemmaD(K)` | Full Lemma D verification |
| `evenJCorrections(K)` | epsilon_j for even j |
| `inductionStep(K)` | Delta = Cov(j+2) - Cov(j) |

### `entropy`
BFS entropy profiling for carry-chain factorization.

| Function | Description |
|----------|-------------|
| `bfsStates(N, maxPos)` | Count valid (p,q,carry) states at each position |
| `bfsSimple(N, maxPos)` | Simplified BFS via modular constraint |
| `entropyCurve(N)` | H(k) = log2(S0(k)) |
| `divisorComponent(N)` | tau(M_k) genuine factor pairs |
| `phantomCounts(N)` | Phi(k) = S0(k) - tau(M_k) |
| `entropyProfile(N)` | Full decomposition: S0, tau, Phi, H |

### `number_theory`
Classical number-theoretic utilities.

| Function | Description |
|----------|-------------|
| `eulerTotient(n)` | Euler's phi(n) |
| `multiplicativeOrder(a, n)` | Order of a in (Z/nZ)* |
| `primitiveRoot(p)` | Smallest primitive root mod p |
| `legendreSymbol(a, p)` | Legendre symbol (a/p) |
| `discreteLog(x, g, p)` | Baby-step giant-step |
| `buildCharacterTable(p)` | Dirichlet character table |
| `polyRootsMod(coeffs, m)` | Polynomial roots in Z/mZ |

## Examples

```bash
node examples/basic.js
```

```javascript
import { bfsSimple, entropyProfile } from 'carrymath';

// BFS entropy for N = 77 = 7 × 11
const states = bfsSimple(77, 8);
console.log(states);  // state counts at each bit position

// Full entropy decomposition
const profile = entropyProfile(77);
console.log(profile);  // { S0, tau, phantom, H } arrays
```

```javascript
import { bulkCovariance, verifyLemmaD } from 'carrymath';

// Exact covariance (rational arithmetic)
const r = bulkCovariance(6);
console.log(r.cov[3]);  // { n: 1, d: 4 }  — Cov(carry_3, conv_3) = 1/4

// Verify Lemma D
const ld = verifyLemmaD(4);
console.log(ld.lemma_d_holds);  // true
```

```javascript
import { eulerTotient, primitiveRoot, legendreSymbol } from 'carrymath';

console.log(eulerTotient(12));      // 4
console.log(primitiveRoot(7));      // 3
console.log(legendreSymbol(2, 7));  // 1
```

## Tests

```bash
npm test
```

210 tests covering all 8 modules plus cross-validation vectors shared with the Python and C implementations via `tests/data/test_vectors.json`.

## Feature Comparison

| Module | JavaScript | Python | C |
|--------|------------|--------|---|
| digits | ✅ (6 fn) | ✅ (5 fn) | ✅ (2 fn) |
| primes | ✅ (6 fn) | ✅ (6 fn) | ✅ (3 fn) |
| carry | ✅ (8 fn + class) | ✅ (9 fn + class) | ✅ (3 fn) |
| matrix | ✅ (8 fn) | ✅ (7 fn) | — |
| enumerate | ✅ (2 fn) | ✅ (2 fn) | ✅ (1 fn) |
| covariance | ✅ (5 fn) | ✅ (5 fn) | — |
| entropy | ✅ (6 fn) | ✅ (6 fn) | ✅ (5 fn) |
| number_theory | ✅ (7 fn) | ✅ (7 fn) | ✅ (4 fn) |

## Key Mathematical Results

This library implements verification of several proved results from the carry arithmetic series:

- **Lemma A**: E[conv_j] = (j+3)/4
- **Parity Lemma**: P(conv_j + carry_j odd) = 1/2
- **Theorem 3**: E[carry_j] = (j-1)/4
- **Lemma D**: Cov(carry_j, g_i h_{j-i}) = 1/8 for off-diagonal i ≠ j-i
- **Main Theorem**: Cov(carry_j, conv_j) = (j-1)/8 for odd j ≥ 3
- **CRT**: P(x)Q(x) = F(x) + (x-b)C(x) (Carry Representation Theorem)

The CRT identity is exact and verified to machine precision for all test vectors up to 64-bit semiprimes.

## Precision Notes

- **digits, primes, carry**: Full BigInt support. All arithmetic in `convAt`, `convolution`, `carryChain`, `carryChainWithConv` accumulates in BigInt internally — no overflow regardless of base or array length. Output is `number[]` (carries and convolution sums are always small enough for Number).
- **matrix, number_theory, entropy**: Use `Number` arithmetic; inputs must be within the safe integer range (< 2^53). For larger values, use the Python implementation.
- **enumerate, covariance**: Operate on small window sizes K; no overflow risk.

## Author

**Stefano Alimonti** · [ORCID 0009-0009-1183-1698](https://orcid.org/0009-0009-1183-1698) — [carry arithmetic research program](https://github.com/stefanoalimonti/carry-arithmetic)

## References

This library implements and verifies results from the carry arithmetic paper series:

- **Paper A** — *Spectral Theory of Carry Propagation*: Diaconis-Fulman eigenvalues, Gershgorin bounds, CRT identity
- **Paper B** — *Carry Zeta Approximation*: spectral determinant framework for the Euler product
- **Paper C** — *Matrix Statistics (GOE/GUE)*: random matrix theory for companion matrices
- **Paper D** — *Entropy Bound / Factorization*: BFS entropy, phantom halo, divisor bounds
- **Paper E** — *Trace Anomaly*: resolvent universality, π emergence mechanism
- **Paper F** — *Covariance Structure*: exact Cov(carry_j, conv_j), Lemma D
- **Paper Frobenius** — *Witt Vectors and Carry Arithmetic*: algebraic lifting to W_n(F_p)

See the [carry-arithmetic repository](https://github.com/stefanoalimonti/carry-arithmetic) for the full paper collection.

### Citation

```bibtex
@software{alimonti2026carrymath_js,
  author  = {Alimonti, Stefano},
  title   = {carrymath-js: JavaScript library for carry chain analysis},
  year    = {2026},
  url     = {https://github.com/stefanoalimonti/carrymath-js}
}
```

## License

MIT — see [LICENSE](LICENSE).
