/**
 * Basic carrymath usage in JavaScript.
 */

import { toDigits, carryChain, carryPolynomial, CarryChain } from '../src/index.js';

// 1. Compute carry chain for 13 * 11 = 143
const p = 13, q = 11;
const g = toDigits(p, 2);
const h = toDigits(q, 2);
const carries = carryChain(g, h);
console.log(`${p} * ${q} = ${p * q}`);
console.log(`g (base-2 digits of ${p}):`, g);
console.log(`h (base-2 digits of ${q}):`, h);
console.log('Carry chain:', carries);
console.log();

// 2. Using CarryChain class
const cc = CarryChain.fromIntegers(p, q);
console.log('Carries:', cc.carries);
console.log('Convolutions:', cc.convolutions);
console.log('Trace anomaly:', cc.traceAnomaly());
console.log();

// 3. Carry polynomial
const cpoly = carryPolynomial(p, q);
console.log('Carry polynomial C(x) coefficients:', cpoly);
