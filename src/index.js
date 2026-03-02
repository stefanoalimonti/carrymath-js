/**
 * carrymath — Carry arithmetic framework for positional multiplication.
 */

export { toDigits, fromDigits, toBitsMsb, evalPoly, evalPolyBig, evalPolyMod } from "./digits.js";
export {
  isPrime,
  sieve,
  randomPrime,
  randomPrimeRange,
  randomSemiprime,
  randomSemiprimeExact,
} from "./primes.js";
export {
  convAt,
  convolution,
  carryChain,
  carryChainWithConv,
  carryDifference,
  carryPolynomial,
  carryPolynomialCoeffs,
  CarryChain,
} from "./carry.js";
export {
  companionMatrix,
  quotientPolynomial,
  companionFromSemiprime,
  spectralDet,
  carryProduct,
  modularMatrixRow,
  spectralEigenvalues,
  carryAnalysis,
} from "./matrix.js";
export {
  bulkCovariance,
  offdiagonalCovariance,
  verifyLemmaD,
  evenJCorrections,
  inductionStep,
} from "./covariance.js";
export {
  bfsStates,
  bfsSimple,
  entropyCurve,
  divisorComponent,
  phantomCounts,
  entropyProfile,
} from "./entropy.js";
export { enumerateExact, enumerateFloat } from "./enumerate.js";
export {
  eulerTotient,
  multiplicativeOrder,
  primitiveRoot,
  legendreSymbol,
  discreteLog,
  buildCharacterTable,
  polyRootsMod,
} from "./number_theory.js";
