// Seedable Pseudo-Random Number Generator (PRNG) using Xorshift64

///|
/// Fast, seedable pseudo-random number generator.
pub struct PRNG {
  mut state : Int64
} derive(Debug, Eq)

///|
/// Creates a new PRNG with the given seed.
pub fn PRNG::new(seed : Int64) -> PRNG {
  let state = if seed == 0L { 123456789L } else { seed }
  { state, }
}

///|
/// Generates the next random 64-bit integer.
pub fn PRNG::next_int64(self : PRNG) -> Int64 {
  let mut x = self.state
  x = x ^ (x << 13)
  x = x ^ (x >> 7)
  x = x ^ (x << 17)
  self.state = x
  x
}

///|
/// Generates a random Double in the range [0.0, 1.0).
pub fn PRNG::next_double(self : PRNG) -> Double {
  let val = self.next_int64()
  // Mask to 53 bits (fractional bits of a Double)
  let mask = 0x1fffffffffffffL
  let uval = val & mask
  uval.to_double() / 9007199254740992.0 // 2^53
}
