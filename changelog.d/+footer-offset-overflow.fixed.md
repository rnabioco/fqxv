A damaged footer offset near the largest 64-bit value is now refused as out of range.
It could overflow the bounds check, which panics in a build with overflow checks.
