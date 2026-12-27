A damaged reference frame declaring a length near the largest 64-bit value is now
skipped. It could overflow a sum, which panics in a build with overflow checks.
