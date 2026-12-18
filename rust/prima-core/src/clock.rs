//! The solver's one clock, for time limits and reported solve times.
//!
//! `std::time::Instant` everywhere except `wasm32-unknown-unknown`, where calling it panics:
//! there the browser's or Node's `performance.now()` stands in, through `web-time`.

#[cfg(not(all(target_family = "wasm", target_os = "unknown")))]
pub(crate) use std::time::Instant;
#[cfg(all(target_family = "wasm", target_os = "unknown"))]
pub(crate) use web_time::Instant;
