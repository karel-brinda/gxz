// SPDX-License-Identifier: MIT
//
// gxz-rs genome engine: small helpers of gxz_enc.c (unaligned loads, match
// length with SIMD, prefetch, the C allocator, timing).

use core::ffi::c_void;

/// GXZ_INLINE of gxz.h: always inlined, except with the `profile` feature
/// (-DGXZ_PROFILE), which keeps the helpers out of line for profilers.
macro_rules! gxz_inline {
    ($(#[$m:meta])* $v:vis fn $($rest:tt)*) => {
        $(#[$m])*
        #[cfg_attr(feature = "profile", inline(never))]
        #[cfg_attr(not(feature = "profile"), inline(always))]
        $v fn $($rest)*
    };
    ($(#[$m:meta])* $v:vis unsafe fn $($rest:tt)*) => {
        $(#[$m])*
        #[cfg_attr(feature = "profile", inline(never))]
        #[cfg_attr(not(feature = "profile"), inline(always))]
        $v unsafe fn $($rest)*
    };
}
pub(crate) use gxz_inline;

////////////////////////////////////////////////////////////////////////
// C allocator (same allocation pattern as the C engine: calloc'd tables
// stay lazily mapped, malloc'd buffers are not touched)
////////////////////////////////////////////////////////////////////////

extern "C" {
    fn malloc(n: usize) -> *mut c_void;
    fn calloc(n: usize, sz: usize) -> *mut c_void;
    fn realloc(p: *mut c_void, n: usize) -> *mut c_void;
    fn free(p: *mut c_void);
}

#[cold]
#[inline(never)]
pub fn oom(n: usize) -> ! {
    gxz_api::die!("out of memory ({} bytes)", n)
}

#[cold]
#[inline(never)]
pub fn oom_plain() -> ! {
    gxz_api::die!("out of memory")
}

pub unsafe fn xmalloc<T>(n: usize) -> *mut T {
    let p = malloc(if n != 0 { n } else { 1 });
    if p.is_null() {
        oom(n);
    }
    p as *mut T
}

pub unsafe fn xcalloc<T>(n: usize, sz: usize) -> *mut T {
    let p = calloc(if n != 0 { n } else { 1 }, sz);
    if p.is_null() {
        oom(n.wrapping_mul(sz));
    }
    p as *mut T
}

/// realloc that dies with "out of memory" (the C call sites do).
pub unsafe fn xrealloc<T>(p: *mut T, n: usize) -> *mut T {
    let q = realloc(p as *mut c_void, n);
    if q.is_null() {
        oom_plain();
    }
    q as *mut T
}

/// Plain realloc (callers check several results together, as in C).
pub unsafe fn crealloc<T>(p: *mut T, n: usize) -> *mut T {
    realloc(p as *mut c_void, n) as *mut T
}

pub unsafe fn xfree<T>(p: *mut T) {
    free(p as *mut c_void)
}

////////////////////////////////////////////////////////////////////////
// Loads, bit helpers, prefetch
////////////////////////////////////////////////////////////////////////

gxz_inline! {
pub unsafe fn ld64(p: *const u8) -> u64 {
    core::ptr::read_unaligned(p as *const u64)
}
}

gxz_inline! {
pub unsafe fn ld32(p: *const u8) -> u32 {
    core::ptr::read_unaligned(p as *const u32)
}
}

#[inline(always)]
pub fn ctz64(x: u64) -> u32 {
    x.trailing_zeros()
}
#[inline(always)]
pub fn clz64(x: u64) -> u32 {
    x.leading_zeros()
}
#[inline(always)]
pub fn clz32(x: u32) -> u32 {
    x.leading_zeros()
}

/// __builtin_prefetch(p, 0, 3)
#[inline(always)]
pub fn prefetch_r<T>(p: *const T) {
    #[cfg(target_arch = "aarch64")]
    unsafe {
        core::arch::asm!("prfm pldl1keep, [{p}]", p = in(reg) p,
            options(nostack, preserves_flags, readonly));
    }
    #[cfg(target_arch = "x86_64")]
    unsafe {
        core::arch::x86_64::_mm_prefetch::<{ core::arch::x86_64::_MM_HINT_T0 }>(p as *const i8);
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    let _ = p;
}

/// __builtin_prefetch(p, 1, 3)
#[inline(always)]
pub fn prefetch_w<T>(p: *const T) {
    #[cfg(target_arch = "aarch64")]
    unsafe {
        core::arch::asm!("prfm pstl1keep, [{p}]", p = in(reg) p,
            options(nostack, preserves_flags, readonly));
    }
    #[cfg(target_arch = "x86_64")]
    unsafe {
        core::arch::x86_64::_mm_prefetch::<{ core::arch::x86_64::_MM_HINT_T0 }>(p as *const i8);
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    let _ = p;
}

////////////////////////////////////////////////////////////////////////
// Match lengths
////////////////////////////////////////////////////////////////////////

gxz_inline! {
pub unsafe fn mlen_tail(a: *const u8, b: *const u8, mut i: usize, max: usize) -> usize {
    while i + 8 <= max {
        let x = ld64(a.add(i)) ^ ld64(b.add(i));
        if x != 0 {
            return i + (ctz64(x) >> 3) as usize;
        }
        i += 8;
    }
    while i < max && *a.add(i) == *b.add(i) {
        i += 1;
    }
    i
}
}

// Long extensions (multi-kb copies between clonal genomes) are compared
// 16 bytes at a time (NEON, SSE2); other targets use the scalar loop
// (also forced with RUSTFLAGS="--cfg gxz_scalar", for testing).
#[cfg(all(target_arch = "aarch64", not(gxz_scalar)))]
pub unsafe fn mlen_long(a: *const u8, b: *const u8, mut i: usize, max: usize) -> usize {
    use core::arch::aarch64::*;
    while i + 16 <= max {
        let eq = vceqq_u8(vld1q_u8(a.add(i)), vld1q_u8(b.add(i)));
        // 4 bits per byte: narrow the comparison mask to 64 bits.
        let m = !vget_lane_u64::<0>(vreinterpret_u64_u8(vshrn_n_u16::<4>(
            vreinterpretq_u16_u8(eq))));
        if m != 0 {
            return i + (ctz64(m) >> 2) as usize;
        }
        i += 16;
    }
    mlen_tail(a, b, i, max)
}

#[cfg(all(target_arch = "x86_64", not(gxz_scalar)))]
pub unsafe fn mlen_long(a: *const u8, b: *const u8, mut i: usize, max: usize) -> usize {
    use core::arch::x86_64::*;
    while i + 16 <= max {
        let x = _mm_loadu_si128(a.add(i) as *const __m128i);
        let y = _mm_loadu_si128(b.add(i) as *const __m128i);
        let m = (_mm_movemask_epi8(_mm_cmpeq_epi8(x, y)) as u32) ^ 0xFFFF;
        if m != 0 {
            return i + m.trailing_zeros() as usize;
        }
        i += 16;
    }
    mlen_tail(a, b, i, max)
}

#[cfg(any(gxz_scalar, not(any(target_arch = "aarch64", target_arch = "x86_64"))))]
pub unsafe fn mlen_long(a: *const u8, b: *const u8, i: usize, max: usize) -> usize {
    mlen_tail(a, b, i, max)
}

gxz_inline! {
/// Length of the common prefix of a and b, at most max bytes.
pub unsafe fn mlen(a: *const u8, b: *const u8, max: usize) -> usize {
    // Most comparisons end within a few words; only survivors pay the
    // call into the wide loop.
    let mut i = 0usize;
    let head = if max < 32 { max } else { 32 };
    while i + 8 <= head {
        let x = ld64(a.add(i)) ^ ld64(b.add(i));
        if x != 0 {
            return i + (ctz64(x) >> 3) as usize;
        }
        i += 8;
    }
    if max <= 32 {
        return mlen_tail(a, b, i, max);
    }
    mlen_long(a, b, i, max)
}
}

gxz_inline! {
/// Length of the common suffix of the bytes ending just before a and b.
pub unsafe fn mlen_back(a: *const u8, b: *const u8, max: usize) -> usize {
    let mut i = 0usize;
    while i + 8 <= max {
        let x = ld64(a.sub(i + 8)) ^ ld64(b.sub(i + 8));
        if x != 0 {
            return i + (clz64(x) >> 3) as usize;
        }
        i += 8;
    }
    while i < max && *a.sub(1 + i) == *b.sub(1 + i) {
        i += 1;
    }
    i
}
}

/// Monotonic seconds (now_sec).
pub fn now_sec() -> f64 {
    use std::sync::OnceLock;
    use std::time::Instant;
    static T0: OnceLock<Instant> = OnceLock::new();
    let t0 = *T0.get_or_init(Instant::now);
    t0.elapsed().as_secs_f64()
}
