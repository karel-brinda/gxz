// SPDX-License-Identifier: MIT
//
// Link the system libraries that gxz uses through hand-written extern "C"
// declarations: liblzma (stock encoder, CRC64, version), zlib (gzip input)
// and libbz2 (bzip2 members of BMS archives). As in gxz/CMakeLists.txt,
// liblzma is looked up with pkg-config first, so that the library comes
// from the same installation as the one the C build uses (macOS ships a
// liblzma without its header; Homebrew's is preferred).

use std::process::Command;

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=PKG_CONFIG_PATH");
    if let Ok(out) = Command::new("pkg-config")
        .args(["--libs-only-L", "liblzma"])
        .output()
    {
        if out.status.success() {
            let s = String::from_utf8_lossy(&out.stdout);
            for tok in s.split_whitespace() {
                if let Some(dir) = tok.strip_prefix("-L") {
                    println!("cargo:rustc-link-search=native={}", dir);
                }
            }
        }
    }
    println!("cargo:rustc-link-lib=lzma");
    println!("cargo:rustc-link-lib=z");
    println!("cargo:rustc-link-lib=bz2");
}
