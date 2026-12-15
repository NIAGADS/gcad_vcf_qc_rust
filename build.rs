use std::env;
use std::path::PathBuf;
use std::process::Command;

fn main() {
    // Get git commit hash: GCAD_GIT_HASH overrides (builds from an exported tree without .git,
    // e.g. scripts/build_rocky9.sh); otherwise ask git, treating failure or empty output as unknown
    println!("cargo:rerun-if-env-changed=GCAD_GIT_HASH");
    let git_hash = env::var("GCAD_GIT_HASH")
        .ok()
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .or_else(|| {
            Command::new("git")
                .args(["rev-parse", "--short", "HEAD"])
                .output()
                .ok()
                .filter(|o| o.status.success())
                .and_then(|o| String::from_utf8(o.stdout).ok())
                .map(|s| s.trim().to_string())
                .filter(|s| !s.is_empty())
        })
        .unwrap_or_else(|| "unknown".to_string());

    // Make commit hash available to the binary
    println!("cargo:rustc-env=GIT_HASH={}", git_hash);

    // Create a full version string combining Cargo version with git hash
    let cargo_version = env!("CARGO_PKG_VERSION");
    let full_version = if git_hash != "unknown" {
        format!("{}-{}", cargo_version, git_hash)
    } else {
        cargo_version.to_string()
    };
    println!("cargo:rustc-env=FULL_VERSION={}", full_version);

    // Rerun if git head changes
    println!("cargo:rerun-if-changed=.git/HEAD");
    println!("cargo:rerun-if-changed=.git/refs/heads");

    // ===== SAV Bridge Compilation =====

    // Get the directory containing build.rs
    let manifest_dir = PathBuf::from(env::var("CARGO_MANIFEST_DIR").unwrap());
    let vendor_dir = manifest_dir.join("vendor");

    // Only compile if vendor directory exists
    if vendor_dir.join("sav_bridge.cpp").exists() {
        // Compile the C++ bridge
        let mut build = cc::Build::new();

        build
            .cpp(true)
            .std("c++14")
            .file(vendor_dir.join("sav_bridge.cpp"))
            // Include paths for savvy and shrinkwrap
            .include(vendor_dir.join("savvy-include"))
            .include(vendor_dir.join("shrinkwrap").join("include"))
            // Optimization flags
            .opt_level(2)
            // Define SAVVY_VERSION
            .define("SAVVY_VERSION", "\"2.1.0\"")
            // Suppress some warnings from third-party code
            .warnings(false);

        // Platform-specific settings
        #[cfg(target_os = "macos")]
        {
            build.flag("-stdlib=libc++");
        }

        build.compile("sav_bridge");

        // Link against required system libraries
        println!("cargo:rustc-link-lib=zstd");
        println!("cargo:rustc-link-lib=z");

        // On Linux, link against pthread
        #[cfg(target_os = "linux")]
        {
            println!("cargo:rustc-link-lib=pthread");
        }

        // On macOS, link against C++ standard library
        #[cfg(target_os = "macos")]
        {
            println!("cargo:rustc-link-lib=c++");
        }

        // On Linux with GCC
        #[cfg(all(target_os = "linux", not(target_env = "musl")))]
        {
            println!("cargo:rustc-link-lib=stdc++");
        }

        // Tell cargo to invalidate the built crate when these files change
        println!("cargo:rerun-if-changed=vendor/sav_bridge.cpp");
        println!("cargo:rerun-if-changed=vendor/sav_bridge.h");
        println!("cargo:rerun-if-changed=vendor/savvy-include");
        println!("cargo:rerun-if-changed=vendor/shrinkwrap");
    }
}
