#!/bin/bash

# Build script that creates a versioned binary

# Get version from Cargo.toml
VERSION=$(grep '^version = ' Cargo.toml | head -1 | sed 's/version = "\(.*\)"/\1/')

# Get git commit hash
GIT_HASH=$(git rev-parse --short HEAD 2>/dev/null || echo "unknown")

# Binary name from Cargo.toml
BINARY_NAME=$(grep '^name = ' Cargo.toml | head -1 | sed 's/name = "\(.*\)"/\1/')

# Build in release mode
echo "Building ${BINARY_NAME} v${VERSION}-${GIT_HASH}..."
cargo build --release

if [ $? -eq 0 ]; then
    # Create versioned filename
    VERSIONED_NAME="${BINARY_NAME}-v${VERSION}-${GIT_HASH}"

    # Copy the binary with versioned name
    cp "target/release/${BINARY_NAME}" "target/release/${VERSIONED_NAME}"

    echo "✓ Build successful!"
    echo "  Default binary: target/release/${BINARY_NAME}"
    echo "  Versioned binary: target/release/${VERSIONED_NAME}"
else
    echo "✗ Build failed"
    exit 1
fi
