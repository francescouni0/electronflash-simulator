# macOS steps for scripts/install.sh. Sourced, not run directly.
# Defines: efsim_os_check, efsim_os_environment, efsim_os_desktop, efsim_os_path_hint, efsim_os_lfs_hint
# macOS ships bash 3.2 and BSD tools: keep this file free of bash-4 and GNU-only syntax.

efsim_os_check() {
    # opengate-core 10.1.2 wheels: Apple Silicon needs macOS 15, Intel macOS 10.9.
    local version major arch
    version="$(sw_vers -productVersion 2>/dev/null || true)"
    [ -n "$version" ] || fail "cannot read the macOS version (sw_vers)."
    major="${version%%.*}"
    arch="$(uname -m)"
    case "$arch" in
        arm64)
            [ "$major" -ge 15 ] || fail "OpenGATE 10.1.2 needs macOS 15 (Sequoia) or newer on Apple Silicon; this Mac runs $version." ;;
        x86_64) ;;
        *) fail "unsupported Mac processor $arch." ;;
    esac
}

efsim_os_environment() {
    # No glibc setting is needed on macOS.
    :
}

efsim_os_desktop() {
    # A minimal application bundle so electronFLASH appears in Launchpad and Spotlight.
    local repo="$1" app="$HOME/Applications/electronFLASH.app"
    mkdir -p "$app/Contents/MacOS"
    cat >"$app/Contents/Info.plist" <<'EOF'
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
  <key>CFBundleName</key><string>electronFLASH</string>
  <key>CFBundleDisplayName</key><string>electronFLASH Simulator</string>
  <key>CFBundleIdentifier</key><string>org.electronflash.simulator</string>
  <key>CFBundleExecutable</key><string>electronFLASH</string>
  <key>CFBundlePackageType</key><string>APPL</string>
  <key>CFBundleShortVersionString</key><string>0.4.0</string>
  <key>LSMinimumSystemVersion</key><string>10.15</string>
</dict>
</plist>
EOF
    cat >"$app/Contents/MacOS/electronFLASH" <<EOF
#!/bin/bash
exec "$repo/scripts/efsim" "\$@"
EOF
    chmod +x "$app/Contents/MacOS/electronFLASH"
    printf 'Application: %s\n' "$app"
}

efsim_os_path_hint() {
    # macOS shells do not include ~/.local/bin by default; zsh is the default shell.
    printf 'To use these commands by name, run once and open a new terminal:\n'
    printf '  echo '"'"'export PATH="%s:$PATH"'"'"' >> ~/.zshrc\n' "$1"
    printf 'electronFLASH also starts from Launchpad or Spotlight without this.\n'
}

efsim_os_lfs_hint() {
    printf 'Install it with Homebrew: brew install git-lfs'
}
