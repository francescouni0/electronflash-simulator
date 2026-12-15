# Linux steps for scripts/install.sh. Sourced, not run directly.
# Defines: efsim_os_check, efsim_os_environment, efsim_os_desktop, efsim_os_path_hint, efsim_os_lfs_hint

efsim_os_check() {
    # opengate-core 10.1.2 ships manylinux_2_34 wheels: glibc 2.34 or newer.
    local version major minor
    version="$(getconf GNU_LIBC_VERSION 2>/dev/null | awk '{print $2}')"
    [ -n "$version" ] || fail "this Linux does not use glibc. Use the Apptainer image (containers/electronflash.def)."
    major="${version%%.*}"
    minor="${version#*.}"
    minor="${minor%%.*}"
    if [ "$major" -lt 2 ] || { [ "$major" -eq 2 ] && [ "$minor" -lt 34 ]; }; then
        fail "OpenGATE 10.1.2 needs glibc 2.34 or newer; this machine has $version (for example RHEL/Rocky 8).
Use the Apptainer image instead: see docs/installation.md, \"Clusters with an older Linux\"."
    fi
    case "$(uname -m)" in
        x86_64|aarch64) ;;
        *) fail "OpenGATE publishes Linux packages for x86_64 and aarch64, not $(uname -m)." ;;
    esac
}

efsim_os_environment() {
    # Geant4's thread-local storage exceeds glibc's default static TLS reserve.
    export GLIBC_TUNABLES="${GLIBC_TUNABLES:+$GLIBC_TUNABLES:}glibc.rtld.optional_static_tls=2000000"
}

efsim_os_desktop() {
    local repo="$1" applications="${XDG_DATA_HOME:-$HOME/.local/share}/applications"
    mkdir -p "$applications"
    cat >"$applications/electronflash.desktop" <<EOF
[Desktop Entry]
Type=Application
Name=electronFLASH Simulator
Comment=Plan and analyse electronFLASH Monte Carlo simulations
Exec=$repo/scripts/efsim
Terminal=false
Categories=Science;Physics;
EOF
    printf 'Desktop entry: %s\n' "$applications/electronflash.desktop"
}

efsim_os_path_hint() {
    printf 'Add %s to your PATH to use these commands by name.\n' "$1"
}

efsim_os_lfs_hint() {
    printf 'Install it with your package manager, for example: sudo apt install git-lfs'
}
