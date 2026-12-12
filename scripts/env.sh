#!/usr/bin/env bash
# Copyright (C) 2026 Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University.
# Distributed under the GNU General Public License v3.0 or later.
# Source foam-extend 4.0 and configure isolated waveFlexIbFoam build/runtime paths.

_wf_script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export WAVEFLEXIB_ROOT="$(cd "$_wf_script_dir/.." && pwd)"
_wf_real_home="$(getent passwd "$(id -un)" 2>/dev/null | cut -d: -f6)"
_wf_real_home="${_wf_real_home:-$HOME}"
_wf_user_name="${USER:-$(id -un 2>/dev/null || echo user)}"

_wf_need_foam=0
if [[ "${WM_PROJECT:-}" != "foam" || "${WM_PROJECT_VERSION:-}" != "4.0" || -z "${WM_OPTIONS:-}" || -z "${WM_PROJECT_DIR:-}" || ! -d "${WM_PROJECT_DIR:-}" ]]; then
    _wf_need_foam=1
elif [[ -n "${FOAM_EXTEND_BASHRC:-}" && ! "${FOAM_EXTEND_BASHRC}" -ef "${WM_PROJECT_DIR}/etc/bashrc" ]]; then
    _wf_need_foam=1
fi

if [[ "$_wf_need_foam" -eq 1 ]]; then
    FOAM_BASHRC="${FOAM_EXTEND_BASHRC:-}"
    if [[ -z "$FOAM_BASHRC" ]]; then
        for _fb in \
            "$HOME/foam/foam-extend-4.0/etc/bashrc" \
            "$_wf_real_home/foam/foam-extend-4.0/etc/bashrc" \
            "/opt/foam/foam-extend-4.0/etc/bashrc" \
            "/usr/local/foam/foam-extend-4.0/etc/bashrc"; do
            if [[ -f "$_fb" ]]; then
                FOAM_BASHRC="$_fb"
                break
            fi
        done
    fi
    if [[ -z "$FOAM_BASHRC" || ! -f "$FOAM_BASHRC" ]]; then
        echo "Error: foam-extend 4.0 not active and foam-extend-4.0/etc/bashrc not found." >&2
        echo "Source foam-extend-4.0/etc/bashrc first or set FOAM_EXTEND_BASHRC." >&2
        return 1 2>/dev/null || exit 1
    fi

    _wf_foam_proj_dir="$(cd "$(dirname "$FOAM_BASHRC")/.." && pwd)"
    if [[ "$(basename "$_wf_foam_proj_dir")" == "foam-extend-4.0" ]]; then
        if [[ -z "${FOAM_INST_DIR:-}" || ! -d "${FOAM_INST_DIR}/foam-extend-4.0" ]]; then
            export FOAM_INST_DIR="$(dirname "$_wf_foam_proj_dir")"
        fi
    fi
    if [[ ! -d "$HOME/foam" && -d "$_wf_real_home/foam" ]]; then
        export HOME="$_wf_real_home"
    fi

    # foamCleanPath uses '@' as a sed delimiter; strip '@'-containing entries while preserving HPC/module PATHs.
    _saved_opts="$(set +o)"
    set +euo pipefail
    _wf_clean_path="$(printf '%s\n' "${PATH:-/usr/local/bin:/usr/bin:/bin}" | tr ':' '\n' | grep -Fv '@' | paste -sd: -)"
    export PATH="${_wf_clean_path:-/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin}"
    # shellcheck disable=SC1090
    source "$FOAM_BASHRC"
    eval "$_saved_opts"
fi

if [[ -z "${WM_OPTIONS:-}" || -z "${WM_PROJECT_DIR:-}" || ! -d "${WM_PROJECT_DIR:-}" ]]; then
    echo "Error: Failed to initialize foam-extend 4.0 environment (WM_PROJECT_DIR=${WM_PROJECT_DIR:-unset})." >&2
    return 1 2>/dev/null || exit 1
fi

if [[ -z "${SOLIDS4FOAM_SRC:-}" ]]; then
    for _cand in \
        "$HOME/solids4foam" \
        "$_wf_real_home/solids4foam" \
        "$HOME/solids4Foam" \
        "$_wf_real_home/solids4Foam" \
        "${WM_PROJECT_USER_DIR:-}/solids4foam" \
        "${WM_PROJECT_USER_DIR:-}/solids4Foam" \
        "/opt/solids4foam" \
        "/usr/local/solids4foam"; do
        if [[ -n "$_cand" && -d "$_cand/src/solids4FoamModels" ]]; then
            export SOLIDS4FOAM_SRC="$_cand"
            break
        fi
    done
fi

export WAVEFLEXIB_PLATFORM="$WAVEFLEXIB_ROOT/platforms/$WM_OPTIONS"
_wf_local_libbin="$WAVEFLEXIB_PLATFORM/lib"
_wf_orig_user_libbin="${FOAM_USER_LIBBIN:-}"

_wf_detected_base_libbin=""
for _libd in \
    "${SOLIDS4FOAM_LIBBIN:-}" \
    "${WAVEFLEXIB_BASE_LIBBIN:-}" \
    "$_wf_orig_user_libbin" \
    "$HOME/foam/${_wf_user_name}-4.0/lib/$WM_OPTIONS" \
    "$_wf_real_home/foam/${_wf_user_name}-4.0/lib/$WM_OPTIONS" \
    "${SOLIDS4FOAM_SRC:+$SOLIDS4FOAM_SRC/platforms/$WM_OPTIONS/lib}" \
    "${FOAM_SITE_LIBBIN:-}" \
    "${FOAM_LIBBIN:-}"; do
    if [[ -n "$_libd" && "$_libd" != "$_wf_local_libbin" ]]; then
        if [[ -f "$_libd/libsolids4FoamModels.so" || -f "$_libd/libsolids4FoamModels.dylib" ]]; then
            _wf_detected_base_libbin="$_libd"
            break
        fi
    fi
done

if [[ -n "$_wf_detected_base_libbin" ]]; then
    export WAVEFLEXIB_BASE_LIBBIN="$_wf_detected_base_libbin"
elif [[ -n "$_wf_orig_user_libbin" && "$_wf_orig_user_libbin" != "$_wf_local_libbin" ]]; then
    export WAVEFLEXIB_BASE_LIBBIN="${WAVEFLEXIB_BASE_LIBBIN:-$_wf_orig_user_libbin}"
else
    export WAVEFLEXIB_BASE_LIBBIN="${WAVEFLEXIB_BASE_LIBBIN:-${FOAM_LIBBIN:-}}"
fi

if [[ -n "${EIGEN3_INC_DIR:-}" ]]; then
    if [[ ! -f "$EIGEN3_INC_DIR/Eigen/Core" && -f "$EIGEN3_INC_DIR/Core" && "$(basename "$EIGEN3_INC_DIR")" == "Eigen" ]]; then
        export EIGEN3_INC_DIR="$(dirname "$EIGEN3_INC_DIR")"
    fi
else
    for _eig in \
        "${SOLIDS4FOAM_SRC:+$SOLIDS4FOAM_SRC/ThirdParty/eigen3}" \
        "/usr/include/eigen3" \
        "/usr/local/include/eigen3" \
        "${EIGEN_INC:-}" \
        "${EBROOTEIGEN:+$EBROOTEIGEN/include/eigen3}" \
        "${CONDA_PREFIX:+$CONDA_PREFIX/include/eigen3}"; do
        if [[ -n "$_eig" && -f "$_eig/Eigen/Core" ]]; then
            export EIGEN3_INC_DIR="$_eig"
            break
        fi
    done
    if [[ -z "${EIGEN3_INC_DIR:-}" ]] && command -v pkg-config >/dev/null 2>&1; then
        for _flag in $(pkg-config --cflags-only-I eigen3 2>/dev/null || true); do
            _eig="${_flag#-I}"
            if [[ -n "$_eig" && -f "$_eig/Eigen/Core" ]]; then
                export EIGEN3_INC_DIR="$_eig"
                break
            fi
        done
    fi
fi

export FOAM_USER_APPBIN="$WAVEFLEXIB_PLATFORM/bin"
export FOAM_USER_LIBBIN="$_wf_local_libbin"

mkdir -p "$FOAM_USER_APPBIN" "$FOAM_USER_LIBBIN"

case ":${PATH:-}:" in
    *":$FOAM_USER_APPBIN:"*) ;;
    *) export PATH="$FOAM_USER_APPBIN:${PATH:-}" ;;
esac

for _ld in "$WAVEFLEXIB_BASE_LIBBIN" "$FOAM_USER_LIBBIN"; do
    if [[ -n "$_ld" ]]; then
        case ":${LD_LIBRARY_PATH:-}:" in
            *":$_ld:"*) ;;
            *) export LD_LIBRARY_PATH="$_ld${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" ;;
        esac
    fi
done
