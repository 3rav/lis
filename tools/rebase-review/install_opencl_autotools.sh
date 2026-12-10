#!/bin/sh
# Provision release tools from GNU release announcements; preserve tracked Libtool macros.
set -eu
[ "$#" -eq 1 ] || { echo "usage: $0 ABSOLUTE_PREFIX" >&2; exit 2; }
case "$1" in /*) prefix=$1;; *) echo 'absolute prefix required' >&2; exit 2;; esac
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT HUP INT TERM
export PATH="$prefix/bin:$PATH"
install_one() (
    name=$1 version=$2 sum=$3
    cd "$work"
    archive="$name-$version.tar.xz"
    curl --fail --location --retry 2 --connect-timeout 15 --max-time 120 \
        "https://ftp.gnu.org/gnu/$name/$archive" -o "$archive" ||
    curl --fail --location --retry 2 --connect-timeout 15 --max-time 120 \
        "https://mirrors.kernel.org/gnu/$name/$archive" -o "$archive"
    printf '%s  %s\n' "$sum" "$archive" | sha256sum -c -
    tar -xf "$archive"
    cd "$name-$version"
    ./configure --prefix="$prefix"
    make -j2
    make install
)
install_one autoconf 2.72 ba885c1319578d6c94d46e9b0dceb4014caafe2490e437a0dbca3f270a223f5a
install_one automake 1.18.1 7a658b0e322d75d841e3b7b1b92f8061c5ad947207f8919dec5f9361be4c21bc
