#!/bin/sh
# Builds Intel ISA-L (https://github.com/intel/isa-l, BSD-3-Clause) as a static library for 'make ISAL=DIR'.
#
# usage: build-isal.sh DIR [VERSION]        DIR gets include/, lib/libisal.a and ISA-L.txt (the licence);
#                                         the source stays in DIR/isa-l-VERSION
# Needs curl, make, a C compiler and nasm (x86_64). Only the deflate part (igzip) is built.
# Further arguments for make in MAKE_ARGS, e.g. for a cross compiler:
#   MAKE_ARGS="CC=aarch64-linux-gnu-gcc AR=aarch64-linux-gnu-ar host_cpu=aarch64 arch=aarch64"
set -eu
[ $# -ge 1 ] || { echo "usage: $0 DIR [VERSION]" >&2; exit 2; }
DIR=$1
VERSION=${2:-2.32.1}
case $VERSION in
    2.32.1) SHA=d9f7179ab0e14a3db9b610fac22793854a1435e8423ec9ce07f4cbedc5f92f5e ;;
    2.31.1) SHA=e1d5573a4019738243b568ab1e1422e6ab7557c5cae33cc8686944d327ad6bb4 ;;
    *) echo "$0: no checksum known for ISA-L $VERSION" >&2; exit 2 ;;
esac
mkdir -p "$DIR/include/isa-l" "$DIR/lib"
DIR=$(cd "$DIR" && pwd)
cd "$DIR"
curl -fsSL --retry 3 -o isa-l.tar.gz "https://github.com/intel/isa-l/archive/refs/tags/v$VERSION.tar.gz"
echo "$SHA  isa-l.tar.gz" | sha256sum -c -
tar xzf isa-l.tar.gz
cd "isa-l-$VERSION"
# shellcheck disable=SC2086
make -s -f Makefile.unx units=igzip ${MAKE_ARGS:-} lib > make.log 2>&1 || { tail -30 make.log >&2; exit 1; }
install -m 644 bin/isa-l.a "$DIR/lib/libisal.a"
install -m 644 include/*.h "$DIR/include/isa-l/"
install -m 644 LICENSE "$DIR/ISA-L.txt"
echo "ISA-L $VERSION installed in $DIR"
