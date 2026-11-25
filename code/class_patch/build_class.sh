#!/bin/sh
# Build the patched CLASS v3.4.2 and install its Python wrapper (classy) into the active environment.
# Usage (from code/):  sh class_patch/build_class.sh          Needs a C compiler, make, git, and pip.
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python}"
if [ ! -d class_public ]; then
  git clone --depth 1 --branch v3.4.2 https://github.com/lesgourg/class_public.git class_public
fi
cd class_public
if ! grep -q "vtx_s" include/background.h; then
  patch -p1 < ../class_v3.4.2_vtx.patch
fi
make -j"${JOBS:-4}" libclass.a class
"$PY" -m pip install --no-build-isolation --no-deps .
"$PY" -c "from classy import Class; c = Class(); c.set({'Omega_Lambda': 0, 'fluid_equation_of_state': 'VTX', 'vtx_s': 0.12, 'use_ppf': 'yes', 'tol_background_integration': 1e-13}); c.compute(); print('patched classy OK, H0 =', c.h() * 100)"
