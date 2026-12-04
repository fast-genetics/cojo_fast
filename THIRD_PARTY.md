# Third-party work this program is built on

cojo_fast is distributed under the GNU General Public License, version 3 or later (see
`LICENSE`). Parts of it follow the code of other projects closely. Their notices are below.

## GCTA

`src/cojo.rs`, `src/run.rs` and `src/panel.rs` (and `fast_dcdflib` of fast_core) reimplement, function for function, the COJO
module of GCTA 1.95.4 (`main/joint_meta.cpp` and the functions it needs from `main/data.cpp`
and `main/StatFunc.cpp`), by Jian Yang and colleagues
(https://yanglab.westlake.edu.cn/software/gcta/, source at https://github.com/jianyangqt/gcta).
Error messages and log lines are GCTA's, so that a run reads as a GCTA run does.

GCTA's source code is published under the GNU General Public License, version 3. The archive
of the released executable carries this notice:

    Copyright (C) 2010-2017 Jian Yang

    Permission is hereby granted, free of charge, to any person obtaining a copy of this
    software and associated documentation files (the "Software"), to deal in the Software
    without restriction, including without limitation the rights to use, copy, modify, merge,
    publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons
    to whom the Software is furnished to do so, subject to the following conditions:

    The above copyright notice and this permission notice shall be included in all copies or
    substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
    INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR
    PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE
    FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
    OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
    DEALINGS IN THE SOFTWARE.

`validation/oracle/gcta.h` and `validation/oracle/Logger.h` are stand-ins for GCTA's headers
of the same names. They copy the types, member names and call syntax that GCTA's COJO source
needs, so that this source compiles unchanged into the reference program of the validation.
GCTA's own source files are not in this repository; `validation/oracle/build.sh` takes them
from a checkout of GCTA.

The method is COJO; please cite:

* Yang J, Ferreira T, Morris AP, Medland SE, et al. (2012). Conditional and joint
  multiple-SNP analysis of GWAS summary statistics identifies additional variants
  influencing complex traits. *Nature Genetics* 44:369-375.
* Yang J, Lee SH, Goddard ME, Visscher PM (2011). GCTA: a tool for genome-wide complex
  trait analysis. *American Journal of Human Genetics* 88:76-82.

## Eigen

`src/sparse.rs` repeats, operation for operation, the parts of Eigen 3.4.0
(https://eigen.tuxfamily.org) that GCTA-COJO uses: `SimplicialLDLT` on a sparse matrix with the
default ordering, the symmetric permutation, the symbolic and numeric factorisation and the
triangular solves. `src/kernels.rs` sums in the order of Eigen's SSE2 reductions
(`squaredNorm`, `dot`).

Eigen is distributed under the Mozilla Public License, version 2.0
(https://www.mozilla.org/MPL/2.0/). The files followed are
`Eigen/src/SparseCholesky/SimplicialCholesky.h`, `SimplicialCholesky_impl.h`,
`Eigen/src/OrderingMethods/Amd.h`, `Eigen/src/SparseCore/SparseSelfAdjointView.h`,
`TriangularSolver.h` and `Eigen/src/Core/Redux.h`:

    Copyright (C) 2008-2012 Gael Guennebaud <gael.guennebaud@inria.fr>
    Copyright (C) 2006-2008 Benoit Jacob <jacob.benoit.1@gmail.com>

    This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a
    copy of the MPL was not distributed with this file, You can obtain one at
    http://mozilla.org/MPL/2.0/.

`SimplicialCholesky_impl.h` is in turn an adaptation of the LDL package of Timothy A. Davis
(LGPL 2.1 or later):

    LDL Copyright (c) 2005 by Timothy A. Davis. All Rights Reserved.

## CSparse

The ordering routine in `src/sparse.rs` (`amd_order`) is a port of Eigen's `Amd.h`, which is
itself a port of `cs_amd` from CSparse by Timothy A. Davis:

    CSparse: a Concise Sparse matrix package.
    Copyright (c) 2006, Timothy A. Davis.
    http://www.suitesparse.com

    CSparse is free software; you can redistribute it and/or modify it under the terms of the
    GNU Lesser General Public License as published by the Free Software Foundation; either
    version 2.1 of the License, or (at your option) any later version.

    CSparse is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
    without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
    See the GNU Lesser General Public License for more details.

The LGPL allows the combination with GPL code; the text of the LGPL 2.1 is at
https://www.gnu.org/licenses/old-licenses/lgpl-2.1.html.

## DCDFLIB

fast_core's `fast_dcdflib` (which was `src/stat.rs` here) repeats the routines `cumchi`, `cumgam`, `gratio`, `erf1`, `erfc1` and `exparg` of DCDFLIB
(Barry W. Brown, James Lovato, Kathy Russell; Department of Biomathematics, The University of
Texas M.D. Anderson Cancer Center), in the C translation that GCTA ships. DCDFLIB is in the
public domain. Its routines for the incomplete gamma function are by Armon H. Morris Jr.,
Naval Surface Weapons Center, Dahlgren, Virginia.

## fast_core

Three crates of [fast_core](https://github.com/fast-genetics/fast_core)
(GPL-3.0-or-later), pinned by tag in `Cargo.toml` (v0.7.0), are compiled into cojo_fast:
`fast_dcdflib` (the chi-square p-value, above), `fast_libm` (the `exp` that `fast_dcdflib`
calls) and `fast_tabix` (the table reader). The notices of what they follow are below and in
the `THIRD_PARTY.md` of fast_core at that tag, which also covers the parts of fast_core that
cojo_fast does not use.

## The GNU C Library (glibc)

fast_core's `fast_libm` reimplements, operation for operation, `exp` of glibc 2.39 as GCC
built it for x86-64 with FMA, so that every platform gives the same bits. It follows
`sysdeps/ieee754/dbl-64/e_exp.c`, `e_exp_data.c` (the tables) and `math_config.h`, which were
written by Szabolcs Nagy of Arm. These files are

    Copyright (C) 2018-2024 Free Software Foundation, Inc.

and part of the GNU C Library, distributed under the GNU Lesser General Public License,
version 2.1 or later (https://www.gnu.org/licenses/). Section 3 of that licence allows a
copy to be placed under the GNU General Public License, version 2 or later, which is what
`fast_libm` does: it is under the GPL, version 3 or later, like cojo_fast. The places
where GCC fused a multiplication into an addition when it built glibc's FMA variant were read
from the machine code of Ubuntu 24.04's `libm.so.6` (package version 2.39-0ubuntu8.12).

`fast_libm` holds more of glibc's maths functions (`log`, `pow`, `sin` and others, some of
them from Sun's fdlibm). cojo_fast calls none of them; their notices are in the
`THIRD_PARTY.md` of fast_core.

## tabix and BGZF

fast_core's `fast_tabix` (which was `src/tabix.rs` and `src/pread.rs` here) reads the BGZF
and `.tbi` formats as specified in the SAM/tabix specifications of the GA4GH
(https://samtools.github.io/hts-specs/). It follows no code of htslib or tabix. Its answer
key is 4,000 windows as tabix of htslib 1.19 (MIT/Expat) prints them, and the `.bgz` and
`.tbi` files of that key were made by the same version. The decompression is done by the
`flate2` crate (below).

## Rust crates

The binary links the crates `rayon`, `memchr`, `flate2` and `md-5` and what they depend on
(`Cargo.lock`), each under the MIT licence, the Apache License 2.0, or both.
