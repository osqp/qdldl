/*
 * This file is part of QDLDL, a library for performing the LDL^T factorization
 * of a symmetric indefinite matrix.
 *
 * QDLDL is part of the OSQP project, and is available at https://github.com/osqp/qdldl.
 *
 * Copyright 2026, The OSQP developers
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *  http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 *
 * SPDX-License-Identifier: Apache-2.0
 */

static char* test_triangular_solves() {
    // L matrix data, without the unit diagonal:
    // L = [1 0 0; 2 1 0; 3 4 1]
    QDLDL_int   Lp[] = { 0, 2, 3, 3 };
    QDLDL_int   Li[] = { 1, 2, 2 };
    QDLDL_float Lx[] = { 2.0, 3.0, 4.0 };
    QDLDL_int   Ln = 3;

    // RHS for Lx = b and L'x = b, which have the same solution
    QDLDL_float b[] = { 1, 4, 14 };
    QDLDL_float bt[] = { 14, 14, 3 };
    QDLDL_float xsol[] = { 1, 2, 3 };

    // x replaces b during each solve
    QDLDL_Lsolve(Ln, Lp, Li, Lx, b);
    mu_assert("Lsolve accuracy failed", vec_diff_norm(b, xsol, Ln) < QDLDL_TESTS_TOL);

    QDLDL_Ltsolve(Ln, Lp, Li, Lx, bt);
    mu_assert("Ltsolve accuracy failed", vec_diff_norm(bt, xsol, Ln) < QDLDL_TESTS_TOL);

    return 0;
}
