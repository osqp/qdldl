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

static char* test_empty_column() {
    // A matrix data (second column has no entries)
    QDLDL_int Ap[] = { 0, 1, 1 };
    QDLDL_int Ai[] = { 0 };
    QDLDL_int An = 2;

    QDLDL_int work[2];
    QDLDL_int Lnz[2];
    QDLDL_int etree[2];

    mu_assert("Empty column not detected", QDLDL_etree(An, Ap, Ai, work, Lnz, etree) == -1);

    return 0;
}
