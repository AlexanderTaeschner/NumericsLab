//--------------------------------------------------------------------------
// <copyright file="LinearEquationSolver.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

namespace NumericsLab.LinearAlgebra;

/// <summary>
/// Class used to solve linear equations of the form A*x=b.
/// </summary>
public static class LinearEquationSolver
{
    /// <summary>
    /// Try to solve the linear equation A*x=b.
    /// </summary>
    /// <param name="matrix">The matrix A.</param>
    /// <param name="rightHandSideVector">The right hand side vector b.</param>
    /// <param name="result">The result x.</param>
    /// <returns>True if the solver was sucessful.</returns>
    public static bool TrySolve(ReadOnlyNumericMatrix<double> matrix, ReadOnlyNumericVector<double> rightHandSideVector, out ReadOnlyNumericVector<double> result)
    {
        int n = rightHandSideVector.Dimensions;
        NumericVector<double> solution = new(n);
        NumericVector<int> ips = new(n);

        NumericMatrix<double> a = new(matrix);
        int error = Simq(a, rightHandSideVector, solution, n, 0, ips);

        result = error == 0 ? solution : rightHandSideVector;
        return error == 0;
    }

    /// <summary>
    /// Solution of simultaneous linear equations Ax = b
    /// by Gaussian elimination with partial pivoting.
    /// </summary>
    /// <param name="a">The matrix A.</param>
    /// <param name="b">The vector b.</param>
    /// <param name="x">The solution vector x on output.</param>
    /// <param name="n">The dimension of the matrix.</param>
    /// <param name="mode">Set mode=0 to solve and set mode=-1
    /// to do a new back substitution for different B vector
    /// using the same A matrix previously reduced when mode=0.</param>
    /// <param name="ips">A work array used to store back substitution information
    /// for a next run with flag=-1.</param>
    /// <returns>Zero for success.</returns>
    private static int Simq(NumericMatrix<double> a, ReadOnlyNumericVector<double> b, NumericVector<double> x, int n, int mode, NumericVector<int> ips)
    {
        // CEPHES (http://www.netlib.org/cephes/linalg.tgz)
        /*       simq.c
         *
         * Solution of simultaneous linear equations AX = B
         * by Gaussian elimination with partial pivoting
         *
         *
         *
         * SYNOPSIS:
         *
         * double A[n*n], B[n], X[n];
         * int n, flag;
         * int IPS[];
         * int simq();
         *
         * ercode = simq( A, B, X, n, flag, IPS );
         *
         *
         *
         * DESCRIPTION:
         *
         * B, X, IPS are vectors of length n.
         * A is an n x n matrix (i.e., a vector of length n*n),
         * stored row-wise: that is, A(i,j) = A[ij],
         * where ij = i*n + j, which is the transpose of the normal
         * column-wise storage.
         *
         * The contents of matrix A are destroyed.
         *
         * Set flag=0 to solve.
         * Set flag=-1 to do a new back substitution for different B vector
         * using the same A matrix previously reduced when flag=0.
         *
         * The routine returns nonzero on error; messages are printed.
         *
         *
         * ACCURACY:
         *
         * Depends on the conditioning (range of eigenvalues) of matrix A.
         *
         *
         * REFERENCE:
         *
         * Computer Solution of Linear Algebraic Systems,
         * by George E. Forsythe and Cleve B. Moler; Prentice-Hall, 1967.
         *
         */

        /*       simq 2 */

        // int simq( A, B, X, n, flag, IPS )
        // double A[], B[], X[];
        // int n, flag;
        // int IPS[];
        int i, j, ip;
        int idxpiv = 0;
        int k, kp, kp1;
        double em, q, rownrm, big, size, pivot;

        if (mode < 0)
        {
            return SimqSolve(a, b, x, n, ips);
        }

        /* Initialize IPS and X */
        for (i = 0; i < n; i++)
        {
            ips[i] = i;
            rownrm = 0.0;
            for (j = 0; j < n; j++)
            {
                q = Math.Abs(a[i, j]);
                if (rownrm < q)
                {
                    rownrm = q;
                }
            }

            if (rownrm == 0.0)
            {
                // puts("SIMQ ROWNRM=0");
                return 1;
            }

            x[i] = 1.0 / rownrm;
        }

        /*       simq 3 */
        /* Gaussian elimination with partial pivoting  */

        int nm1 = n - 1;
        for (k = 0; k < nm1; k++)
        {
            big = 0.0;
            for (i = k; i < n; i++)
            {
                ip = ips[i];
                size = Math.Abs(a[ip, k]) * x[ip];
                if (size > big)
                {
                    big = size;
                    idxpiv = i;
                }
            }

            if (big == 0.0)
            {
                // puts("SIMQ BIG=0");
                return 2;
            }

            if (idxpiv != k)
            {
                j = ips[k];
                ips[k] = ips[idxpiv];
                ips[idxpiv] = j;
            }

            kp = ips[k];
            pivot = a[kp, k];
            kp1 = k + 1;
            for (i = kp1; i < n; i++)
            {
                ip = ips[i];
                em = -a[ip, k] / pivot;
                a[ip, k] = -1.0 * em;
                for (j = kp1; j < n; j++)
                {
                    a[ip, j] = a[ip, j] + (em * a[kp, j]);
                }
            }
        }

        /* last element of IPS[n] th row */
        if (a[ips[n - 1], n - 1] == 0.0)
        {
            // puts("SIMQ A[kpn]=0");
            return 3;
        }

        /*       simq 4 */
        /* back substitution */
        return SimqSolve(a, b, x, n, ips);
    }

    /// <summary>
    /// Solve using back substitution.
    /// </summary>
    /// <param name="a">The matrix A.</param>
    /// <param name="b">The vector b.</param>
    /// <param name="x">The solution vector x on output.</param>
    /// <param name="n">The dimension of the matrix.</param>
    /// <param name="ips">A work array used to store back substitution information
    /// for a next run with flag=-1.</param>
    /// <returns>Zero for success.</returns>
    private static int SimqSolve(ReadOnlyNumericMatrix<double> a, ReadOnlyNumericVector<double> b, NumericVector<double> x, int n, ReadOnlyNumericVector<int> ips)
    {
        int iback;
        double sum;
        int ip = ips[0];
        x[0] = b[ip];
        int nm1 = n - 1;
        for (int i = 1; i < n; i++)
        {
            ip = ips[i];
            sum = 0.0;
            for (int j = 0; j < i; j++)
            {
                sum += a[ip, j] * x[j];
            }

            x[i] = b[ip] - sum;
        }

        double h = a[ips[n - 1], n - 1];
        x[n - 1] = x[n - 1] / h;

        for (iback = 1; iback < n; iback++)
        {
            /* i goes (n-1),...,1 */
            int i = nm1 - iback;
            ip = ips[i];
            sum = 0.0;
            for (int j = i + 1; j < n; j++)
            {
                sum += a[ip, j] * x[j];
            }

            h = a[ip, i];
            x[i] = (x[i] - sum) / h;
        }

        return 0;
    }
}
