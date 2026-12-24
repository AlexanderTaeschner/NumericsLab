//--------------------------------------------------------------------------
// <copyright file="RootFinderPowell.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using NumericsLab.LinearAlgebra;

namespace NumericsLab.RootFinding;

/// <summary>
/// Class used to find the root of a multidimensionalFunction.
/// </summary>
public static class Powell
{
    /// <summary>
    ///  The machine precision.
    /// </summary>
    private const double Epsmch = 2.22044604926e-16;

    /// <summary>
    /// Root finder.
    /// </summary>
    /// <param name="function">The function.</param>
    /// <param name="initialGuess">The initial guess.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>The root of the function.</returns>
    public static double[] FindRoot(
        MultidimensionalFunction function,
        double[] initialGuess,
        double tolerance)
    {
        FortranVector<double> x = new([.. initialGuess]); // initialize x with a copy of the initial parameters
        int n = x.Dimensions;

        FortranVector<double> fvec = new(n);

        int info =
            Hybrd1(function, n, x, fvec, tolerance);

        return info switch
        {
            0 => throw new InvalidOperationException(
                   "improper input parameters"),
            1 => x.ToArray(),
            2 => throw new InvalidOperationException(
                    "number of calls to fcn has reached or exceeded 200*(n+1)"),
            3 => throw new InvalidOperationException(
                    "tol is too small. no further improvement in " +
                    "the approximate solution x is possible"),
            4 => throw new InvalidOperationException(
                    "iteration is not making good progress, as " +
                    "measured by the improvement from the last " +
                    "five jacobian evaluations"),
            5 => throw new InvalidOperationException(
                    "iteration is not making good progress, as " +
                    "measured by the improvement from the last " +
                    "ten iterations"),
            _ => throw new NotSupportedException(),
        };
    }

    /*
    Minpack Copyright Notice (1999) University of Chicago.  All rights reserved

    Redistribution and use in source and binary forms, with or
    without modification, are permitted provided that the
    following conditions are met:

    1. Redistributions of source code must retain the above
    copyright notice, this list of conditions and the following
    disclaimer.

    2. Redistributions in binary form must reproduce the above
    copyright notice, this list of conditions and the following
    disclaimer in the documentation and/or other materials
    provided with the distribution.

    3. The end-user documentation included with the
    redistribution, if any, must include the following
    acknowledgment:

       "This product includes software developed by the
       University of Chicago, as Operator of Argonne National
       Laboratory.

    Alternately, this acknowledgment may appear in the software
    itself, if and wherever such third-party acknowledgments
    normally appear.

    4. WARRANTY DISCLAIMER. THE SOFTWARE IS SUPPLIED "AS IS"
    WITHOUT WARRANTY OF ANY KIND. THE COPYRIGHT HOLDER, THE
    UNITED STATES, THE UNITED STATES DEPARTMENT OF ENERGY, AND
    THEIR EMPLOYEES: (1) DISCLAIM ANY WARRANTIES, EXPRESS OR
    IMPLIED, INCLUDING BUT NOT LIMITED TO ANY IMPLIED WARRANTIES
    OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE, TITLE
    OR NON-INFRINGEMENT, (2) DO NOT ASSUME ANY LEGAL LIABILITY
    OR RESPONSIBILITY FOR THE ACCURACY, COMPLETENESS, OR
    USEFULNESS OF THE SOFTWARE, (3) DO NOT REPRESENT THAT USE OF
    THE SOFTWARE WOULD NOT INFRINGE PRIVATELY OWNED RIGHTS, (4)
    DO NOT WARRANT THAT THE SOFTWARE WILL FUNCTION
    UNINTERRUPTED, THAT IT IS ERROR-FREE OR THAT ANY ERRORS WILL
    BE CORRECTED.

    5. LIMITATION OF LIABILITY. IN NO EVENT WILL THE COPYRIGHT
    HOLDER, THE UNITED STATES, THE UNITED STATES DEPARTMENT OF
    ENERGY, OR THEIR EMPLOYEES: BE LIABLE FOR ANY INDIRECT,
    INCIDENTAL, CONSEQUENTIAL, SPECIAL OR PUNITIVE DAMAGES OF
    ANY KIND OR NATURE, INCLUDING BUT NOT LIMITED TO LOSS OF
    PROFITS OR LOSS OF DATA, FOR ANY REASON WHATSOEVER, WHETHER
    SUCH LIABILITY IS ASSERTED ON THE BASIS OF CONTRACT, TORT
    (INCLUDING NEGLIGENCE OR STRICT LIABILITY), OR OTHERWISE,
    EVEN IF ANY OF SAID PARTIES HAS BEEN WARNED OF THE
    POSSIBILITY OF SUCH LOSS OR DAMAGES.
    */

    /// <summary>
    /// Find a zero of a system of n nonlinear functions.
    /// </summary>
    /// <param name="fcn">The user-supplied subroutine.</param>
    /// <param name="parameters">The parameters of the function.</param>
    /// <param name="n">The number of functions and variables.</param>
    /// <param name="x">The argument as input and the root as output.</param>
    /// <param name="fvec">The functions evaluated at the output x.</param>
    /// <param name="tol">The tolerance.</param>
    /// <returns>The status info.</returns>
    private static int Hybrd1(
        MultidimensionalFunction fcn,
        int n,
        FortranVector<double> x,
        FortranVector<double> fvec,
        double tol)
    {
        // **********
        //
        // subroutine hybrd1
        //
        // the purpose of hybrd1 is to find a zero of a system of
        // n nonlinear functions in n variables by a modification
        // of the powell hybrid method. this is done by using the
        // more general nonlinear equation solver hybrd. the user
        // must provide a subroutine which calculates the functions.
        // the jacobian is then calculated by a forward-difference
        // approximation.
        //
        // the subroutine statement is
        //
        // subroutine hybrd1(fcn,n,x,fvec,tol,info,wa,lwa)
        //
        // where
        //
        // fcn is the name of the user-supplied subroutine which
        // calculates the functions. fcn must be declared
        // in an external statement in the user calling
        // program, and should be written as follows.
        //
        // subroutine fcn(n,x,fvec,iflag)
        // integer n,iflag
        // double precision x(n),fvec(n)
        // ----------
        // calculate the functions at x and
        // return this vector in fvec.
        // ---------
        // return
        // end
        //
        // the value of iflag should not be changed by fcn unless
        // the user wants to terminate execution of hybrd1.
        // in this case set iflag to a negative integer.
        //
        // n is a positive integer input variable set to the number
        // of functions and variables.
        //
        // x is an array of length n. on input x must contain
        // an initial estimate of the solution vector. on output x
        // contains the final estimate of the solution vector.
        //
        // fvec is an output array of length n which contains
        // the functions evaluated at the output x.
        //
        // tol is a nonnegative input variable. termination occurs
        // when the algorithm estimates that the relative error
        // between x and the solution is at most tol.
        //
        // info is an integer output variable. if the user has
        // terminated execution, info is set to the (negative)
        // value of iflag. see description of fcn. otherwise,
        // info is set as follows.
        //
        // info = 0   improper input parameters.
        //
        // info = 1   algorithm estimates that the relative error
        // between x and the solution is at most tol.
        //
        // info = 2   number of calls to fcn has reached or exceeded
        // 200*(n+1).
        //
        // info = 3   tol is too small. no further improvement in
        // the approximate solution x is possible.
        //
        // info = 4   iteration is not making good progress.
        //
        // wa is a work array of length lwa.
        //
        // lwa is a positive integer input variable not less than
        // (n*(3*n+13))/2.
        //
        // subprograms called
        //
        // user-supplied ...... fcn
        //
        // minpack-supplied ... hybrd
        //
        // argonne national laboratory. minpack project. march 1980.
        // burton s. garbow, kenneth e. hillstrom, jorge j. more
        //
        // **********
        const double Factor = 1.0e2;

        // call hybrd.
        int maxfev = 200 * (n + 1);
        double xtol = tol;
        int ml = n - 1;
        int mu = n - 1;
        double epsfcn = 0.0;
        int mode = 2;

        FortranVector<double> diag = new(n, 1.0);
        FortranVector<double> r = new(n * (n + 1) / 2);
        FortranVector<double> qtf = new(n);

        FortranMatrix<double> fjac = new(n, n);

        int nprint = 0;
        return Hybrd(
            fcn,
            n,
            x,
            fvec,
            xtol,
            maxfev,
            ml,
            mu,
            epsfcn,
            diag,
            mode,
            Factor,
            nprint,
            fjac,
            r,
            qtf);
    }

    /// <summary>
    /// Find a zero of a system of n nonlinear functions.
    /// </summary>
    /// <param name="fcn">The user-supplied subroutine.</param>
    /// <param name="parameters">The parameters of the function.</param>
    /// <param name="n">The number of functions and variables.</param>
    /// <param name="x">The argument as input and the root as output.</param>
    /// <param name="fvec">The functions evaluated at the output x.</param>
    /// <param name="xtol">The tolerance.</param>
    /// <param name="maxfev">Maximum number of function evaluations.</param>
    /// <param name="ml">The number of subdiagonals within the band of the jacobian matrix.</param>
    /// <param name="mu">The number of superdiagonals within the band of the jacobian matrix.</param>
    /// <param name="epsfcn">Epsilon used for step length determination.</param>
    /// <param name="diag">Multiplicative scale factors for the variables if mode = 2 is set.</param>
    /// <param name="mode">Scaling mode (1=internal, 2=user-specified).</param>
    /// <param name="factor">The initial step bound.</param>
    /// <param name="nprint">Print mode.</param>
    /// <param name="fjac">Q matrix of the approximation of the jacobian matrix.</param>
    /// <param name="r">R matrix of the approximation of the jacobian matrix.</param>
    /// <param name="qtf">The vector (q transpose)*fvec.</param>
    /// <returns>The status info.</returns>
    private static int Hybrd(
        MultidimensionalFunction fcn,
        int n,
        FortranVector<double> x,
        FortranVector<double> fvec,
        double xtol,
        int maxfev,
        int ml,
        int mu,
        double epsfcn,
        FortranVector<double> diag,
        int mode,
        double factor,
        int nprint,
        FortranMatrix<double> fjac,
        FortranVector<double> r,
        FortranVector<double> qtf)
    {
        // **********
        //
        // subroutine hybrd
        //
        // the purpose of hybrd is to find a zero of a system of
        // n nonlinear functions in n variables by a modification
        // of the powell hybrid method. the user must provide a
        // subroutine which calculates the functions. the jacobian is
        // then calculated by a forward-difference approximation.
        //
        // the subroutine statement is
        //
        // subroutine hybrd(fcn,n,x,fvec,xtol,maxfev,ml,mu,epsfcn,
        // diag,mode,factor,nprint,info,nfev,fjac,
        // ldfjac,r,lr,qtf,wa1,wa2,wa3,wa4)
        //
        // where
        //
        // fcn is the name of the user-supplied subroutine which
        // calculates the functions. fcn must be declared
        // in an external statement in the user calling
        // program, and should be written as follows.
        //
        // subroutine fcn(n,x,fvec,iflag)
        // integer n,iflag
        // double precision x(n),fvec(n)
        // ----------
        // calculate the functions at x and
        // return this vector in fvec.
        // ---------
        // return
        // end
        //
        // the value of iflag should not be changed by fcn unless
        // the user wants to terminate execution of hybrd.
        // in this case set iflag to a negative integer.
        //
        // n is a positive integer input variable set to the number
        // of functions and variables.
        //
        // x is an array of length n. on input x must contain
        // an initial estimate of the solution vector. on output x
        // contains the final estimate of the solution vector.
        //
        // fvec is an output array of length n which contains
        // the functions evaluated at the output x.
        //
        // xtol is a nonnegative input variable. termination
        // occurs when the relative error between two consecutive
        // iterates is at most xtol.
        //
        // maxfev is a positive integer input variable. termination
        // occurs when the number of calls to fcn is at least maxfev
        // by the end of an iteration.
        //
        // ml is a nonnegative integer input variable which specifies
        // the number of subdiagonals within the band of the
        // jacobian matrix. if the jacobian is not banded, set
        // ml to at least n - 1.
        //
        // mu is a nonnegative integer input variable which specifies
        // the number of superdiagonals within the band of the
        // jacobian matrix. if the jacobian is not banded, set
        // mu to at least n - 1.
        //
        // epsfcn is an input variable used in determining a suitable
        // step length for the forward-difference approximation. this
        // approximation assumes that the relative errors in the
        // functions are of the order of epsfcn. if epsfcn is less
        // than the machine precision, it is assumed that the relative
        // errors in the functions are of the order of the machine
        // precision.
        //
        // diag is an array of length n. if mode = 1 (see
        // below), diag is internally set. if mode = 2, diag
        // must contain positive entries that serve as
        // multiplicative scale factors for the variables.
        //
        // mode is an integer input variable. if mode = 1, the
        // variables will be scaled internally. if mode = 2,
        // the scaling is specified by the input diag. other
        // values of mode are equivalent to mode = 1.
        //
        // factor is a positive input variable used in determining the
        // initial step bound. this bound is set to the product of
        // factor and the euclidean norm of diag*x if nonzero, or else
        // to factor itself. in most cases factor should lie in the
        // interval (.1,100.). 100. is a generally recommended value.
        //
        // nprint is an integer input variable that enables controlled
        // printing of iterates if it is positive. in this case,
        // fcn is called with iflag = 0 at the beginning of the first
        // iteration and every nprint iterations thereafter and
        // immediately prior to return, with x and fvec available
        // for printing. if nprint is not positive, no special calls
        // of fcn with iflag = 0 are made.
        //
        // info is an integer output variable. if the user has
        // terminated execution, info is set to the (negative)
        // value of iflag. see description of fcn. otherwise,
        // info is set as follows.
        //
        // info = 0   improper input parameters.
        //
        // info = 1   relative error between two consecutive iterates
        // is at most xtol.
        //
        // info = 2   number of calls to fcn has reached or exceeded
        // maxfev.
        //
        // info = 3   xtol is too small. no further improvement in
        // the approximate solution x is possible.
        //
        // info = 4   iteration is not making good progress, as
        // measured by the improvement from the last
        // five jacobian evaluations.
        //
        // info = 5   iteration is not making good progress, as
        // measured by the improvement from the last
        // ten iterations.
        //
        // nfev is an integer output variable set to the number of
        // calls to fcn.
        //
        // fjac is an output n by n array which contains the
        // orthogonal matrix q produced by the qr factorization
        // of the final approximate jacobian.
        //
        // ldfjac is a positive integer input variable not less than n
        // which specifies the leading dimension of the array fjac.
        //
        // r is an output array of length lr which contains the
        // upper triangular matrix produced by the qr factorization
        // of the final approximate jacobian, stored rowwise.
        //
        // lr is a positive integer input variable not less than
        // (n*(n+1))/2.
        //
        // qtf is an output array of length n which contains
        // the vector (q transpose)*fvec.
        //
        // wa1, wa2, wa3, and wa4 are work arrays of length n.
        //
        // subprograms called
        //
        // user-supplied ...... fcn
        //
        // minpack-supplied ... dogleg,dpmpar,enorm,fdjac1,
        // qform,qrfac,r1mpyq,r1updt
        //
        // fortran-supplied ... dabs,dmax1,dmin1,min0,mod
        //
        // argonne national laboratory. minpack project. march 1980.
        // burton s. garbow, kenneth e. hillstrom, jorge j. more
        //
        // **********
        int info = 0;

        // check the input parameters for errors.
        if (mode == 2)
        {
            for (int j = 1; j <= n; j++)
            {
                if (diag[j] <= 0.0)
                {
                    throw new ArgumentOutOfRangeException(nameof(diag));
                }
            }
        }

        // evaluate the function at the starting point
        // and calculate its norm.
        fcn(x, fvec);
        int nfev = 1;

        double fnorm = ENorm(n, fvec);

        // determine the number of calls to fcn needed to compute
        // the jacobian matrix.
        int msum = Math.Min(ml + mu + 1, n);

        // initialize iteration counter and monitors.
        int iter = 1;
        int ncsuc = 0;
        int ncfail = 0;
        int nslow1 = 0;
        int nslow2 = 0;

        FortranVector<int> iwa = new(1);
        FortranVector<double> wa1 = new(n);
        FortranVector<double> wa2 = new(n);
        FortranVector<double> wa3 = new(n);
        FortranVector<double> wa4 = new(n);

        double delta = 0.0;
        double xnorm = 0.0;

        // beginning of the outer loop.
        int iflag;
        while (true)
        {
            bool jeval = true;

            // calculate the jacobian matrix.
            iflag = 2;
            Fdjac1(fcn, n, x, fvec, fjac, ml, mu, epsfcn, wa1, wa2);
            nfev += msum;

            // compute the qr factorization of the jacobian.
            QRFac(n, n, fjac, false, iwa, wa1, wa2, wa3);

            // on the first iteration and if mode is 1, scale according
            // to the norms of the columns of the initial jacobian.
            if (iter == 1)
            {
                if (mode != 2)
                {
                    for (int j = 1; j <= n; j++)
                    {
                        diag[j] = wa2[j];
                        if (wa2[j] == 0.0)
                        {
                            diag[j] = 1.0;
                        }
                    }
                }

                // on the first iteration, calculate the norm of the scaled x
                // and initialize the step bound delta.
                for (int j = 1; j <= n; j++)
                {
                    wa3[j] = diag[j] * x[j];
                }

                xnorm = ENorm(n, wa3);
                delta = factor * xnorm;
                if (delta == 0.0)
                {
                    delta = factor;
                }
            }

            // form (q transpose)*fvec and store in qtf.
            for (int i = 1; i <= n; i++)
            {
                qtf[i] = fvec[i];
            }

            for (int j = 1; j <= n; j++)
            {
                if (fjac[j, j] != 0.0)
                {
                    double sum = 0.0;
                    for (int i = j; i <= n; i++)
                    {
                        sum += fjac[i, j] * qtf[i];
                    }

                    double temp = -sum / fjac[j, j];
                    for (int i = j; i <= n; i++)
                    {
                        qtf[i] = qtf[i] + (fjac[i, j] * temp);
                    }
                }
            }

            // copy the triangular factor of the qr factorization into r.
            for (int j = 1; j <= n; j++)
            {
                int l = j;
                int jm1 = j - 1;
                if (jm1 >= 1)
                {
                    for (int i = 1; i <= jm1; i++)
                    {
                        r[l] = fjac[i, j];
                        l = l + n - i;
                    }
                }

                r[l] = wa1[j];
            }

            // accumulate the orthogonal factor in fjac.
            Qform(n, n, fjac, wa1);

            // rescale if necessary.
            if (mode != 2)
            {
                for (int j = 1; j <= n; j++)
                {
                    diag[j] = Math.Max(diag[j], wa2[j]);
                }
            }

            // beginning of the inner loop.
            while (true)
            {
                // if requested, call fcn to enable printing of iterates.
                if (nprint > 0)
                {
                    if ((iter - 1) % nprint == 0)
                    {
                        fcn(x, fvec);
                    }
                }

                // determine the direction p.
                Dogleg(n, r, diag, qtf, delta, wa1, wa2, wa3);

                // store the direction p and x + p. calculate the norm of p.
                for (int j = 1; j <= n; j++)
                {
                    wa1[j] = -wa1[j];
                    wa2[j] = x[j] + wa1[j];
                    wa3[j] = diag[j] * wa1[j];
                }

                double pnorm = ENorm(n, wa3);

                // on the first iteration, adjust the initial step bound.
                if (iter == 1)
                {
                    delta = Math.Min(delta, pnorm);
                }

                // evaluate the function at x + p and calculate its norm.
                iflag = 1;
                fcn(wa2, wa4);
                nfev += 1;
                double fnorm1 = ENorm(n, wa4);

                // compute the scaled actual reduction.
                double actred = -1.0;
                if (fnorm1 < fnorm)
                {
                    actred = 1.0 - Math.Sqr(fnorm1 / fnorm);
                }

                // compute the scaled predicted reduction.
                int l = 1;
                for (int i = 1; i <= n; i++)
                {
                    double sum = 0.0;
                    for (int j = i; j <= n; j++)
                    {
                        sum += r[l] * wa1[j];
                        l += 1;
                    }

                    wa3[i] = qtf[i] + sum;
                }

                double temp = ENorm(n, wa3);
                double prered = 0.0;
                if (temp < fnorm)
                {
                    prered = 1.0 - Math.Sqr(temp / fnorm);
                }

                // compute the ratio of the actual to the predicted
                // reduction.
                double ratio = 0.0;
                if (prered > 0.0)
                {
                    ratio = actred / prered;
                }

                // update the step bound.
                if (ratio < 1.0e-1)
                {
                    ncsuc = 0;
                    ncfail += 1;
                    delta = 5.0e-1 * delta;
                }
                else
                {
                    ncfail = 0;
                    ncsuc += 1;
                    if ((ratio >= 5.0e-1) || (ncsuc > 1))
                    {
                        delta = Math.Max(delta, pnorm / 5.0e-1);
                    }

                    if (Math.Abs(ratio - 1.0) <= 1.0e-1)
                    {
                        delta = pnorm / 5.0e-1;
                    }
                }

                // test for successful iteration.
                if (ratio >= 1.0e-4)
                {
                    // successful iteration. update x, fvec, and their norms.
                    for (int j = 1; j <= n; j++)
                    {
                        x[j] = wa2[j];
                        wa2[j] = diag[j] * x[j];
                        fvec[j] = wa4[j];
                    }

                    xnorm = ENorm(n, wa2);
                    fnorm = fnorm1;
                    iter += 1;
                }

                // determine the progress of the iteration.
                nslow1 += 1;
                if (actred >= 1.0e-3)
                {
                    nslow1 = 0;
                }

                if (jeval)
                {
                    nslow2 += 1;
                }

                if (actred >= 1.0e-1)
                {
                    nslow2 = 0;
                }

                // test for convergence.
                if ((delta <= xtol * xnorm) || (fnorm == 0.0))
                {
                    info = 1;
                }

                if (info != 0)
                {
                    break;
                }

                // tests for termination and stringent tolerances.
                if (nfev >= maxfev)
                {
                    info = 2;
                }

                if (1.0e-1 * Math.Max(1.0e-1 * delta, pnorm) <= Epsmch * xnorm)
                {
                    info = 3;
                }

                if (nslow2 == 5)
                {
                    info = 4;
                }

                if (nslow1 == 10)
                {
                    info = 5;
                }

                if (info != 0)
                {
                    break;
                }

                // criterion for recalculating jacobian approximation
                // by forward differences.
                if (ncfail == 2)
                {
                    break;
                }

                // calculate the rank one modification to the jacobian
                // and update qtf if necessary.
                for (int j = 1; j <= n; j++)
                {
                    double sum = 0.0;
                    for (int i = 1; i <= n; i++)
                    {
                        sum += fjac[i, j] * wa4[i];
                    }

                    wa2[j] = (sum - wa3[j]) / pnorm;
                    wa1[j] = diag[j] * (diag[j] * wa1[j] / pnorm);
                    if (ratio >= 1.0e-4)
                    {
                        qtf[j] = sum;
                    }
                }

                // compute the qr factorization of the updated jacobian.
                _ = R1Updt(n, n, r, wa1, wa2, wa3);
                R1Mpyq(n, n, fjac, wa2, wa3);
                R1Mpyq(n, qtf, wa2, wa3);

                // end of the inner loop.
                jeval = false;
            }

            // end of the outer loop.
            if (info != 0)
            {
                break;
            }
        }

        // termination, either normal or user imposed.
        if (iflag < 0)
        {
            info = iflag;
        }

        if (nprint > 0)
        {
            fcn(x, fvec);
        }

        return info;
    }

    /// <summary>
    /// Calculates the euclidean norm of x.
    /// </summary>
    /// <param name="n">The dimension of x.</param>
    /// <param name="x">The argument.</param>
    /// <returns>The euclidean norm of x.</returns>
    private static double ENorm(int n, FortranVector<double> x)
    {
        // **********
        //
        // function enorm
        //
        // given an n-vector x, this function calculates the
        // euclidean norm of x.
        //
        // the euclidean norm is computed by accumulating the sum of
        // squares in three different sums. the sums of squares for the
        // small and large components are scaled so that no overflows
        // occur. non-destructive underflows are permitted. underflows
        // and overflows do not occur in the computation of the unscaled
        // sum of squares for the intermediate components.
        // the definitions of small, intermediate and large components
        // depend on two constants, rdwarf and rgiant. the main
        // restrictions on these constants are that rdwarf**2 not
        // underflow and rgiant**2 not overflow. the constants
        // given here are suitable for every known computer.
        //
        // the function statement is
        //
        // double precision function enorm(n,x)
        //
        // where
        //
        // n is a positive integer input variable.
        //
        // x is an input array of length n.
        //
        // subprograms called
        //
        // fortran-supplied ... dabs,dsqrt
        //
        // argonne national laboratory. minpack project. march 1980.
        // burton s. garbow, kenneth e. hillstrom, jorge j. more
        //
        // **********
        const double Dwarf = 3.834e-20;
        const double Giant = 1.304e19;

        double s1 = 0.0;
        double s2 = 0.0;
        double s3 = 0.0;
        double maxX1 = 0.0;
        double maxX3 = 0.0;
        double floatn = n;
        double agiant = Giant / floatn;
        for (int i = 1; i <= n; i++)
        {
            double xabs = Math.Abs(x[i]);
            if (!((xabs > Dwarf) && (xabs < agiant)))
            {
                if (xabs > Dwarf)
                {
                    // sum for large components.
                    if (xabs > maxX1)
                    {
                        s1 = 1.0 + (s1 * Math.Sqr(maxX1 / xabs));
                        maxX1 = xabs;
                    }
                    else
                    {
                        s1 += Math.Sqr(xabs / maxX1);
                    }
                }
                else
                {
                    // sum for small components.
                    if (xabs > maxX3)
                    {
                        s3 = 1.0 + (s3 * Math.Sqr(maxX3 / xabs));
                        maxX3 = xabs;
                    }
                    else
                    {
                        if (!xabs.Equals(0.0))
                        {
                            s3 += Math.Sqr(xabs / maxX3);
                        }
                    }
                }
            }
            else
            {
                // sum for intermediate components.
                s2 += xabs * xabs;
            }
        }

        // calculation of norm.
        double enorm =
            !s1.Equals(0.0)
            ? maxX1 * Math.Sqrt(s1 + (s2 / maxX1 / maxX1))
            : !s2.Equals(0.0)
                ? s2 >= maxX3 ? Math.Sqrt(s2 * (1.0 + (maxX3 / s2 * (maxX3 * s3)))) : Math.Sqrt(maxX3 * ((s2 / maxX3) + (maxX3 * s3)))
                : maxX3 * Math.Sqrt(s3);
        return enorm;
    }

    /// <summary>
    /// Computes a forward-difference approximation to the jacobian matrix.
    /// </summary>
    /// <param name="fcn">The user-supplied subroutine.</param>
    /// <param name="n">The number of functions and variables.</param>
    /// <param name="x">Input array.</param>
    /// <param name="fvec">The functions evaluated at x.</param>
    /// <param name="fjac">The approximation to the jacobian matrix evaluated at x.</param>
    /// <param name="ml">The number of subdiagonals within the band of the jacobian matrix.</param>
    /// <param name="mu">The number of superdiagonals within the band of the jacobian matrix.</param>
    /// <param name="epsfcn">Epsilon for step length determination.</param>
    /// <param name="wa1">First work array.</param>
    /// <param name="wa2">Second work array.</param>
    private static void Fdjac1(
        MultidimensionalFunction fcn,
        int n,
        FortranVector<double> x,
        FortranVector<double> fvec,
        FortranMatrix<double> fjac,
        int ml,
        int mu,
        double epsfcn,
        FortranVector<double> wa1,
        FortranVector<double> wa2)
    {
        /* **********

         subroutine fdjac1

         this subroutine computes a forward-difference approximation
         to the n by n jacobian matrix associated with a specified
         problem of n functions in n variables. if the jacobian has
         a banded form, then function evaluations are saved by only
         approximating the nonzero terms.

         the subroutine statement is

         subroutine fdjac1(fcn,n,x,fvec,fjac,ldfjac,iflag,ml,mu,epsfcn,
         wa1,wa2)

         where

         fcn is the name of the user-supplied subroutine which
         calculates the functions. fcn must be declared
         in an external statement in the user calling
         program, and should be written as follows.

         subroutine fcn(n,x,fvec,iflag)
         integer n,iflag
         double precision x(n),fvec(n)
         ----------
         calculate the functions at x and
         return this vector in fvec.
         ----------
         return
         end

         the value of iflag should not be changed by fcn unless
         the user wants to terminate execution of fdjac1.
         in this case set iflag to a negative integer.

         n is a positive integer input variable set to the number
         of functions and variables.

         x is an input array of length n.

         fvec is an input array of length n which must contain the
         functions evaluated at x.

         fjac is an output n by n array which contains the
         approximation to the jacobian matrix evaluated at x.

         ldfjac is a positive integer input variable not less than n
         which specifies the leading dimension of the array fjac.

         iflag is an integer variable which can be used to terminate
         the execution of fdjac1. see description of fcn.

         ml is a nonnegative integer input variable which specifies
         the number of subdiagonals within the band of the
         jacobian matrix. if the jacobian is not banded, set
         ml to at least n - 1.

         epsfcn is an input variable used in determining a suitable
         step length for the forward-difference approximation. this
         approximation assumes that the relative errors in the
         functions are of the order of epsfcn. if epsfcn is less
         than the machine precision, it is assumed that the relative
         errors in the functions are of the order of the machine
         precision.

         mu is a nonnegative integer input variable which specifies
         the number of superdiagonals within the band of the
         jacobian matrix. if the jacobian is not banded, set
         mu to at least n - 1.

         wa1 and wa2 are work arrays of length n. if ml + mu + 1 is at
         least n, then the jacobian is considered dense, and wa2 is
         not referenced.

         subprograms called

         minpack-supplied ... dpmpar

         fortran-supplied ... dabs,dmax1,dsqrt

         argonne national laboratory. minpack project. march 1980.
         burton s. garbow, kenneth e. hillstrom, jorge j. more

         **********

         epsmch is the machine precision.
        */
        double eps = Math.Sqrt(Math.Max(epsfcn, Epsmch));
        int msum = ml + mu + 1;

        if (msum >= n)
        {
            // computation of dense approximate jacobian.
            for (int j = 1; j <= n; j++)
            {
                double temp = x[j];
                double h = eps * Math.Abs(temp);
                if (h == 0.0)
                {
                    h = eps;
                }

                x[j] = temp + h;
                fcn(x, wa1);
                x[j] = temp;
                for (int i = 1; i <= n; i++)
                {
                    fjac[i, j] = (wa1[i] - fvec[i]) / h;
                }
            }
        }
        else
        {
            // computation of banded approximate jacobian.
            for (int k = 1; k <= msum; k++)
            {
                for (int j = k; j <= n; j += msum)
                {
                    wa2[j] = x[j];
                    double h = eps * Math.Abs(wa2[j]);
                    if (h == 0.0)
                    {
                        h = eps;
                    }

                    x[j] = wa2[j] + h;
                }

                fcn(x, wa1);
                for (int j = k; j <= n; j += msum)
                {
                    x[j] = wa2[j];
                    double h = eps * Math.Abs(wa2[j]);
                    if (h == 0.0)
                    {
                        h = eps;
                    }

                    for (int i = 1; i <= n; i++)
                    {
                        fjac[i, j] = 0.0;
                        if ((i >= j - mu) && (i <= j + ml))
                        {
                            fjac[i, j] = (wa1[i] - fvec[i]) / h;
                        }
                    }
                }
            }
        }
    }

    /// <summary>
    /// QR factorization of the m x n matrix a.
    /// </summary>
    /// <param name="m">The dimension m.</param>
    /// <param name="n">The dimension n.</param>
    /// <param name="a">The matrix on input, the result on output.</param>
    /// <param name="pivot">If set to true pivoting is enforced.</param>
    /// <param name="ipvt">The permutation matrix.</param>
    /// <param name="rdiag">The diagional elements of R.</param>
    /// <param name="acnorm">The norms of the corresponding columns of the input matrix a.</param>
    /// <param name="wa">Work array.</param>
    private static void QRFac(
        int m,
        int n,
        FortranMatrix<double> a,
        bool pivot,
        FortranVector<int> ipvt,
        FortranVector<double> rdiag,
        FortranVector<double> acnorm,
        FortranVector<double> wa)
    {
        // **********
        //
        // subroutine qrfac
        //
        // this subroutine uses householder transformations with column
        // pivoting (optional) to compute a qr factorization of the
        // m by n matrix a. that is, qrfac determines an orthogonal
        // matrix q, a permutation matrix p, and an upper trapezoidal
        // matrix r with diagonal elements of nonincreasing magnitude,
        // such that a*p = q*r. the householder transformation for
        // column k, k = 1,2,...,min(m,n), is of the form
        //
        // t
        // i - (1/u(k))*u*u
        //
        // where u has zeros in the first k-1 positions. the form of
        // this transformation and the method of pivoting first
        // appeared in the corresponding linpack subroutine.
        //
        // the subroutine statement is
        //
        // subroutine qrfac(m,n,a,lda,pivot,ipvt,lipvt,rdiag,acnorm,wa)
        //
        // where
        //
        // m is a positive integer input variable set to the number
        // of rows of a.
        //
        // n is a positive integer input variable set to the number
        // of columns of a.
        //
        // a is an m by n array. on input a contains the matrix for
        // which the qr factorization is to be computed. on output
        // the strict upper trapezoidal part of a contains the strict
        // upper trapezoidal part of r, and the lower trapezoidal
        // part of a contains a factored form of q (the non-trivial
        // elements of the u vectors described above).
        //
        // lda is a positive integer input variable not less than m
        // which specifies the leading dimension of the array a.
        //
        // pivot is a logical input variable. if pivot is set true,
        // then column pivoting is enforced. if pivot is set false,
        // then no column pivoting is done.
        //
        // ipvt is an integer output array of length lipvt. ipvt
        // defines the permutation matrix p such that a*p = q*r.
        // column j of p is column ipvt(j) of the identity matrix.
        // if pivot is false, ipvt is not referenced.
        //
        // lipvt is a positive integer input variable. if pivot is false,
        // then lipvt may be as small as 1. if pivot is true, then
        // lipvt must be at least n.
        //
        // rdiag is an output array of length n which contains the
        // diagonal elements of r.
        //
        // acnorm is an output array of length n which contains the
        // norms of the corresponding columns of the input matrix a.
        // if this information is not needed, then acnorm can coincide
        // with rdiag.
        //
        // wa is a work array of length n. if pivot is false, then wa
        // can coincide with rdiag.
        //
        // subprograms called
        //
        // minpack-supplied ... dpmpar,enorm
        //
        // fortran-supplied ... dmax1,dsqrt,min0
        //
        // argonne national laboratory. minpack project. march 1980.
        // burton s. garbow, kenneth e. hillstrom, jorge j. more
        //
        // **********
        // compute the initial column norms and initialize several arrays.
        for (int j = 1; j <= n; j++)
        {
            FortranVector<double> aj = a.GetColumnVector(j);
            acnorm[j] = ENorm(m, aj);
            rdiag[j] = acnorm[j];
            wa[j] = rdiag[j];
            if (pivot)
            {
                ipvt[j] = j;
            }
        }

        // reduce a to r with householder transformations.
        int minmn = Math.Min(m, n);
        for (int j = 1; j <= minmn; j++)
        {
            if (pivot)
            {
                // bring the column of largest norm into the pivot position.
                int kmax = j;
                for (int k = j; k <= n; k++)
                {
                    if (rdiag[k] > rdiag[kmax])
                    {
                        kmax = k;
                    }
                }

                if (kmax != j)
                {
                    for (int i = 1; i <= m; i++)
                    {
                        (a[i, kmax], a[i, j]) = (a[i, j], a[i, kmax]);
                    }

                    rdiag[kmax] = rdiag[j];
                    wa[kmax] = wa[j];
                    (ipvt[kmax], ipvt[j]) = (ipvt[j], ipvt[kmax]);
                }
            }

            // compute the householder transformation to reduce the
            // j-th column of a to a multiple of the j-th unit vector.
            FortranVector<double> aj = a.GetColumnVector(j, j);
            double ajnorm = ENorm(m - j + 1, aj);
            if (!ajnorm.Equals(0.0))
            {
                if (a[j, j] < 0.0)
                {
                    ajnorm = -ajnorm;
                }

                for (int i = j; i <= m; i++)
                {
                    a[i, j] = a[i, j] / ajnorm;
                }

                a[j, j] = a[j, j] + 1.0;

                // apply the transformation to the remaining columns
                // and update the norms.
                int jp1 = j + 1;
                if (n >= jp1)
                {
                    for (int k = jp1; k <= n; k++)
                    {
                        double sum = 0.0;
                        for (int i = j; i <= m; i++)
                        {
                            sum += a[i, j] * a[i, k];
                        }

                        double ajj = a[j, j];
                        double temp = sum / ajj;
                        for (int i = j; i <= m; i++)
                        {
                            a[i, k] = a[i, k] - (temp * a[i, j]);
                        }

                        if (!(!pivot || rdiag[k].Equals(0.0)))
                        {
                            temp = a[j, k] / rdiag[k];
                            rdiag[k] = rdiag[k] * Math.Sqrt(Math.Max(0.0, 1.0 - (temp * temp)));
                            double wak = wa[k];
                            if (5.0e-2 * Math.Sqr(rdiag[k] / wak) <= Epsmch)
                            {
                                rdiag[k] = ENorm(m - j, a.GetColumnVector(jp1, k));
                                wa[k] = rdiag[k];
                            }
                        }
                    }
                }
            }

            rdiag[j] = -ajnorm;
        }
    }

    /// <summary>
    /// Accumulate the m by m orthogonal matrix q from its factored form.
    /// </summary>
    /// <param name="m">The dimension m.</param>
    /// <param name="n">The dimension n.</param>
    /// <param name="q">The matrix q.</param>
    /// <param name="wa">Work array.</param>
    private static void Qform(int m, int n, FortranMatrix<double> q, FortranVector<double> wa)
    {
        /* **********

         subroutine qform

         this subroutine proceeds from the computed qr factorization of
         an m by n matrix a to accumulate the m by m orthogonal matrix
         q from its factored form.

         the subroutine statement is

         subroutine qform(m,n,q,ldq,wa)

         where

         m is a positive integer input variable set to the number
         of rows of a and the order of q.

         n is a positive integer input variable set to the number
         of columns of a.

         q is an m by m array. on input the full lower trapezoid in
         the first min(m,n) columns of q contains the factored form.
         on output q has been accumulated into a square matrix.

         ldq is a positive integer input variable not less than m
         which specifies the leading dimension of the array q.

         wa is a work array of length m.

         subprograms called

         fortran-supplied ... min0

         argonne national laboratory. minpack project. march 1980.
         burton s. garbow, kenneth e. hillstrom, jorge j. more

         **********
         integer i,j,jm1,k,l,minmn,np1
         double precision one,sum,temp,zero
         data one,zero /1.0d0,0.0d0/

         zero out upper triangle of q in the first min(m,n) columns.
        */
        int minmn = Math.Min(m, n);
        if (minmn >= 2)
        {
            for (int j = 2; j <= minmn; j++)
            {
                int jm1 = j - 1;
                for (int i = 1; i <= jm1; i++)
                {
                    q[i, j] = 0.0;
                }
            }
        }

        // initialize remaining columns to those of the identity matrix.
        int np1 = n + 1;
        if (m >= np1)
        {
            for (int j = np1; j <= m; j++)
            {
                for (int i = 1; i <= m; i++)
                {
                    q[i, j] = 0.0;
                }

                q[j, j] = 1.0;
            }
        }

        // accumulate q from its factored form.
        for (int l = 1; l <= minmn; l++)
        {
            int k = minmn - l + 1;
            for (int i = k; i <= m; i++)
            {
                wa[i] = q[i, k];
                q[i, k] = 0.0;
            }

            q[k, k] = 1.0;
            if (!wa[k].Equals(0.0))
            {
                for (int j = k; j <= m; j++)
                {
                    double sum = 0.0;
                    for (int i = k; i <= m; i++)
                    {
                        sum += q[i, j] * wa[i];
                    }

                    double temp = sum / wa[k];
                    for (int i = k; i <= m; i++)
                    {
                        q[i, j] = q[i, j] - (temp * wa[i]);
                    }
                }
            }
        }
    }

    /// <summary>
    /// Minimize (a*x - b) in the least squares sense.
    /// </summary>
    /// <param name="n">The dimension of r.</param>
    /// <param name="r">The matrix r.</param>
    /// <param name="diag">The diagonal elements of the matrix d.</param>
    /// <param name="qtb">The vector (q transpose)*b.</param>
    /// <param name="delta">An upper bound on the euclidean norm of d*x.</param>
    /// <param name="x">The output array.</param>
    /// <param name="wa1">First work array.</param>
    /// <param name="wa2">Second work array.</param>
    private static void Dogleg(
        int n,
        FortranVector<double> r,
        FortranVector<double> diag,
        FortranVector<double> qtb,
        double delta,
        FortranVector<double> x,
        FortranVector<double> wa1,
        FortranVector<double> wa2)
    {
        // **********
        //
        // subroutine dogleg
        //
        // given an m by n matrix a, an n by n nonsingular diagonal
        // matrix d, an m-vector b, and a positive number delta, the
        // problem is to determine the convex combination x of the
        // gauss-newton and scaled gradient directions that minimizes
        // (a*x - b) in the least squares sense, subject to the
        // restriction that the euclidean norm of d*x be at most delta.
        //
        // this subroutine completes the solution of the problem
        // if it is provided with the necessary information from the
        // qr factorization of a. that is, if a = q*r, where q has
        // orthogonal columns and r is an upper triangular matrix,
        // then dogleg expects the full upper triangle of r and
        // the first n components of (q transpose)*b.
        //
        // the subroutine statement is
        //
        // subroutine dogleg(n,r,lr,diag,qtb,delta,x,wa1,wa2)
        //
        // where
        //
        // n is a positive integer input variable set to the order of r.
        //
        // r is an input array of length lr which must contain the upper
        // triangular matrix r stored by rows.
        //
        // lr is a positive integer input variable not less than
        // (n*(n+1))/2.
        //
        // diag is an input array of length n which must contain the
        // diagonal elements of the matrix d.
        //
        // qtb is an input array of length n which must contain the first
        // n elements of the vector (q transpose)*b.
        //
        // delta is a positive input variable which specifies an upper
        // bound on the euclidean norm of d*x.
        //
        // x is an output array of length n which contains the desired
        // convex combination of the gauss-newton direction and the
        // scaled gradient direction.
        //
        // wa1 and wa2 are work arrays of length n.
        //
        // subprograms called
        //
        // minpack-supplied ... dpmpar,enorm
        //
        // fortran-supplied ... dabs,dmax1,dmin1,dsqrt
        //
        // argonne national laboratory. minpack project. march 1980.
        // burton s. garbow, kenneth e. hillstrom, jorge j. more
        //
        // **********
        double temp;

        // first, calculate the gauss-newton direction.
        int jj = (n * (n + 1) / 2) + 1;
        for (int k = 1; k <= n; k++)
        {
            int j = n - k + 1;
            int jp1 = j + 1;
            jj -= k;
            int l = jj + 1;
            double sum = 0.0;
            if (n >= jp1)
            {
                for (int i = jp1; i <= n; i++)
                {
                    sum += r[l] * x[i];
                    l += 1;
                }
            }

            temp = r[jj];
            if (temp == 0.0)
            {
                l = j;
                for (int i = 1; i <= j; i++)
                {
                    temp = Math.Max(temp, Math.Abs(r[l]));
                    l = l + n - i;
                }

                temp = Epsmch * temp;
                if (temp == 0.0)
                {
                    temp = Epsmch;
                }
            }

            x[j] = (qtb[j] - sum) / temp;
        }

        // test whether the gauss-newton direction is acceptable.
        for (int j = 1; j <= n; j++)
        {
            wa1[j] = 0.0;
            wa2[j] = diag[j] * x[j];
        }

        double qnorm = ENorm(n, wa2);
        if (qnorm > delta)
        {
            // the gauss-newton direction is not acceptable.
            // next, calculate the scaled gradient direction.
            int l = 1;
            for (int j = 1; j <= n; j++)
            {
                temp = qtb[j];
                for (int i = j; i <= n; i++)
                {
                    wa1[i] = wa1[i] + (r[l] * temp);
                    l += 1;
                }

                wa1[j] = wa1[j] / diag[j];
            }

            // calculate the norm of the scaled gradient and test for
            // the special case in which the scaled gradient is zero.
            double gnorm = ENorm(n, wa1);
            double sgnorm = 0.0;
            double alpha = delta / qnorm;
            if (!gnorm.Equals(0.0))
            {
                // calculate the point along the scaled gradient
                // at which the quadratic is minimized.
                for (int j = 1; j <= n; j++)
                {
                    wa1[j] = wa1[j] / gnorm / diag[j];
                }

                l = 1;
                for (int j = 1; j <= n; j++)
                {
                    double sum = 0.0;
                    for (int i = j; i <= n; i++)
                    {
                        sum += r[l] * wa1[i];
                        l += 1;
                    }

                    wa2[j] = sum;
                }

                temp = ENorm(n, wa2);
                sgnorm = gnorm / temp / temp;

                // test whether the scaled gradient direction is acceptable.
                alpha = 0.0;
                if (sgnorm < delta)
                {
                    // the scaled gradient direction is not acceptable.
                    // finally, calculate the point along the dogleg
                    // at which the quadratic is minimized.
                    double bnorm = ENorm(n, qtb);
                    temp = bnorm / gnorm * (bnorm / qnorm) * (sgnorm / delta);
                    temp = temp - (delta / qnorm * Math.Sqr(sgnorm / delta))
                          + Math.Sqrt(Math.Sqr(temp - (delta / qnorm))
                                  + ((1.0 - Math.Sqr(delta / qnorm)) * (1.0 - Math.Sqr(sgnorm / delta))));
                    alpha = delta / qnorm * (1.0 - Math.Sqr(sgnorm / delta)) / temp;
                }
            }

            // form appropriate convex combination of the gauss-newton
            // direction and the scaled gradient direction.
            temp = (1.0 - alpha) * Math.Min(sgnorm, delta);
            for (int j = 1; j <= n; j++)
            {
                x[j] = (temp * wa1[j]) + (alpha * x[j]);
            }
        }
    }

    /// <summary>
    /// Determine an orthogonal matrix q such that (s + u*v )*q is again lower trapezoidal.
    /// </summary>
    /// <param name="m">The dimension m.</param>
    /// <param name="n">The dimension n.</param>
    /// <param name="s">The matrix s on input, the result on output.</param>
    /// <param name="u">The vector u.</param>
    /// <param name="v">The vector v.</param>
    /// <param name="w">On output the calculated givens rotation gw(i).</param>
    /// <returns>True if any of the diagonal elements of the output s are zero.</returns>
    private static bool R1Updt(
        int m,
        int n,
        FortranVector<double> s,
        FortranVector<double> u,
        FortranVector<double> v,
        FortranVector<double> w)
    {
        /* **********

         subroutine r1updt

         given an m by n lower trapezoidal matrix s, an m-vector u,
         and an n-vector v, the problem is to determine an
         orthogonal matrix q such that

         t
         (s + u*v )*q

         is again lower trapezoidal.

         this subroutine determines q as the product of 2*(n - 1)
         transformations

         gv(n-1)*...*gv(1)*gw(1)*...*gw(n-1)

         where gv(i), gw(i) are givens rotations in the (i,n) plane
         which eliminate elements in the i-th and n-th planes,
         respectively. q itself is not accumulated, rather the
         information to recover the gv, gw rotations is returned.

         the subroutine statement is

         subroutine r1updt(m,n,s,ls,u,v,w,sing)

         where

         m is a positive integer input variable set to the number
         of rows of s.

         n is a positive integer input variable set to the number
         of columns of s. n must not exceed m.

         s is an array of length ls. on input s must contain the lower
         trapezoidal matrix s stored by columns. on output s contains
         the lower trapezoidal matrix produced as described above.

         ls is a positive integer input variable not less than
         (n*(2*m-n+1))/2.

         u is an input array of length m which must contain the
         vector u.

         v is an array of length n. on input v must contain the vector
         v. on output v(i) contains the information necessary to
         recover the givens rotation gv(i) described above.

         w is an output array of length m. w(i) contains information
         necessary to recover the givens rotation gw(i) described
         above.

         sing is a logical output variable. sing is set true if any
         of the diagonal elements of the output s are zero. otherwise
         sing is set false.

         subprograms called

         minpack-supplied ... dpmpar

         fortran-supplied ... dabs,dsqrt

         argonne national laboratory. minpack project. march 1980.
         burton s. garbow, kenneth e. hillstrom, jorge j. more,
         john l. nazareth

         ********** */

        // giant is the largest magnitude.
        const double Giant = 1.79769313485d + 308;

        // initialize the diagonal element pointer.
        int jj = (n * ((2 * m) - n + 1) / 2) - (m - n);

        // move the nontrivial part of the last column of s into w.
        int l = jj;
        for (int i = n; i <= m; i++)
        {
            w[i] = s[l];
            l += 1;
        }

        // rotate the vector v into a multiple of the n-th unit vector
        // in such a way that a spike is introduced into w.
        int nm1 = n - 1;
        if (nm1 >= 1)
        {
            for (int nmj = 1; nmj <= nm1; nmj++)
            {
                int j = n - nmj;
                jj -= m - j + 1;
                w[j] = 0.0;
                if (!v[j].Equals(0.0))
                {
                    // determine a givens rotation which eliminates the
                    // j-th element of v.
                    double sin, cos, tau;
                    if (Math.Abs(v[n]) < Math.Abs(v[j]))
                    {
                        double cotan = v[n] / v[j];
                        double h = Math.Sqrt(2.5e-1 + (2.5e-1 * cotan * cotan));
                        sin = 5.0e-1 / h;
                        cos = sin * cotan;
                        tau = 1.0;
                        if (Math.Abs(cos) * Giant > 1.0)
                        {
                            tau = 1.0 / cos;
                        }
                    }
                    else
                    {
                        double vn = v[n];
                        double tan = v[j] / vn;
                        double h = Math.Sqrt(2.5e-1 + (2.5e-1 * tan * tan));
                        cos = 5.0e-1 / h;
                        sin = cos * tan;
                        tau = sin;
                    }

                    // apply the transformation to v and store the information
                    // necessary to recover the givens rotation.
                    v[n] = (sin * v[j]) + (cos * v[n]);
                    v[j] = tau;

                    // apply the transformation to s and extend the spike in w.
                    l = jj;
                    for (int i = j; i <= m; i++)
                    {
                        double temp = (cos * s[l]) - (sin * w[i]);
                        w[i] = (sin * s[l]) + (cos * w[i]);
                        s[l] = temp;
                        l += 1;
                    }
                }
            }
        }

        // add the spike from the rank 1 update to w.
        for (int i = 1; i <= m; i++)
        {
            w[i] = w[i] + (v[n] * u[i]);
        }

        // eliminate the spike.
        bool sing = false;
        if (nm1 >= 1)
        {
            for (int j = 1; j <= nm1; j++)
            {
                if (!w[j].Equals(0.0))
                {
                    // determine a givens rotation which eliminates the
                    // j-th element of the spike.
                    double sin, cos, tau;
                    if (Math.Abs(s[jj]) < Math.Abs(w[j]))
                    {
                        double cotan = s[jj] / w[j];
                        double h = Math.Sqrt(2.5e-1 + (2.5e-1 * cotan * cotan));
                        sin = 5.0e-1 / h;
                        cos = sin * cotan;
                        tau = 1.0;
                        if (Math.Abs(cos) * Giant > 1.0)
                        {
                            tau = 1.0 / cos;
                        }
                    }
                    else
                    {
                        double h = s[jj];
                        double tan = w[j] / h;
                        h = Math.Sqrt(2.5e-1 + (2.5e-1 * tan * tan));
                        cos = 5.0e-1 / h;
                        sin = cos * tan;
                        tau = sin;
                    }

                    // apply the transformation to s and reduce the spike in w.
                    l = jj;
                    for (int i = j; i <= m; i++)
                    {
                        double temp = (cos * s[l]) + (sin * w[i]);
                        w[i] = (-sin * s[l]) + (cos * w[i]);
                        s[l] = temp;
                        l += 1;
                    }

                    // store the information necessary to recover the
                    // givens rotation.
                    w[j] = tau;
                }

                // test for zero diagonal elements in the output s.
                if (s[jj] == 0.0)
                {
                    sing = true;
                }

                jj = jj + m - j + 1;
            }
        }

        // move w back into the last column of the output s.
        l = jj;
        for (int i = n; i <= m; i++)
        {
            s[l] = w[i];
            l += 1;
        }

        if (s[jj] == 0.0)
        {
            sing = true;
        }

        return sing;
    }

    /// <summary>
    /// Given an m by n matrix a, this subroutine computes a*q.
    /// </summary>
    /// <param name="m">The dimension m.</param>
    /// <param name="n">The dimension n.</param>
    /// <param name="a">The matrix a on input, the result on output.</param>
    /// <param name="v">The givens rotation gv(i).</param>
    /// <param name="w">The givens rotation gw(i).</param>
    private static void R1Mpyq(int m, int n, FortranMatrix<double> a, FortranVector<double> v, FortranVector<double> w)
    {
        /* **********

         subroutine r1mpyq

         given an m by n matrix a, this subroutine computes a*q where
         q is the product of 2*(n - 1) transformations

         gv(n-1)*...*gv(1)*gw(1)*...*gw(n-1)

         and gv(i), gw(i) are givens rotations in the (i,n) plane which
         eliminate elements in the i-th and n-th planes, respectively.
         q itself is not given, rather the information to recover the
         gv, gw rotations is supplied.

         the subroutine statement is

         subroutine r1mpyq(m,n,a,lda,v,w)

         where

         m is a positive integer input variable set to the number
         of rows of a.

         n is a positive integer input variable set to the number
         of columns of a.

         a is an m by n array. on input a must contain the matrix
         to be postmultiplied by the orthogonal matrix q
         described above. on output a*q has replaced a.

         lda is a positive integer input variable not less than m
         which specifies the leading dimension of the array a.

         v is an input array of length n. v(i) must contain the
         information necessary to recover the givens rotation gv(i)
         described above.

         w is an input array of length n. w(i) must contain the
         information necessary to recover the givens rotation gw(i)
         described above.

         subroutines called

         fortran-supplied ... dabs,dsqrt

         argonne national laboratory. minpack project. march 1980.
         burton s. garbow, kenneth e. hillstrom, jorge j. more

         ********* */

        // apply the first set of givens rotations to a.
        int nm1 = n - 1;
        if (nm1 >= 1)
        {
            for (int nmj = 1; nmj <= nm1; nmj++)
            {
                int j = n - nmj;
                double sin, cos;
                double vj = v[j];
                if (Math.Abs(vj) > 1.0)
                {
                    cos = 1.0 / vj;
                    sin = Math.Sqrt(1.0 - (cos * cos));
                }
                else
                {
                    sin = vj;
                    cos = Math.Sqrt(1.0 - (sin * sin));
                }

                for (int i = 1; i <= m; i++)
                {
                    double temp = (cos * a[i, j]) - (sin * a[i, n]);
                    a[i, n] = (sin * a[i, j]) + (cos * a[i, n]);
                    a[i, j] = temp;
                }
            }

            // apply the second set of givens rotations to a.
            for (int j = 1; j <= nm1; j++)
            {
                double sin, cos;
                double wj = w[j];
                if (Math.Abs(wj) > 1.0)
                {
                    cos = 1.0 / wj;
                    sin = Math.Sqrt(1.0 - (cos * cos));
                }
                else
                {
                    sin = wj;
                    cos = Math.Sqrt(1.0 - (sin * sin));
                }

                for (int i = 1; i <= m; i++)
                {
                    double temp = (cos * a[i, j]) + (sin * a[i, n]);
                    a[i, n] = (-sin * a[i, j]) + (cos * a[i, n]);
                    a[i, j] = temp;
                }
            }
        }
    }

    /// <summary>
    /// Given an n by n matrix a, this subroutine computes a*q.
    /// </summary>
    /// <param name="n">The dimension n.</param>
    /// <param name="a">The matrix a on input, the result on output.</param>
    /// <param name="v">The givens rotation gv(i).</param>
    /// <param name="w">The givens rotation gw(i).</param>
    private static void R1Mpyq(int n, FortranVector<double> a, FortranVector<double> v, FortranVector<double> w)
    {
        /* **********

         subroutine r1mpyq

         given an m by n matrix a, this subroutine computes a*q where
         q is the product of 2*(n - 1) transformations

         gv(n-1)*...*gv(1)*gw(1)*...*gw(n-1)

         and gv(i), gw(i) are givens rotations in the (i,n) plane which
         eliminate elements in the i-th and n-th planes, respectively.
         q itself is not given, rather the information to recover the
         gv, gw rotations is supplied.

         the subroutine statement is

         subroutine r1mpyq(m,n,a,lda,v,w)

         where

         m is a positive integer input variable set to the number
         of rows of a.

         n is a positive integer input variable set to the number
         of columns of a.

         a is an m by n array. on input a must contain the matrix
         to be postmultiplied by the orthogonal matrix q
         described above. on output a*q has replaced a.

         lda is a positive integer input variable not less than m
         which specifies the leading dimension of the array a.

         v is an input array of length n. v(i) must contain the
         information necessary to recover the givens rotation gv(i)
         described above.

         w is an input array of length n. w(i) must contain the
         information necessary to recover the givens rotation gw(i)
         described above.

         subroutines called

         fortran-supplied ... dabs,dsqrt

         argonne national laboratory. minpack project. march 1980.
         burton s. garbow, kenneth e. hillstrom, jorge j. more

         ********* */

        // apply the first set of givens rotations to a.
        int nm1 = n - 1;
        if (nm1 >= 1)
        {
            for (int nmj = 1; nmj <= nm1; nmj++)
            {
                int j = n - nmj;
                double sin, cos;
                double vj = v[j];
                if (Math.Abs(vj) > 1.0)
                {
                    cos = 1.0 / vj;
                    sin = Math.Sqrt(1.0 - (cos * cos));
                }
                else
                {
                    sin = vj;
                    cos = Math.Sqrt(1.0 - (sin * sin));
                }

                double temp = (cos * a[j]) - (sin * a[n]);
                a[n] = (sin * a[j]) + (cos * a[n]);
                a[j] = temp;
            }

            // apply the second set of givens rotations to a.
            for (int j = 1; j <= nm1; j++)
            {
                double sin, cos;
                double wj = w[j];
                if (Math.Abs(wj) > 1.0)
                {
                    cos = 1.0 / wj;
                    sin = Math.Sqrt(1.0 - (cos * cos));
                }
                else
                {
                    sin = wj;
                    cos = Math.Sqrt(1.0 - (sin * sin));
                }

                double temp = (cos * a[j]) + (sin * a[n]);
                a[n] = (-sin * a[j]) + (cos * a[n]);
                a[j] = temp;
            }
        }
    }
}