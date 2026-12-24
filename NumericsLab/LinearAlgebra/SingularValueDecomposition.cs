//--------------------------------------------------------------------------
// <copyright file="SingularValueDecomposition.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using NumericsLab.Internals;

namespace NumericsLab.LinearAlgebra;

/// <summary>
/// Class used to calculate the singular value decomposition USV^T of a matrix.
/// </summary>
public class SingularValueDecomposition
{
    /// <summary>
    /// Stores the calculated matrix U.
    /// </summary>
    private readonly NumericMatrix<double> _matrixU;

    /// <summary>
    /// Stores the calculated matrix V.
    /// </summary>
    private readonly NumericMatrix<double> _matrixV;

    /// <summary>
    /// Initializes a new instance of the <see cref="SingularValueDecomposition"/> class.
    /// </summary>
    /// <param name="matrixA">The matrix A to be decomposed.</param>
    public SingularValueDecomposition(ReadOnlyNumericMatrix<double> matrixA)
    {
        if ((matrixA.NumberOfRows <= 0) ||
            (matrixA.NumberOfColumns <= 0))
        {
            throw new ArgumentOutOfRangeException(nameof(matrixA));
        }

        FortranMatrix<double> x = new(matrixA);
        int n = matrixA.NumberOfRows;
        int p = matrixA.NumberOfColumns;

        FortranVector<double> work = new(n);
        int job = 11;
        int mm = Math.Min(n + 1, p);
        FortranVector<double> vectorS = new(mm);
        FortranVector<double> e = new(p);
        FortranMatrix<double> matrixU = new(n, n);
        FortranMatrix<double> matrixV = new(p, p);

        Dsvdc(x, n, p, vectorS, e, matrixU, matrixV, work, job);
        _matrixU = matrixU;
        _matrixV = matrixV;
        SingularValues = new ReadOnlyNumericVector<double>(vectorS, 0..Math.Min(n, p));
    }

    /// <summary>
    /// Gets the singular values.
    /// </summary>
    public ReadOnlyNumericVector<double> SingularValues { get; }

    /// <summary>
    /// Gets the matrix U.
    /// </summary>
    public ReadOnlyNumericMatrix<double> MatrixU => _matrixU;

    /// <summary>
    /// Gets the matrix V.
    /// </summary>
    public ReadOnlyNumericMatrix<double> MatrixV => _matrixV;

    /// <summary>
    /// Gets a column of the U matrix.
    /// </summary>
    /// <param name="i">The zero-based index of the column.</param>
    /// <returns>A read-only numeric vector containing the specified column.</returns>
    public ReadOnlyNumericVector<double> GetMatrixUColumn(int i) => _matrixU.GetColumn(i);

    /// <summary>
    /// Gets the specified column of the matrix V.
    /// </summary>
    /// <param name="i">The zero-based index of the column to retrieve.</param>
    /// <returns>A read-only view of the specified column.</returns>
    public ReadOnlyNumericVector<double> GetMatrixVColumn(int i) => _matrixV.GetColumn(i);

    /// <summary>
    /// Calculates the singular value decomposition of the specified matrix x.
    /// </summary>
    /// <param name="x">The matrix x.</param>
    /// <param name="n">The number of rows of x.</param>
    /// <param name="p">The number of columns of x.</param>
    /// <param name="s">The vector containg the calculated singular values.</param>
    /// <param name="e">The vecor e (see below).</param>
    /// <param name="u">The calculated matrix u.</param>
    /// <param name="v">The calculated matrix v.</param>
    /// <param name="work">The work array.</param>
    /// <param name="job">The job flag (see below).</param>
    private static void Dsvdc(
        FortranMatrix<double> x,
        int n,
        int p,
        FortranVector<double> s,
        FortranVector<double> e,
        FortranMatrix<double> u,
        FortranMatrix<double> v,
        FortranVector<double> work,
        int job)
    {
        /*      LINPACK (http://www.netlib.org/linpack/dsvdc.f)
        // subroutine dsvdc(x,ldx,n,p,s,e,u,ldu,v,ldv,work,job,info)
        // integer ldx,n,p,ldu,ldv,job,info
        // double precision x(ldx,1),s(1),e(1),u(ldu,1),v(ldv,1),work(1)
        //
        //
        // dsvdc is a subroutine to reduce a double precision nxp matrix x
        // by orthogonal transformations u and v to diagonal form.  the
        // diagonal elements s(i) are the singular values of x.  the
        // columns of u are the corresponding left singular vectors,
        // and the columns of v the right singular vectors.
        //
        // on entry
        //
        // x         double precision(ldx,p), where ldx.ge.n.
        // x contains the matrix whose singular value
        // decomposition is to be computed.  x is
        // destroyed by dsvdc.
        //
        // ldx       integer.
        // ldx is the leading dimension of the array x.
        //
        // n         integer.
        // n is the number of rows of the matrix x.
        //
        // p         integer.
        // p is the number of columns of the matrix x.
        //
        // ldu       integer.
        // ldu is the leading dimension of the array u.
        // (see below).
        //
        // ldv       integer.
        // ldv is the leading dimension of the array v.
        // (see below).
        //
        // work      double precision(n).
        // work is a scratch array.
        //
        // job       integer.
        // job controls the computation of the singular
        // vectors.  it has the decimal expansion ab
        // with the following meaning
        //
        // a.eq.0    do not compute the left singular
        // vectors.
        // a.eq.1    return the n left singular vectors
        // in u.
        // a.ge.2    return the first min(n,p) singular
        // vectors in u.
        // b.eq.0    do not compute the right singular
        // vectors.
        // b.eq.1    return the right singular vectors
        // in v.
        //
        // on return
        //
        // s         double precision(mm), where mm=min(n+1,p).
        // the first min(n,p) entries of s contain the
        // singular values of x arranged in descending
        // order of magnitude.
        //
        // e         double precision(p),
        // e ordinarily contains zeros.  however see the
        // discussion of info for exceptions.
        //
        // u         double precision(ldu,k), where ldu.ge.n.  if
        // joba.eq.1 then k.eq.n, if joba.ge.2
        // then k.eq.min(n,p).
        // u contains the matrix of left singular vectors.
        // u is not referenced if joba.eq.0.  if n.le.p
        // or if joba.eq.2, then u may be identified with x
        // in the subroutine call.
        //
        // v         double precision(ldv,p), where ldv.ge.p.
        // v contains the matrix of right singular vectors.
        // v is not referenced if job.eq.0.  if p.le.n,
        // then v may be identified with x in the
        // subroutine call.
        //
        // info      integer.
        // the singular values (and their corresponding
        // singular vectors) s(info+1),s(info+2),...,s(m)
        // are correct (here m=min(n,p)).  thus if
        // info.eq.0, all the singular values and their
        // vectors are correct.  in any event, the matrix
        // b = trans(u)*x*v is the bidiagonal matrix
        // with the elements of s on its diagonal and the
        // elements of e on its super-diagonal (trans(u)
        // is the transpose of u).  thus the singular
        // values of x and b are the same.
        //
        // linpack. this version dated 08/14/78 .
        // correction made to shift 2/84.
        // g.w. stewart, university of maryland, argonne national lab.
        //
        // dsvdc uses the following functions and subprograms.
        //
        // external drot
        // blas daxpy,ddot,dscal,dswap,dnrm2,drotg
        // fortran dabs,dmax1,max0,min0,mod,dsqrt
        //
        // internal variables
        //
        // integer i,iter,j,jobu,k,kase,kk,l,ll,lls,lm1,lp1,ls,lu,m,maxit,
        // mm,mm1,mp1,nct,nctp1,ncu,nrt,nrtp1
        // double precision ddot,t,r
        // double precision b,c,cs,el,emm1,f,g,dnrm2,scale,shift,sl,sm,sn,
        // smm1,t1,test,ztest
        // logical wantu,wantv
        //
        */

        // set the maximum number of iterations.
        int maxit = 30;

        // determine what is to be computed.
        bool wantu = false;
        bool wantv = false;
        int jobu = (job % 100) / 10;
        int ncu = n;
        if (jobu > 1)
        {
            ncu = Math.Min(n, p);
        }

        if (jobu != 0)
        {
            wantu = true;
        }

        if ((job % 10) != 0)
        {
            wantv = true;
        }

        // reduce x to bidiagonal form, storing the diagonal elements
        // in s and the super-diagonal elements in e.
        ////int info;
        int nct = Math.Min(n - 1, p);
        int nrt = Math.Max(0, Math.Min(p - 2, n));
        int lu = Math.Max(nct, nrt);
        if (lu >= 1)
        {
            for (int l = 1; l <= lu; l++)
            {
                int lp1 = l + 1;
                if (l <= nct)
                {
                    // compute the transformation for the l-th column and
                    // place the l-th diagonal in s(l).
                    s[l] = Dnrm2(x, l, l);
                    if (s[l] != 0.0)
                    {
                        if (x[l, l] != 0.0)
                        {
                            s[l] = MyMath.Sign(s[l], x[l, l]);
                        }

                        Dscal(1.0 / s[l], x, l, l);
                        x[l, l] = 1.0 + x[l, l];
                    } // 10

                    s[l] = -s[l];
                } // 20

                if (p >= lp1)
                {
                    for (int j = lp1; j <= p; j++)
                    {
                        if (l <= nct)
                        {
                            if (s[l] != 0.0)
                            {
                                // apply the transformation.
                                double t = -Ddot(l, x, l, x, j) / x[l, l];
                                Daxpy(l, t, x, l, x, j);
                            }
                        } // 30       continue;

                        // place the l-th row of x into  e for the
                        // subsequent calculation of the row transformation.
                        e[j] = x[l, j];
                    } // 40
                } // 50

                if (wantu && (l <= nct))
                {
                    // place the transformation in u for subsequent back
                    // multiplication.
                    for (int i = l; i <= n; i++)
                    {
                        u[i, l] = x[i, l];
                    } // 60
                } // 70

                if (l <= nrt)
                {
                    // compute the l-th row transformation and place the
                    // l-th super-diagonal in e(l).
                    e[l] = Dnrm2(e, lp1);
                    if (e[l] != 0.0)
                    {
                        if (e[lp1] != 0.0)
                        {
                            e[l] = MyMath.Sign(e[l], e[lp1]);
                        }

                        Dscal(1.0 / e[l], e, lp1);
                        e[lp1] = 1.0 + e[lp1];
                    } // 80

                    e[l] = -e[l];
                    if ((lp1 <= n) && (e[l] != 0.0))
                    {
                        // apply the transformation.
                        for (int i = lp1; i <= n; i++)
                        {
                            work[i] = 0.0;
                        } // 90

                        for (int j = lp1; j <= p; j++)
                        {
                            Daxpy(lp1, e[j], x, j, work);
                        } // 100

                        for (int j = lp1; j <= p; j++)
                        {
                            Daxpy(lp1, -e[j] / e[lp1], work, x, j);
                        }
                    } // 120

                    if (wantv)
                    {
                        // place the transformation in v for subsequent
                        // back multiplication.
                        for (int i = lp1; i <= p; i++)
                        {
                            v[i, l] = e[i];
                        }
                    } // 140
                } // 150
            } // 160
        } // 170

        // set up the final bidiagonal matrix or order m.
        int m = Math.Min(p, n + 1);
        int nctp1 = nct + 1;
        int nrtp1 = nrt + 1;
        if (nct < p)
        {
            s[nctp1] = x[nctp1, nctp1];
        }

        if (n < m)
        {
            s[m] = 0.0;
        }

        if (nrtp1 < m)
        {
            e[nrtp1] = x[nrtp1, m];
        }

        e[m] = 0.0;

        // if required, generate u.
        if (wantu)
        {
            if (ncu >= nctp1)
            {
                for (int j = nctp1; j <= ncu; j++)
                {
                    for (int i = 1; i <= n; i++)
                    {
                        u[i, j] = 0.0;
                    } // 180

                    u[j, j] = 1.0;
                } // 190
            } // 200

            if (nct >= 1)
            {
                for (int ll = 1; ll <= nct; ll++)
                {
                    int l = nct - ll + 1;
                    if (s[l] != 0.0)
                    {
                        int lp1 = l + 1;
                        if (ncu >= lp1)
                        {
                            for (int j = lp1; j <= ncu; j++)
                            {
                                double t = -Ddot(l, u, l, u, j) / u[l, l];
                                Daxpy(l, t, u, l, u, j);
                            } // 210
                        } // 220

                        Dscal(-1.0, u, l, l);
                        u[l, l] = 1.0 + u[l, l];
                        int lm1 = l - 1;
                        if (lm1 >= 1)
                        {
                            for (int i = 1; i <= lm1; i++)
                            {
                                u[i, l] = 0.0;
                            } // 230
                        } // 240
                    }
                    else
                    {
                        for (int i = 1; i <= n; i++)
                        {
                            u[i, l] = 0.0;
                        } // 260

                        u[l, l] = 1.0;
                    } // 270
                } // 280
            } // 290
        } // 300

        // if it is required, generate v.
        if (wantv)
        {
            for (int ll = 1; ll <= p; ll++)
            {
                int l = p - ll + 1;
                int lp1 = l + 1;
                if (l <= nrt)
                {
                    if (e[l] != 0.0)
                    {
                        for (int j = lp1; j <= p; j++)
                        {
                            double t = -Ddot(lp1, v, l, v, j) / v[lp1, l];
                            Daxpy(lp1, t, v, l, v, j);
                        } // 310
                    }
                } // 320

                for (int i = 1; i <= p; i++)
                {
                    v[i, l] = 0.0;
                } // 330

                v[l, l] = 1.0;
            } // 340
        } // 350

        // main iteration loop for the singular values.
        int mm = m;
        int iter = 0;
        while (true)
        {
            // 360
            // quit if all the singular values have been found.
            // ...exit
            if (m == 0)
            {
                break;
            }

            // if too many iterations have been performed, set
            // flag and return.
            if (iter >= maxit)
            {
                ////info = m;

                // ......exit
                break;
            } // 370

            // this section of the program inspects for
            // negligible elements in the s and e arrays.  on
            // completion the variables kase and l are set as follows.
            //
            // kase = 1     if s(m) and e(l-1) are negligible and l.lt.m
            // kase = 2     if s(l) is negligible and l.lt.m
            // kase = 3     if e(l-1) is negligible, l.lt.m, and
            // s(l), ..., s(m) are not negligible (qr step).
            // kase = 4     if e(m-1) is negligible (convergence).
            int l = 0;
            for (int ll = 1; ll <= m; ll++)
            {
                l = m - ll;

                // ...exit
                if (l == 0)
                {
                    break;
                }

                double test = Math.Abs(s[l]) + Math.Abs(s[l + 1]);
                double ztest = test + Math.Abs(e[l]);
                if (ztest == test)
                {
                    e[l] = 0.0;

                    // ......exit
                    break;
                } // 380
            } // 390

            // 400
            int kase;
            if (l == m - 1)
            {
                kase = 4;
            }
            else
            {
                int lp1 = l + 1;
                int mp1 = m + 1;
                int ls = 0;
                for (int lls = lp1; lls <= mp1; lls++)
                {
                    ls = m - lls + lp1;

                    // ...exit
                    if (ls == l)
                    {
                        break;
                    }

                    double test = 0.0;
                    if (ls != m)
                    {
                        test += Math.Abs(e[ls]);
                    }

                    if (ls != l + 1)
                    {
                        test += Math.Abs(e[ls - 1]);
                    }

                    double ztest = test + Math.Abs(s[ls]);
                    if (ztest == test)
                    {
                        s[ls] = 0.0;

                        // ......exit
                        break;
                    } // 420
                } // 430

                // 440
                if (ls == l)
                {
                    kase = 3;
                }
                else if (ls == m)
                {
                    kase = 1;
                }
                else
                {
                    kase = 2;
                    l = ls;
                } // 470
            } // 480

            l += 1;

            // perform the task indicated by kase.
            switch (kase)
            {
                // go to (490,520,540,570), kase
                // deflate negligible s(m).
                case 1: // 490
                    int mm1 = m - 1;
                    double f = e[m - 1];
                    e[m - 1] = 0.0;
                    for (int kk = l; kk <= mm1; kk++)
                    {
                        int k = mm1 - kk + l;
                        double t1 = s[k];
                        Drotg(ref t1, ref f, out double cs, out double sn);
                        s[k] = t1;
                        if (k != l)
                        {
                            f = -sn * e[k - 1];
                            e[k - 1] = cs * e[k - 1];
                        } // 500

                        if (wantv)
                        {
                            Drot(1, v, k, v, m, cs, sn);
                        }
                    } // 510

                    break;

                // split at negligible s(l).
                case 2: // 520
                    f = e[l - 1];
                    e[l - 1] = 0.0;
                    for (int k = l; k <= m; k++)
                    {
                        double t1 = s[k];
                        Drotg(ref t1, ref f, out double cs, out double sn);
                        s[k] = t1;
                        f = -sn * e[k];
                        e[k] = cs * e[k];
                        if (wantu)
                        {
                            Drot(1, u, k, u, l - 1, cs, sn);
                        }
                    }

                    break;

                // perform one qr step.
                case 3: // 540
                        // calculate the shift.
                    double scale = MyMath.Max(
                        Math.Abs(s[m]), Math.Abs(s[m - 1]), Math.Abs(e[m - 1]), Math.Abs(s[l]), Math.Abs(e[l]));
                    double sm = s[m] / scale;
                    double smm1 = s[m - 1] / scale;
                    double emm1 = e[m - 1] / scale;
                    double sl = s[l] / scale;
                    double el = e[l] / scale;
                    double b = (((smm1 + sm) * (smm1 - sm)) + Math.Sqr(emm1)) / 2.0;
                    double c = Math.Sqr(sm * emm1);
                    double shift = 0.0;
                    if ((b != 0.0) || (c != 0.0))
                    {
                        shift = Math.Sqrt((b * b) + c);
                        if (b < 0.0)
                        {
                            shift = -shift;
                        }

                        shift = c / (b + shift);
                    } // 550

                    f = ((sl + sm) * (sl - sm)) + shift;
                    double g = sl * el;

                    // chase zeros.
                    mm1 = m - 1;
                    for (int k = l; k <= mm1; k++)
                    {
                        Drotg(ref f, ref g, out double cs, out double sn);
                        if (k != l)
                        {
                            e[k - 1] = f;
                        }

                        f = (cs * s[k]) + (sn * e[k]);
                        e[k] = (cs * e[k]) - (sn * s[k]);
                        g = sn * s[k + 1];
                        s[k + 1] = cs * s[k + 1];
                        if (wantv)
                        {
                            Drot(1, v, k, v, k + 1, cs, sn);
                        }

                        Drotg(ref f, ref g, out cs, out sn);
                        s[k] = f;
                        f = (cs * e[k]) + (sn * s[k + 1]);
                        s[k + 1] = (-sn * e[k]) + (cs * s[k + 1]);
                        g = sn * e[k + 1];
                        e[k + 1] = cs * e[k + 1];
                        if (wantu && (k < n))
                        {
                            Drot(1, u, k, u, k + 1, cs, sn);
                        }
                    } // 560

                    e[m - 1] = f;
                    iter += 1;
                    break;

                // convergence.
                case 4: // 570
                        // make the singular value  positive.
                    if (s[l] < 0.0)
                    {
                        s[l] = -s[l];
                        if (wantv)
                        {
                            Dscal(-1.0, v, 1, l);
                        }
                    } // 580       continue

                    // order the singular value.
                    // 590       if (l .eq. mm) go to 600
                    while (l != mm)
                    {
                        // ...exit
                        if (s[l] >= s[l + 1])
                        {
                            break;
                        }

                        (s[l + 1], s[l]) = (s[l], s[l + 1]);
                        if (wantv && (l < p))
                        {
                            Dswap(1, v, l, v, l + 1);
                        }

                        if (wantu && (l < n))
                        {
                            Dswap(1, u, l, u, l + 1);
                        }

                        l += 1;
                    } // 600

                    iter = 0;
                    m -= 1;
                    break;
            } // 610
        } // 620
    }

    /// <summary>
    /// Scales a vector by a constant. (from BLAS).
    /// </summary>
    /// <param name="da">The scaling constant.</param>
    /// <param name="dx">The vector.</param>
    /// <param name="startIndex">The start index.</param>
    private static void Dscal(
        double da, FortranVector<double> dx, int startIndex)
    {
        for (int ix = startIndex; ix <= dx.Dimensions; ix++)
        {
            dx[ix] = da * dx[ix];
        }
    }

    /// <summary>
    /// Scales a vector by a constant. (from BLAS).
    /// </summary>
    /// <param name="da">The scaling constant.</param>
    /// <param name="dx">The vector.</param>
    /// <param name="startRow">The start row index.</param>
    /// <param name="startColumn">The start column index.</param>
    private static void Dscal(
        double da, FortranMatrix<double> dx, int startRow, int startColumn)
    {
        for (int ir = startRow; ir <= dx.NumberOfRows; ir++)
        {
            dx[ir, startColumn] = da * dx[ir, startColumn];
        }
    }

    /// <summary>
    /// Calculates the euclidean norm of parts of the vector.
    /// </summary>
    /// <param name="x">The vector.</param>
    /// <param name="startIndex">The first element used.</param>
    /// <returns>The euclidean norm of the vector.</returns>
    private static double Dnrm2(FortranVector<double> x, int startIndex)
    {
        /* DOUBLE PRECISION FUNCTION DNRM2(N,X,INCX)
        // .. Scalar Arguments ..
        // INTEGER INCX,N
        // ..
        // .. Array Arguments ..
        // DOUBLE PRECISION X(*)
        // ..
        //
        // Purpose
        // =======
        //
        // DNRM2 returns the euclidean norm of a vector via the function
        // name, so that
        //
        // DNRM2 := sqrt( x'*x )
        //
        //
        // -- This version written on 25-October-1982.
        // Modified on 14-October-1993 to inline the call to DLASSQ.
        // Sven Hammarling, Nag Ltd.
        //
        //
        // .. Parameters ..
        // double precision one,zero
        // parameter (one=1.0d+0,zero=0.0d+0)
        // ..
        // .. Local Scalars ..
        // DOUBLE PRECISION ABSXI,NORM,SCALE,SSQ
        // INTEGER IX
        // ..
        // .. Intrinsic Functions ..
        // INTRINSIC ABS,SQRT
        // ..
        */
        double norm;
        double scale = 0.0;
        double ssq = 1.0;

        // The following loop is equivalent to this call to the LAPACK
        // auxiliary routine:
        // CALL DLASSQ( N, X, INCX, SCALE, SSQ )
        for (int i = startIndex; i <= x.Dimensions; i++)
        {
            if (x[i] != 0.0)
            {
                double absxi = Math.Abs(x[i]);
                if (scale < absxi)
                {
                    ssq = 1.0 + (ssq * Math.Sqr(scale / absxi));
                    scale = absxi;
                }
                else
                {
                    ssq += Math.Sqr(absxi / scale);
                }
            }
        }

        norm = scale * Math.Sqrt(ssq);

        return norm;

        // End of DNRM2.
    }

    /// <summary>
    /// Calculates the euclidean norm of parts of the matrix.
    /// </summary>
    /// <param name="x">The matrix x.</param>
    /// <param name="startRow">The start row.</param>
    /// <param name="startColumn">The start column.</param>
    /// <returns>The calculated value.</returns>
    private static double Dnrm2(FortranMatrix<double> x, int startRow, int startColumn)
    {
        double norm;
        double scale = 0.0;
        double ssq = 1.0;

        // The following loop is equivalent to this call to the LAPACK
        // auxiliary routine:
        // CALL DLASSQ( N, X, INCX, SCALE, SSQ )
        for (int i = startRow; i <= x.NumberOfRows; i++)
        {
            if (x[i, startColumn] != 0.0)
            {
                double absxi = Math.Abs(x[i, startColumn]);
                if (scale < absxi)
                {
                    ssq = 1.0 + (ssq * Math.Sqr(scale / absxi));
                    scale = absxi;
                }
                else
                {
                    ssq += Math.Sqr(absxi / scale);
                }
            }
        }

        norm = scale * Math.Sqrt(ssq);

        return norm;
    }

    /*                  DOUBLE PRECISION FUNCTION DDOT(N,DX,INCX,DY,INCY)
    // .. Scalar Arguments ..
    // INTEGER INCX,INCY,N
    // ..
    // .. Array Arguments ..
    // DOUBLE PRECISION DX(*),DY(*)
    // ..
    //
    // Purpose
    // =======
    //
    // forms the dot product of two vectors.
    //
    // jack dongarra, linpack, 3/11/78.
    // modified 12/3/93, array(1) declarations changed to array(*)
    //
    //
    // .. Local Scalars ..
    // DOUBLE PRECISION DTEMP
    // INTEGER I,IX,IY,M,MP1
    // ..
    // .. Intrinsic Functions ..
    // INTRINSIC MOD
    // ..
    */

    /// <summary>
    /// Forms the dot product of two vectors.
    /// </summary>
    /// <param name="startRow">The start row.</param>
    /// <param name="dx">The matrix dx.</param>
    /// <param name="startColumnX">The start column X.</param>
    /// <param name="dy">The matrix dy.</param>
    /// <param name="startColumnY">The start column Y.</param>
    /// <returns>The calculated value.</returns>
    private static double Ddot(
        int startRow,
        FortranMatrix<double> dx,
        int startColumnX,
        FortranMatrix<double> dy,
        int startColumnY)
    {
        double dtemp = 0.0;

        for (int i = startRow; i <= dx.NumberOfRows; i++)
        {
            dtemp += dx[i, startColumnX] * dy[i, startColumnY];
        }

        return dtemp;
    }

    /*                  SUBROUTINE DAXPY(N,DA,DX,INCX,DY,INCY)
    // .. Scalar Arguments ..
    // DOUBLE PRECISION DA
    // INTEGER INCX,INCY,N
    // ..
    // .. Array Arguments ..
    // DOUBLE PRECISION DX(*),DY(*)
    // ..
    //
    // Purpose
    // =======
    //
    // constant times a vector plus a vector.
    // uses unrolled loops for increments equal to one.
    // jack dongarra, linpack, 3/11/78.
    // modified 12/3/93, array(1) declarations changed to array(*)
    //
    //
    // .. Local Scalars ..
    // INTEGER I,IX,IY,M,MP1
    // ..
    // .. Intrinsic Functions ..
    // INTRINSIC MOD
    // ..
    */

    /// <summary>
    /// Calculates constant times a vector plus a vector.
    /// </summary>
    /// <param name="startRow">The start row.</param>
    /// <param name="da">The constant da.</param>
    /// <param name="dx">The vector dx.</param>
    /// <param name="startColumnX">The start column X.</param>
    /// <param name="dy">The vector dy.</param>
    /// <param name="startColumnY">The start column Y.</param>
    private static void Daxpy(
        int startRow,
        double da,
        FortranMatrix<double> dx,
        int startColumnX,
        FortranMatrix<double> dy,
        int startColumnY)
    {
        if (da == 0.0)
        {
            return;
        }

        for (int i = startRow; i <= dx.NumberOfRows; i++)
        {
            dy[i, startColumnY] = dy[i, startColumnY] + (da * dx[i, startColumnX]);
        }
    }

    /// <summary>
    /// Calculates constant times a vector plus a vector.
    /// </summary>
    /// <param name="startRow">The start row.</param>
    /// <param name="da">The constant da.</param>
    /// <param name="dx">The vector dx.</param>
    /// <param name="dy">The vector dy.</param>
    /// <param name="startColumnY">The start column Y.</param>
    private static void Daxpy(
        int startRow,
        double da,
        FortranVector<double> dx,
        FortranMatrix<double> dy,
        int startColumnY)
    {
        if (da == 0.0)
        {
            return;
        }

        for (int i = startRow; i <= dx.Dimensions; i++)
        {
            dy[i, startColumnY] = dy[i, startColumnY] + (da * dx[i]);
        }
    }

    /// <summary>
    /// Calculates constant times a vector plus a vector.
    /// </summary>
    /// <param name="startRow">The start row.</param>
    /// <param name="da">The constant da.</param>
    /// <param name="dx">The vector dx.</param>
    /// <param name="startColumnX">The start column X.</param>
    /// <param name="dy">The vector dy.</param>
    private static void Daxpy(
        int startRow,
        double da,
        FortranMatrix<double> dx,
        int startColumnX,
        FortranVector<double> dy)
    {
        if (da == 0.0)
        {
            return;
        }

        for (int i = startRow; i <= dx.NumberOfRows; i++)
        {
            dy[i] = dy[i] + (da * dx[i, startColumnX]);
        }
    }

    /// <summary>
    /// Construct givens plane rotation.
    /// </summary>
    /// <param name="da">The elemination parameter da.</param>
    /// <param name="db">The elemination parameter db.</param>
    /// <param name="c">The cosine argument.</param>
    /// <param name="s">The sine argument.</param>
    private static void Drotg(ref double da, ref double db, out double c, out double s)
    {
        /*                  SUBROUTINE DROTG(DA,DB,C,S)
        // .. Scalar Arguments ..
        // DOUBLE PRECISION C,DA,DB,S
        // ..
        //
        // Purpose
        // =======
        //
        // construct givens plane rotation.
        // jack dongarra, linpack, 3/11/78.
        //
        //
        // .. Local Scalars ..
        // DOUBLE PRECISION R,ROE,SCALE,Z
        // ..
        // .. Intrinsic Functions ..
        // INTRINSIC DABS,DSIGN,DSQRT
        // ..
        */
        double roe = db;
        if (Math.Abs(da) > Math.Abs(db))
        {
            roe = da;
        }

        double scale = Math.Abs(da) + Math.Abs(db);
        double r, z;
        if (scale == 0.0)
        {
            c = 1.0;
            s = 0.0;
            r = 0.0;
            z = 0.0;
        }
        else
        {
            r = scale * Math.Sqrt(Math.Sqr(da / scale) + Math.Sqr(db / scale));
            r = MyMath.Sign(1.0, roe) * r;
            c = da / r;
            s = db / r;
            z = 1.0;
            if (Math.Abs(da) > Math.Abs(db))
            {
                z = s;
            }

            if ((Math.Abs(db) > Math.Abs(da)) && (!c.Equals(0.0)))
            {
                z = 1.0 / c;
            }
        }

        da = r;
        db = z;
    }

    /*                  SUBROUTINE DROT(N,DX,INCX,DY,INCY,C,S)
    // .. Scalar Arguments ..
    // DOUBLE PRECISION C,S
    // INTEGER INCX,INCY,N
    // ..
    // .. Array Arguments ..
    // DOUBLE PRECISION DX(*),DY(*)
    // ..
    //
    // Purpose
    // =======
    //
    // applies a plane rotation.
    // jack dongarra, linpack, 3/11/78.
    // modified 12/3/93, array(1) declarations changed to array(*)
    //
    //
    // .. Local Scalars ..
    // DOUBLE PRECISION DTEMP
    // INTEGER I,IX,IY
    // ..
    */

    /// <summary>
    /// Applies a plane rotation.
    /// </summary>
    /// <param name="startRow">The start row.</param>
    /// <param name="dx">The vector dx.</param>
    /// <param name="startColumnX">The start column X.</param>
    /// <param name="dy">The vector dy.</param>
    /// <param name="startColumnY">The start column Y.</param>
    /// <param name="c">The cosine argument.</param>
    /// <param name="s">The sine argument.</param>
    private static void Drot(
        int startRow,
        FortranMatrix<double> dx,
        int startColumnX,
        FortranMatrix<double> dy,
        int startColumnY,
        double c,
        double s)
    {
        for (int i = startRow; i <= dx.NumberOfRows; i++)
        {
            double dtemp = (c * dx[i, startColumnX]) + (s * dy[i, startColumnY]);
            dy[i, startColumnY] = (c * dy[i, startColumnY]) - (s * dx[i, startColumnX]);
            dx[i, startColumnX] = dtemp;
        }
    }

    /*                  SUBROUTINE DSWAP(N,DX,INCX,DY,INCY)
    // .. Scalar Arguments ..
    // INTEGER INCX,INCY,N
    // ..
    // .. Array Arguments ..
    // DOUBLE PRECISION DX(*),DY(*)
    // ..
    //
    // Purpose
    // =======
    //
    // interchanges two vectors.
    //
    // jack dongarra, linpack, 3/11/78.
    // modified 12/3/93, array(1) declarations changed to array(*)
    //
    //
    // .. Local Scalars ..
    // DOUBLE PRECISION DTEMP
    // INTEGER I,IX,IY,M,MP1
    // ..
    // .. Intrinsic Functions ..
    // INTRINSIC MOD
    // ..
    */

    /// <summary>
    /// Interchanges two vectors.
    /// </summary>
    /// <param name="startRow">The start row.</param>
    /// <param name="dx">The vector dx.</param>
    /// <param name="startColumnX">The start column X.</param>
    /// <param name="dy">The vector dy.</param>
    /// <param name="startColumnY">The start column Y.</param>
    private static void Dswap(
        int startRow,
        FortranMatrix<double> dx,
        int startColumnX,
        FortranMatrix<double> dy,
        int startColumnY)
    {
        /*                  SUBROUTINE DSWAP(N,DX,INCX,DY,INCY)
        // .. Scalar Arguments ..
        // INTEGER INCX,INCY,N
        // ..
        // .. Array Arguments ..
        // DOUBLE PRECISION DX(*),DY(*)
        // ..
        //
        // Purpose
        // =======
        //
        // interchanges two vectors.
        //
        // jack dongarra, linpack, 3/11/78.
        // modified 12/3/93, array(1) declarations changed to array(*)
        //
        //
        // .. Local Scalars ..
        // DOUBLE PRECISION DTEMP
        // INTEGER I,IX,IY,M,MP1
        // ..
        // .. Intrinsic Functions ..
        // INTRINSIC MOD
        // ..
        */
        for (int i = startRow; i <= dx.NumberOfRows; i++)
        {
            (dy[i, startColumnY], dx[i, startColumnX]) = (dx[i, startColumnX], dy[i, startColumnY]);
        }
    }
}