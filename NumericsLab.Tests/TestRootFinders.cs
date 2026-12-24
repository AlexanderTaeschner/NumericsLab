using NumericsLab.LinearAlgebra;
using NumericsLab.RootFinding;
using System.Globalization;
using Xunit;

namespace NumericsLab.Tests;

[Flags]
public enum RootFinders
{
    Brent = 8, // zeroin (1D!)
    Powell = 16, // hybrd1,
    Constraint = 32
}

/// <summary>
/// Test of several root finders.
/// </summary>
public class TestRootFinders
{
    // the functions OneeqX and TwoeqX are taken from
    // http://www.polymath-software.com/library/problemlist.shtml
    [Fact]
    public void TestOneeq1()
    {
        this.TestOneEquation(
            TestFunctionOneEq1,
            0.1,
            0.9,
            0.27775954284172066,  // from Wolfram Alpha
            new double[5] { 11, 11, 12, 15, 12 },
            RootFinders.Brent |
            RootFinders.Powell);
    }

    [Fact]
    public void TestOneeq3()
    {
        this.TestOneEquation(
            TestFunctionOneEq3,
            550.0,
            560.0,
            551.773822885233,
            new double[5] { 8, 8, -1, 8, 8 },
            RootFinders.Brent |
            RootFinders.Powell);
    }

    [Fact]
    public void TestOneeq6a()
    {
        this.TestOneEquation(
            TestFunctionOneEq6a,
            0.1,
            0.3,
            0.174749531708621,
            new double[5] { 7, 7, 7, 7, 7 },
            RootFinders.Brent |
            RootFinders.Powell);
    }

    [Fact]
    public void TestOneeq7()
    {
        this.TestOneEquation(
            TestFunctionOneEq7,
            0.71,
            0.79,
            0.7573962462537539, // from Wolfram Alpha
            new double[5] { 8, 15, 13, 15, 13 },
            RootFinders.Brent |
            RootFinders.Powell);
    }

    [Fact]
    public void TestBrent1()
    {
        this.TestOneEquation(
            TestFunctionBrent1,
            2.0,
            3.0,
            2.0945514815423265, // from Wolfram Alpha
            new double[5] { 11, 11, 14, 15, 14 },
            RootFinders.Brent |
            RootFinders.Powell);
    }

    [Fact]
    public void TestBrent2()
    {
        this.TestOneEquation(
            TestFunctionBrent2,
            -1.0,
            3.0,
            0.7390851332151606416553120877, // from Wolfram Alpha
            new double[5] { 9, 9, 9, 15, 15 },
            RootFinders.Brent |
            RootFinders.Powell);
    }

    [Fact]
    public void TestBrent3()
    {
        this.TestOneEquation(
            TestFunctionBrent3,
            -1.0,
            1.1,
            0.0,
            new double[5] { 2, 2, 2, 8, 7 },
            RootFinders.Brent |
            RootFinders.Powell);
    }

    [Fact]
    public void TestTwoeq1()
    {
        this.TestMultipleEquations(
            TestFunctionTwoEq1,
            new double[] { 0.04, 0.001 },
            new double[] { 0.0389653029101, 0.0045905347283 },
            new double[5] { 9, 12, -1, -1, 9 },
            RootFinders.Powell);
    }


    [Fact]
    public void TestTeneq1a()
    {
        this.TestMultipleEquations(
            TestFunctionTeneq1a,
            new double[10] { 1.0, 1.0, 10.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
            new double[10] {
                2.88010599840556, 3.95067493980017, 19.9841296101664,
                0.11989400159444, 0.03174077966720, 0.00468458194156,
                0.03048397912369, 0.01608812124188, 0.12055939838135,
                0.00104378152368 },
            new double[5] { 9, 8, -1, -1, 8 },
            RootFinders.Constraint);
    }

    [Fact]
    public void Test14eq1()
    {
        this.TestMultipleEquations(
            TestFunction14Eq1,
            new double[14] { 0.5, 0.4, 0.3, 0.3, 0.4, 0.5, 145, 190, 210, 200, 200, 1, 1, 1 },
            new double[14] {
                0.57902594925514, 0.39569120229748, 0.27186578944464,
                0.42097405074479, 0.60430879770252, 0.72813421055536,
                186.378525897475, 200.526868526979, 211.486095297259,
                200.167501447086, 169.064015709595, 1.08137588467567,
                1.06683987591090, 1.04952829661125 },
            new double[5] { 9, 8, -1, -1, 8 },
            RootFinders.Powell);
    }

    public void TestOneEquation(
        MultidimensionalFunction function,
        double lowerLimit,
        double upperLimit,
        double expectedResult,
        double[] minimumLogarithmOfRelativeError,
        RootFinders useRootFinders)
    {
        Assert.True(minimumLogarithmOfRelativeError != null);
        Assert.True(minimumLogarithmOfRelativeError.Length == 5);

        double[] initialGuess = [0.5 * (lowerLimit + upperLimit)];
        double functionTolerance = 1.0e-7;

        if ((useRootFinders & RootFinders.Brent) == RootFinders.Brent)
        {
                NumericVector<double> resultArray = new(1);
            double wrappedFunction(double argument)
            {
                function(
                    new double[] { argument }, resultArray);
                return resultArray[0];
            }

            // Use Brent method (zeroin):
            double result = Brent.FindRoot(
wrappedFunction,
                lowerLimit,
                upperLimit,
                0.0);

            double lre = AssertHelper.LogarithmOfRelativeError(result, expectedResult);
            Assert.True(
                lre >= minimumLogarithmOfRelativeError[3],
                "zeroin failed: LRE = " +
                lre.ToString(CultureInfo.InvariantCulture) +
                "; expected result - calculated result = " +
                expectedResult.ToString(CultureInfo.InvariantCulture) + " - " +
                result.ToString(CultureInfo.InvariantCulture) + " = " +
                (expectedResult - result).ToString(CultureInfo.InvariantCulture));
        }

        if ((useRootFinders & RootFinders.Powell) == RootFinders.Powell)
        {
            // Use Powell method (hybrd1):
            double[] result = Powell.FindRoot(
                function,
                initialGuess,
                functionTolerance);

            double lre = AssertHelper.LogarithmOfRelativeError(result[0], expectedResult);
            Assert.True(
                lre >= minimumLogarithmOfRelativeError[4],
                "hybrd1 failed: LRE = " + lre.ToString(CultureInfo.InvariantCulture));
        }
    }

    public void TestMultipleEquations(
        MultidimensionalFunction function,
        double[] initialValues,
        double[] expectedResults,
        double[] minimumLogarithmOfRelativeError,
        RootFinders useRootFinders)
    {
        Assert.True(minimumLogarithmOfRelativeError != null);
        Assert.True(minimumLogarithmOfRelativeError.Length == 5);

        const double FunctionTolerance = 1.0e-9;

        if ((useRootFinders & RootFinders.Brent) == RootFinders.Brent)
        {
            throw new NotSupportedException("Brent works only for 1D!!!");
        }

        if ((useRootFinders & RootFinders.Powell) == RootFinders.Powell)
        {
            // Use Powell method (hybrd1):
            double[] result = Powell.FindRoot(
                function,
                initialValues,
                FunctionTolerance);

            for (int i = 0; i < expectedResults.Length; i++)
            {
                double lre = AssertHelper.LogarithmOfRelativeError(result[i], expectedResults[i]);
                Assert.True(
                    lre >= minimumLogarithmOfRelativeError[4],
                    "hybrd1 failed: LRE = " + lre.ToString(CultureInfo.InvariantCulture) + ", " +
                    result[i].ToString(CultureInfo.InvariantCulture) + " != " +
                    expectedResults[i].ToString(CultureInfo.InvariantCulture));
            }
        }

        if ((useRootFinders & RootFinders.Constraint) == RootFinders.Constraint)
        {
            // Use CONEL method:
            int n = expectedResults.Length;
            ConstraintType[] constraints = new ConstraintType[n];
            for (int i = 0; i < expectedResults.Length; i++)
            {
                constraints[i] = ConstraintType.AbsoluteConstraint;
            }

            (ConstraintRootFinderStatus Status, double[] Roots, double[] FunctionResults) constraintRootFinder =
                ConstraintRoot.FindRoot(
                    function,
                    null,
                    initialValues,
                    constraints,
                    null,
                    500,
                    1.0e-5);

            Assert.True(constraintRootFinder.Status == ConstraintRootFinderStatus.Converged);

            double[] result = constraintRootFinder.Roots;

            for (int i = 0; i < expectedResults.Length; i++)
            {
                double lre = AssertHelper.LogarithmOfRelativeError(result[i], expectedResults[i]);
                Assert.True(
                    lre >= 11.0,
                    "CONLES failed: LRE = " + lre.ToString(CultureInfo.InvariantCulture) + ", " +
                    result[i].ToString(CultureInfo.InvariantCulture) + " != " +
                    expectedResults[i].ToString(CultureInfo.InvariantCulture));
            }
        }
    }

    private void TestFunctionOneEq1(
        ReadOnlyNumericVector<double> argument, NumericVector<double> resultValues)
    {
        Assert.NotNull(argument);
        Assert.Equal(1, argument.Dimensions);
        Assert.Equal(1, resultValues.Dimensions);

        double z = argument[0];

        resultValues[0] =
            (8.0 * Math.Sqr(4.0 - z) * Math.Sqr(z) / (Math.Sqr(6.0 - 3.0 * z) * (2.0 - z))) - 0.186;
    }

    private void TestFunctionOneEq3(
        ReadOnlyNumericVector<double> argument, NumericVector<double> resultValues)
    {
        Assert.NotNull(argument);
        Assert.Equal(1, argument.Dimensions);
        Assert.Equal(1, resultValues.Dimensions);

        double T = argument[0];

        resultValues[0] = Math.Exp(21000.0 / T) / Math.Sqr(T) - 1.11e11;
    }

    private void TestFunctionOneEq6a(
        ReadOnlyNumericVector<double> argument, NumericVector<double> resultValues)
    {
        Assert.NotNull(argument);
        Assert.Equal(1, argument.Dimensions);
        Assert.Equal(1, resultValues.Dimensions);

        double V = argument[0];

        const double R = 0.08205;
        const double T = 273.0;
        const double B0 = 0.05587;
        const double A0 = 2.2769;
        const double C = 128300.0;
        const double Beta = R * T * B0 - A0 - R * C / (T * T);
        const double B = -0.01587;
        const double A = 0.01855;
        const double Gama = -R * T * B0 * B + A0 * A - R * C * B0 / (T * T);
        const double Delta = R * B0 * B * C / (T * T);
        const double P = 100.0;
        resultValues[0] = R * T / V + Beta / (V * V) + Gama / (V * V * V) + Delta / (V * V * V * V) - P;
    }

    private void TestFunctionOneEq7(
        ReadOnlyNumericVector<double> argument, NumericVector<double> resultValues)
    {
        Assert.NotNull(argument);
        Assert.Equal(1, argument.Dimensions);
        Assert.Equal(1, resultValues.Dimensions);

        double x = argument[0];

        resultValues[0] = x / (1.0 - x) - 5.0 * Math.Log(0.4 * (1.0 - x) / (0.4 - 0.5 * x)) + 4.45977;
    }

    private void TestFunctionBrent1(
        ReadOnlyNumericVector<double> argument, NumericVector<double> resultValues)
    {
        Assert.NotNull(argument);
        Assert.Equal(1, argument.Dimensions);
        Assert.Equal(1, resultValues.Dimensions);

        double x = argument[0];

        resultValues[0] = x * x * x - 2.0 * x - 5.0;
    }

    private void TestFunctionBrent2(
        ReadOnlyNumericVector<double> argument, NumericVector<double> resultValues)
    {
        Assert.NotNull(argument);
        Assert.Equal(1, argument.Dimensions);
        Assert.Equal(1, resultValues.Dimensions);

        double x = argument[0];

        resultValues[0] = Math.Cos(x) - x;
    }

    private void TestFunctionBrent3(
        ReadOnlyNumericVector<double> argument, NumericVector<double> resultValues)
    {
        Assert.NotNull(argument);
        Assert.Equal(1, argument.Dimensions);
        Assert.Equal(1, resultValues.Dimensions);

        double x = argument[0];

        resultValues[0] = Math.Sin(x) - x;
    }

    private void TestFunctionTwoEq1(
        ReadOnlyNumericVector<double> argument, NumericVector<double> resultValues)
    {
        Assert.NotNull(argument);
        Assert.Equal(2, argument.Dimensions);
        Assert.Equal(2, resultValues.Dimensions);

        double D = argument[0];
        double fF = argument[1];

        const double dp = 103000.0;
        const double L = 100.0;
        const double T = 25.0 + 273.15;
        const double Q = 0.0025;
        const double pi = 3.1416;
        const double rho = 46.048 + T * (9.418 + T * (-0.0329 + T * (4.882e-5 - T * 2.895e-8)));
        double vis = Math.Exp(-10.547 + 541.69 / (T - 144.53));
        double v = Q / (pi * Math.Sqr(D) / 4.0);
        double kvis = vis / rho;
        double Re = v * D / kvis;
        resultValues[0] = -dp / rho + 2.0 * fF * v * v * L / D;
        resultValues[1] = (Re < 2100.0) ? (fF - 16.0 / Re) : (fF - 1.0 / Math.Sqr(4.0 * Math.Log10(Re * Math.Sqrt(fF)) - 0.4));
    }

    private void TestFunctionTeneq1a(
        ReadOnlyNumericVector<double> argument, NumericVector<double> resultValues)
    {
        Assert.NotNull(argument);
        Assert.Equal(10, argument.Dimensions);
        Assert.Equal(10, resultValues.Dimensions);

        double x1 = argument[0];
        double x2 = argument[1];
        double x3 = argument[2];
        double x4 = argument[3];
        double x5 = argument[4];
        double x6 = argument[5];
        double x7 = argument[6];
        double x8 = argument[7];
        double x9 = argument[8];
        double x10 = argument[9];
        double xs = x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10;

        double R = 10.0;

        resultValues[0] = x1 + x4 - 3.0;
        resultValues[1] = 2.0 * x1 + x2 + x4 + x7 + x8 + x9 + 2 * x10 - R;
        resultValues[2] = 2.0 * x2 + 2.0 * x5 + x6 + x7 - 8.0;
        resultValues[3] = 2.0 * x3 + x5 - 4.0 * R;
        resultValues[4] = x1 * x5 - 0.193 * x2 * x4;
        resultValues[5] = x6 * Math.Sqrt(x2) - 0.002597 * Math.Sqrt(x2 * x4 * xs);
        resultValues[6] = x7 * Math.Sqrt(x4) - 0.003448 * Math.Sqrt(x1 * x4 * xs);
        resultValues[7] = x8 * x4 - 1.799e-5 * x2 * xs;
        resultValues[8] = x9 * x4 - 0.0002155 * x1 * Math.Sqrt(x3 * xs);
        resultValues[9] = x10 * x4 * x4 - 3.846e-5 * x4 * x4 * xs;
    }

    private void TestFunction14Eq1(
        ReadOnlyNumericVector<double> argument, NumericVector<double> resultValues)
    {
        Assert.NotNull(argument);
        Assert.Equal(14, argument.Dimensions);
        Assert.Equal(14, resultValues.Dimensions);

        double x11 = argument[0];
        double x12 = argument[1];
        double x13 = argument[2];
        double x21 = argument[3];
        double x22 = argument[4];
        double x23 = argument[5];
        double t1 = argument[6];
        double t2 = argument[7];
        double t3 = argument[8];
        double tf = argument[9];
        double t0 = argument[10];
        double V1 = argument[11];
        double V2 = argument[12];
        double V3 = argument[13];

        const double D = 0.25;
        const double F = 1;
        const double B = 0.75;

        double L0 = V1 - D;
        double L1 = V2 - D;
        double L2 = V3 + F - D;
        double L3 = B;

        const double P = 760 * 120 / 14.7;

        double k11 = Math.Pow(10.0, (6.80776 - 935.77 / ((t1 - 32) * 5 / 9 + 238.789))) / P;
        double k12 = Math.Pow(10.0, (6.80776 - 935.77 / ((t2 - 32) * 5 / 9 + 238.789))) / P;
        double k13 = Math.Pow(10.0, (6.80776 - 935.77 / ((t3 - 32) * 5 / 9 + 238.789))) / P;
        double k21 = Math.Pow(10.0, (6.85296 - 1064.84 / ((t1 - 32) * 5 / 9 + 232.012))) / P;
        double k22 = Math.Pow(10.0, (6.85296 - 1064.84 / ((t2 - 32) * 5 / 9 + 232.012))) / P;
        double k23 = Math.Pow(10.0, (6.85296 - 1064.84 / ((t3 - 32) * 5 / 9 + 232.012))) / P;
        double k1f = Math.Pow(10.0, (6.80776 - 935.77 / ((tf - 32) * 5 / 9 + 238.789))) / P;
        double k2f = Math.Pow(10.0, (6.85296 - 1064.84 / ((tf - 32) * 5 / 9 + 232.012))) / P;
        double k10 = Math.Pow(10.0, (6.80776 - 935.77 / ((t0 - 32) * 5 / 9 + 238.789))) / P;
        double k20 = Math.Pow(10.0, (6.85296 - 1064.84 / ((tf - 32) * 5 / 9 + 232.012))) / P;

        const double z1 = 0.40;
        const double z2 = 1 - z1;

        double hl1 = t1 * (29.6 + 0.04 * t1) * x11 + t1 * (38.5 + 0.025 * t1) * x21;
        double hv1 = (8003 + t1 * (43.8 - 0.04 * t1)) * k11 * x11 + (12004 + t1 * (31.7 + 0.007 * t1)) * k21 * x21;
        double hl2 = t2 * (29.6 + 0.04 * t2) * x12 + t2 * (38.5 + 0.025 * t2) * x22;
        double hv2 = (8003 + t2 * (43.8 - 0.04 * t2)) * k12 * x12 + (12004 + t2 * (31.7 + 0.007 * t2)) * k22 * x22;
        double hl3 = t3 * (29.6 + 0.04 * t3) * x13 + t3 * (38.5 + 0.025 * t3) * x23;
        double hv3 = (8003 + t3 * (43.8 - 0.04 * t3)) * k13 * x13 + (12004 + t3 * (31.7 + 0.007 * t3)) * k23 * x23;
        double hf = tf * (29.6 + 0.04 * tf) * z1 + tf * (38.5 + 0.025 * tf) * z2;
        double h0 = t0 * (29.6 + 0.04 * t0) * k10 * k11 * x11 + t0 * (38.5 + 0.025 * t0) * k20 * k21 * x21;
        double Q = 10000;
        double y11 = k11 * x11;
        double y12 = k12 * x12;
        double rec = y11 * D / (z1 * F);

        resultValues[0] = -((V1 - L0) * k11 + L1) * x11 + V2 * k12 * x12;
        resultValues[1] = L1 * x11 - (V2 * k12 + L2) * x12 + V3 * k13 * x13 + z1 * F;
        resultValues[2] = L2 * x12 - (V3 * k13 + B) * x13;
        resultValues[3] = -((V1 - L0) * k21 + L1) * x21 + V2 * k22 * x22;
        resultValues[4] = L1 * x21 - (V2 * k22 + L2) * x22 + V3 * k23 * x23 + z2 * F;
        resultValues[5] = L2 * x22 - (V3 * k23 + B) * x23;
        resultValues[6] = k11 * x11 + k21 * x21 - 1;
        resultValues[7] = k12 * x12 + k22 * x22 - 1;
        resultValues[8] = k13 * x13 + k23 * x23 - 1;
        resultValues[9] = k1f * z1 + k2f * z2 - 1;
        resultValues[10] = k10 * k11 * x11 + k20 * k21 * x21 - 1;
        resultValues[11] = -V1 * hv1 + V2 * hv2 - L1 * hl1 + L0 * h0;
        resultValues[12] = -V2 * hv2 + V3 * hv3 + hf + L1 * hl1 - L2 * hl2;
        resultValues[13] = -V3 * hv3 + Q + L2 * hl2 - L3 * hl3;
    }
}
