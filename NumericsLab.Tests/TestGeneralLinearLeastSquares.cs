using NumericsLab.Fitting;
using NumericsLab.LinearAlgebra;
using Xunit;

namespace NumericsLab.Tests;

public class TestGeneralLinearLeastSquares
{
    private static readonly double[] dataXNorris =
        [
              0.2, 337.4, 118.2, 884.6,  10.1, 226.5, 666.3, 996.3, 448.6,
            777.0, 558.2,   0.4,   0.6, 775.5, 666.9, 338.0, 447.5,  11.6,
            556.0, 228.1, 995.8, 887.6, 120.2,   0.3,   0.3, 556.8, 339.1,
            887.2, 999.0, 779.0,  11.1, 118.3, 229.2, 669.1, 448.9,   0.5
        ];
    private static readonly double[] dataYNorris =
        [
              0.1, 338.8, 118.1, 888.0,   9.2, 228.1, 668.5, 998.5, 449.1,
            778.9, 559.2,   0.3,   0.1, 778.1, 668.8, 339.3, 448.9,  10.8,
            557.7, 228.3, 998.0, 888.8, 119.6,   0.3,   0.6, 557.6, 339.3,
            888.0, 998.5, 778.9,  10.2, 117.6, 228.9, 668.4, 449.2,   0.2
        ];

    [Fact]
    public void TestMethodNorris()
    {
        // taken from https://www.itl.nist.gov/div898/strd/lls/data/Norris.shtml
        double[] standardDeviations = new double[36];
        Array.Fill(standardDeviations, 1.0);

        GeneralLinearLeastSquares generalLinearLeastSquares =
            new(BasisFunctionsNorris, dataXNorris, dataYNorris, standardDeviations);

        IReadOnlyVector<double> parameters = generalLinearLeastSquares.Parameters;
        IReadOnlyVector<double> scaledParameterErrors = generalLinearLeastSquares.GetScaledParameterErrors();
        IReadOnlyMatrix<double> covarianceMatrix = generalLinearLeastSquares.CovarianceMatrix;

        double chiSquare = generalLinearLeastSquares.ChiSquare;
        double chiSquareLRE = AssertHelper.LogarithmOfRelativeError(chiSquare, 26.6173985294224);

        Assert.True(chiSquareLRE > 13.0);

        double residualStandardDeviation = generalLinearLeastSquares.ResidualStandardDeviation;
        double residualStandardDeviationLRE =
            AssertHelper.LogarithmOfRelativeError(residualStandardDeviation, 0.884796396144373);

        Assert.True(residualStandardDeviationLRE > 13.0);

        double param1LRE = AssertHelper.LogarithmOfRelativeError(parameters[0], -0.262323073774029);

        Assert.True(param1LRE > 13.0);

        double param2LRE = AssertHelper.LogarithmOfRelativeError(parameters[1], 1.00211681802045);

        Assert.True(param2LRE > 14.0);

        double param1ErrLRE = AssertHelper.LogarithmOfRelativeError(scaledParameterErrors[0], 0.232818234301152);

        Assert.True(param1ErrLRE > 13.0);

        double param2ErrLRE = AssertHelper.LogarithmOfRelativeError(scaledParameterErrors[1], 0.429796848199937e-3);

        Assert.True(param2ErrLRE > 13.0);
    }

    private static double[] BasisFunctionsNorris(double x) => [1.0, x];


    private static readonly double[] dataXNoInt2 = [4, 5, 6];
    private static readonly double[] dataYNoInt2 = [3, 4, 4];

    [Fact]
    public void TestMethodNoInt2()
    {
        // taken from https://www.itl.nist.gov/div898/strd/lls/data/NoInt2.shtml
        double[] standardDeviations = new double[3];
        Array.Fill(standardDeviations, 1.0);

        GeneralLinearLeastSquares generalLinearLeastSquares =
            new(BasisFunctionsNoInt2, dataXNoInt2, dataYNoInt2, standardDeviations);

        IReadOnlyVector<double> parameters = generalLinearLeastSquares.Parameters;
        Assert.Equal(1, parameters.Dimensions);
        IReadOnlyVector<double> scaledParameterErrors = generalLinearLeastSquares.GetScaledParameterErrors();
        Assert.Equal(1, scaledParameterErrors.Dimensions);
        IReadOnlyMatrix<double> covarianceMatrix = generalLinearLeastSquares.CovarianceMatrix;

        double chiSquare = generalLinearLeastSquares.ChiSquare;
        double chiSquareLRE = AssertHelper.LogarithmOfRelativeError(chiSquare, 0.272727272727273);
        Assert.True(chiSquareLRE > 13.0);

        double residualStandardDeviation = generalLinearLeastSquares.ResidualStandardDeviation;
        double residualStandardDeviationLRE =
            AssertHelper.LogarithmOfRelativeError(residualStandardDeviation, 0.369274472937998);
        Assert.True(residualStandardDeviationLRE > 13.0);

        double param1LRE = AssertHelper.LogarithmOfRelativeError(parameters[0], 0.727272727272727);
        Assert.True(param1LRE > 13.0);

        double param1ErrLRE = AssertHelper.LogarithmOfRelativeError(scaledParameterErrors[0], 0.420827318078432E-01);
        Assert.True(param1ErrLRE > 13.0);
    }

    private static double[] BasisFunctionsNoInt2(double x) => [x];
}
