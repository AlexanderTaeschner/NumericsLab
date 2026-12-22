using NumericsLab.Fitting;
using NumericsLab.LinearAlgebra;
using Xunit;

namespace NumericsLab.Tests;

public class TestGeneralLinearLeastSquares
{
    private static readonly double[] dataXNorris = new double[]
        {
              0.2, 337.4, 118.2, 884.6,  10.1, 226.5, 666.3, 996.3, 448.6,
            777.0, 558.2,   0.4,   0.6, 775.5, 666.9, 338.0, 447.5,  11.6,
            556.0, 228.1, 995.8, 887.6, 120.2,   0.3,   0.3, 556.8, 339.1,
            887.2, 999.0, 779.0,  11.1, 118.3, 229.2, 669.1, 448.9,   0.5
        };
    private static readonly double[] dataYNorris = new double[]
        {
              0.1, 338.8, 118.1, 888.0,   9.2, 228.1, 668.5, 998.5, 449.1,
            778.9, 559.2,   0.3,   0.1, 778.1, 668.8, 339.3, 448.9,  10.8,
            557.7, 228.3, 998.0, 888.8, 119.6,   0.3,   0.6, 557.6, 339.3,
            888.0, 998.5, 778.9,  10.2, 117.6, 228.9, 668.4, 449.2,   0.2
        };

    [Fact]
    public void TestMethodNorris()
    {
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
}
